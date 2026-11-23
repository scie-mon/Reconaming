#!/usr/bin/env python3
import argparse
import csv
import subprocess
import sys
from collections import defaultdict
from pathlib import Path
from urllib.parse import unquote

SPECIES = dict(zip(
    'NC_060020.1 CM058171.1 CM023190.1 NC_081333.1 CM061116.1 CM125067.1 CM029730.1'.split(),
    'pulex magna sinensis carinata galeata obtusa pulicaria'.split(),
))

def read(path):
    with path.open(newline='') as f:
        return list(csv.DictReader(f, delimiter='\t'))

def write(path, header, rows):
    with path.open('w', newline='') as f:
        w = csv.writer(f, delimiter='\t', lineterminator='\n')
        w.writerow(header)
        w.writerows(rows)

def fasta(path):
    result = {}
    for line in path.read_text().splitlines():
        if line.startswith('>'):
            key = line[1:].split()[0]
            if key in result:
                raise ValueError(f'Duplicate FASTA identifier: {key}')
            result[key] = []
        elif line.strip():
            result[key].append(line.strip())
    return {k: ''.join(v) for k, v in result.items()}

def run(script, **args):
    subprocess.run([sys.executable, script, *[str(x) for k,v in args.items()
                   for x in ('--' + k.replace('_','-'), v)]], check=True)

def main():
    parser = argparse.ArgumentParser(description='Stage refreshed fixtures; never overwrite repository inputs.')
    parser.add_argument('--test-dir', type=Path, default=Path.cwd())
    parser.add_argument('--outdir', type=Path, required=True, help='New staging directory')
    parser.add_argument('--expected-corrected', type=int, default=2)
    args = parser.parse_args()
    test = args.test_dir.resolve()
    out = args.outdir.resolve()
    out.mkdir(parents=True, exist_ok=False)
    diag = out / 'diagnostics'
    diag.mkdir()
    proteins = out / 'proteins'
    proteins.mkdir()
    aliases = defaultdict(set)
    lines = defaultdict(list)
    with (test / 'seven_species_IRs.gff3').open() as gff:
        for line in gff:
            if line.startswith('##FASTA'):
                break
            if line.startswith('#') or not line.strip():
                continue
            fields = line.rstrip('\r\n').split('\t')
            if len(fields) != 9:
                raise ValueError(f'Malformed GFF3 row: {line[:80]}')
            chrom = fields[0]
            if chrom not in SPECIES:
                continue
            lines[chrom].append(line.rstrip('\r\n'))
            if fields[2] == 'CDS':
                attributes = dict(tuple(map(unquote, item.split('=', 1)))
                                  for item in fields[8].split(';') if '=' in item)
                aliases[chrom, attributes.get('ID', '').strip()].add(attributes.get('transcript', '').strip())
    lookup = set((test / 'selected_protein_ids.txt').read_text().split())
    if not lookup:
        raise ValueError('Empty selected_protein_ids.txt')
    candidates, sequences, names = [], {}, {}
    corrected = 0
    for chrom, species in SPECIES.items():
        d = diag / species
        d.mkdir()
        gff = d / 'annotation.gff3'
        gff.write_text('##gff-version 3\n' + '\n'.join(lines[chrom]) + '\n')
        run(test.parent / 'bin/prepare_proteins.py', genome=test / '.test-data/chromosomes' / (chrom + '.fna'),
            gff=gff, species_id=species, proteins=d/'candidates.faa', manifest=d/'manifest.tsv',
            report=d/'report.tsv', no_parent_cds='fail')
        corrected += sum(r['status']=='accepted' and r['translation_source']=='translation_attribute'
                         for r in read(d/'report.tsv'))
        for r in read(d/'manifest.tsv'):
            ids = aliases[chrom, r['transcript_id']]
            if len(ids) != 1 or not next(iter(ids)) or len(next(iter(ids)).split()) != 1:
                raise ValueError(f'Invalid CDS transcript alias for {chrom}: {r["transcript_id"]}: {ids}')
            names[r['sequence_id']] = next(iter(ids))
            candidates.append(r)
        fresh = fasta(d/'candidates.faa')
        if sequences.keys() & fresh.keys():
            raise ValueError('Duplicate encoded candidate ID')
        sequences.update(fresh)
    if corrected != args.expected_corrected:
        raise ValueError(f'Expected {args.expected_corrected} accepted corrected candidates; found {corrected}')
    crosswalk = {}
    for size in (4, 7):
        active = set(list(SPECIES.values())[:size])
        rows = [r for r in candidates if r['species_id'] in active]
        groups = defaultdict(list)
        genes = {}
        for r in rows:
            key = (r['species_id'], r['gene_key'])
            if genes.setdefault(r['gene_id'], key) != key:
                raise ValueError(f'Gene ID is not unique across species: {r["gene_id"]}')
            groups[key].append(r)
        selections = []
        for key, group in sorted(groups.items()):
            if len(group) > 1:
                hits = [r for r in group if names[r['sequence_id']] in lookup]
                if len(hits) != 1:
                    raise ValueError(f'{key}: expected one reference match, found {len(hits)}; candidates: ' +
                                     ', '.join(r['transcript_id'] + '=' + names[r['sequence_id']] for r in group))
                selections.append((hits[0]['gene_id'], hits[0]['transcript_id']))
        table = out / f'isoform_selection_{size}_species.tsv'
        write(table, ['gene_id','transcript_id'], selections)
        d = diag / f'{size}_species'
        d.mkdir()
        header = list(rows[0])
        write(d/'manifest.tsv', header, ([r[k] for k in header] for r in rows))
        (d/'candidates.faa').write_text(''.join(f'>{r["sequence_id"]}\n{sequences[r["sequence_id"]]}\n' for r in rows))
        run(test.parent/'bin/select_representative_isoforms.py', proteins=d/'candidates.faa', manifest=d/'manifest.tsv',
            selection_table=table, selection_table_supplied='true', representatives=d/'representatives.faa',
            output_manifest=d/'representatives.tsv', report=d/'selection_report.tsv',
            validation_report=d/'validation.tsv', template=d/'template.tsv', status=d/'status.tsv')
        if read(d/'status.tsv') != [{'status':'complete'}]:
            raise ValueError(f'Selection incomplete: see {d / "validation.tsv"}')
        selected = fasta(d/'representatives.faa')
        exported, mapping = {}, []
        for r in read(d/'representatives.tsv'):
            sid = r['sequence_id']
            alias = names[sid]
            if alias in exported:
                raise ValueError(f'Duplicate selected FASTA alias: {alias}')
            if selected[sid] != sequences[sid]:
                raise ValueError(f'Sequence changed during selection: {sid}')
            exported[alias] = selected[sid]
            mapping.append((alias, r['species_id']))
            crosswalk[sid] = (alias, r['species_id'], r['gene_id'], r['transcript_id'], sid)
        dest = proteins / f'representatives_{size}_species.faa'
        dest.write_text(''.join(f'>{key}\n{value}\n' for key,value in exported.items()))
        if fasta(dest) != exported:
            raise ValueError(f'Export verification failed: {dest}')
        write(proteins/f'id_species_{size}_species.tsv', ['sequence_id','species_id'], mapping)
        print(f'{size} species: {len(exported)} representatives, {len(selections)} manual choices')
    write(proteins/'protein_identifiers.tsv', ['sequence_id','species_id','gene_id','cds_id','encoded_sequence_id'],
          (crosswalk[k] for k in sorted(crosswalk)))
    print(f'Accepted corrected candidates: {corrected}. Staged fixtures: {out}')

if __name__ == '__main__':
    try:
        main()
    except (ValueError, OSError, subprocess.CalledProcessError) as err:
        sys.exit(f'ERROR: {err}')
