from pathlib import Path

seqids = {
    "NC_060020.1",  # pulex
    "CM058171.1",   # magna
    "CM023190.1",   # sinensis
    "NC_081333.1",  # carinata
}

test_dir = Path(__file__).resolve().parent
rows = ["##gff-version 3\n"]
seen = set()

with (test_dir / "seven_species_IRs.gff3").open() as src:
    for line in src:
        if line.strip() == "##FASTA":
            break
        if line.startswith("##sequence-region"):
            if line.split()[1] in seqids:
                rows.append(line)
        elif not line.startswith("#"):
            seqid = line.split("\t", 1)[0]
            if seqid in seqids:
                rows.append(line)
                seen.add(seqid)

if missing := seqids - seen:
    raise SystemExit(f"No GFF features found for: {', '.join(sorted(missing))}")

(test_dir / "four_species_IRs.gff3").write_text("".join(rows))