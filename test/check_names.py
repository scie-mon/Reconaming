with open("proteins/id_species_4_species.tsv") as f:
    targets = {line.rstrip("\r\n").split("\t", 1)[0] for line in f if line.strip()}

with open("IR25a_ids.txt") as f:
    for name in f.read().splitlines():
        if name in targets:
            print(name, "present" if name in targets else "absent", sep="\t")