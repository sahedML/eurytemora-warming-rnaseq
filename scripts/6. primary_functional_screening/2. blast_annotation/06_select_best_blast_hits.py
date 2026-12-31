
from pathlib import Path
import csv

BASE = Path("/beegfs/u/bbd8579/eurytemora_denovo/functional_annotation")
RESULTS = BASE / "results"

COLUMNS = [
    "qseqid", "sseqid", "pident", "length",
    "qlen", "slen", "qstart", "qend",
    "sstart", "send", "evalue", "bitscore", "stitle"
]

FILES = [
    ("01_eurytemora_swissprot_blastp.tsv",
     "05_swissprot_best_hits.tsv"),
    ("02_eurytemora_copepoda_blastp.tsv",
     "06_copepoda_best_hits.tsv"),
]

def rank(row):
    qlen = float(row["qlen"])
    coverage = 100 * float(row["length"]) / qlen if qlen else 0
    return (
        float(row["bitscore"]),
        -float(row["evalue"]),
        coverage,
        float(row["pident"])
    )

for source, destination in FILES:
    best = {}

    with open(RESULTS / source) as infile:
        reader = csv.DictReader(
            infile, fieldnames=COLUMNS, delimiter="\t"
        )

        for row in reader:
            query = row["qseqid"]
            if query not in best or rank(row) > rank(best[query]):
                best[query] = row

    with open(RESULTS / destination, "w") as outfile:
        writer = csv.DictWriter(
            outfile, fieldnames=COLUMNS, delimiter="\t"
        )
        writer.writeheader()

        for query in sorted(best):
            writer.writerow(best[query])

    print(f"{destination}: {len(best):,} proteins")
