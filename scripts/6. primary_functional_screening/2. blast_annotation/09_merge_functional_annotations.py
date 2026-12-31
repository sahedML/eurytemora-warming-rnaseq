
from pathlib import Path
import csv
import re

BASE = Path("/beegfs/u/bbd8579/eurytemora_denovo/functional_annotation")
RESULTS = BASE / "results"
QUERY = BASE / "query/eurytemora_DGE_proteins.pep"

SOURCES = {
    "swissprot": RESULTS / "05_swissprot_best_hits.tsv",
    "copepoda": RESULTS / "06_copepoda_best_hits.tsv",
}

OUTPUT = RESULTS / "07_eurytemora_master_protein_annotation.tsv"

FIELDS = [
    "protein_id",
    "transcript_id",
    "swissprot_id",
    "swissprot_description",
    "swissprot_identity",
    "swissprot_query_coverage",
    "swissprot_evalue",
    "swissprot_bitscore",
    "copepoda_id",
    "copepoda_description",
    "copepoda_identity",
    "copepoda_query_coverage",
    "copepoda_evalue",
    "copepoda_bitscore",
    "annotation_source",
    "preferred_description",
]

def parent_transcript(protein_id):
    return re.sub(r"\.p\d+$", "", protein_id)

def load_best_hits(path):
    hits = {}
    with path.open() as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            qlen = float(row["qlen"])
            coverage = (
                100 * (abs(int(row["qend"]) - int(row["qstart"])) + 1) / qlen
                if qlen > 0 else 0
            )
            row["query_coverage"] = round(coverage, 2)
            hits[row["qseqid"]] = row
    return hits

def get_protein_ids(fasta):
    with fasta.open() as handle:
        for line in handle:
            if line.startswith(">"):
                yield line[1:].split()[0]

annotations = {
    name: load_best_hits(path)
    for name, path in SOURCES.items()
}

counts = {"both": 0, "swissprot": 0, "copepoda": 0, "none": 0}
total = 0

with OUTPUT.open("w", newline="") as handle:
    writer = csv.DictWriter(handle, fieldnames=FIELDS, delimiter="\t")
    writer.writeheader()

    for protein_id in get_protein_ids(QUERY):
        total += 1

        swiss = annotations["swissprot"].get(protein_id)
        cope = annotations["copepoda"].get(protein_id)

        row = {
            "protein_id": protein_id,
            "transcript_id": parent_transcript(protein_id),
        }

        for prefix, hit in [("swissprot", swiss), ("copepoda", cope)]:
            row[f"{prefix}_id"] = hit["sseqid"] if hit else ""
            row[f"{prefix}_description"] = hit["stitle"] if hit else ""
            row[f"{prefix}_identity"] = hit["pident"] if hit else ""
            row[f"{prefix}_query_coverage"] = hit["query_coverage"] if hit else ""
            row[f"{prefix}_evalue"] = hit["evalue"] if hit else ""
            row[f"{prefix}_bitscore"] = hit["bitscore"] if hit else ""

        if swiss and cope:
            source = "both"
        elif swiss:
            source = "swissprot"
        elif cope:
            source = "copepoda"
        else:
            source = "none"

        counts[source] += 1
        row["annotation_source"] = source

        # Swiss-Prot is preferred for descriptive annotation.
        # Copepoda is retained as complementary evidence.
        row["preferred_description"] = (
            swiss["stitle"] if swiss
            else cope["stitle"] if cope
            else "Uncharacterized"
        )

        writer.writerow(row)

print(f"Total predicted proteins: {total:,}")
for source, count in counts.items():
    print(f"{source}: {count:,}")
print(f"Output: {OUTPUT}")
