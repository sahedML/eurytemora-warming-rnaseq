
#!/usr/bin/env python3

import csv
from pathlib import Path

BASE = Path(__file__).resolve().parent

DGE_FILES = [
    "1. DGE_Warm_vs_Control.csv",
    "2. DGE_Hot_vs_Control.csv",
    "3. DGE_Hot_vs_Warm.csv",
]

FASTA = BASE / "4. transcripts.fasta"
OUTPUT = BASE / "6. eurytemora_DGE_transcripts.fasta"

# Collect transcript IDs from all three comparisons.
ids = set()

for filename in DGE_FILES:
    with (BASE / filename).open(newline="") as handle:
        reader = csv.DictReader(handle)

        print(f"{filename}: {reader.fieldnames}")

        id_col = next(
            (c for c in ("Name", "gene_id", "transcript_id", "Unnamed: 0")
             if c in reader.fieldnames),
            None
        )

        if id_col is None:
            raise ValueError(f"Cannot identify transcript ID column: {filename}")

        count = 0

        for row in reader:
            tid = row[id_col].strip()

            if tid:
                ids.add(tid)
                count += 1

        print(f"  DGE rows: {count:,}")

print(f"\nUnique DGE transcript IDs: {len(ids):,}")

# Extract matching sequences while preserving FASTA records.
found = set()
write_record = False

with FASTA.open() as source, OUTPUT.open("w") as target:
    for line in source:
        if line.startswith(">"):
            tid = line[1:].split()[0]
            write_record = tid in ids

            if write_record:
                found.add(tid)

        if write_record:
            target.write(line)

print(f"Sequences extracted: {len(found):,}")
print(f"IDs not found in FASTA: {len(ids - found):,}")
print(f"Output: {OUTPUT}")

if ids - found:
    print("Example missing IDs:", sorted(ids - found)[:10])

