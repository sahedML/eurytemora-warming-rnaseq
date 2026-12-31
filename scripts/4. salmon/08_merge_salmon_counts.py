
import os
import pandas as pd

BASE = "/beegfs/u/bbd8579/eurytemora_denovo/salmon"
QUANT_DIR = os.path.join(BASE, "quants_3samples")
OUTPUT = os.path.join(BASE, "09_salmon_counts_matrix.tsv")

samples = [
    "C1T1", "C1T2", "C1T3",
    "C2T1", "C2T2", "C2T3",
    "C3T1", "C3T2", "C3T3"
]

merged = None

for sample in samples:
    qsf = os.path.join(QUANT_DIR, sample, "quant.sf")

    if not os.path.isfile(qsf):
        raise FileNotFoundError(f"Missing quant.sf: {qsf}")

    df = pd.read_csv(qsf, sep="\t")
    df = df[["Name", "NumReads"]].copy()
    df = df.rename(columns={"NumReads": sample})

    if merged is None:
        merged = df
    else:
        merged = merged.merge(
            df, on="Name", how="outer",
            validate="one_to_one"
        )

merged = merged.fillna(0)
merged.to_csv(OUTPUT, sep="\t", index=False)

print(f"Saved: {OUTPUT}")
print(f"Transcripts: {merged.shape[0]}")
print(f"Samples: {merged.shape[1] - 1}")
print("Included:", ", ".join(samples))
