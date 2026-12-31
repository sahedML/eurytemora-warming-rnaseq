#!/usr/bin/env python3
"""Eurytemora protein-name functional screening from the master annotation TSV.

Run in the directory containing both this script and
'1. eurytemora_master_protein_annotation.tsv':
    python "2. classify_functional_families.py"

Requires pandas. This is exploratory name-based screening, NOT GO enrichment.
Regulation is based only on log2FoldChange; pvalue/padj are retained, never used for filtering.
"""
from pathlib import Path
import re
import pandas as pd

HERE = Path(__file__).resolve().parent
INPUT = HERE / "4. eurytemora_master_protein_annotation.tsv"
# Conservative optional alignment-quality screening (adjust if justified).
MIN_IDENTITY = 30.0
MIN_QUERY_COVERAGE = 50.0

RULES = {
    'Heat shock and protein folding': [
        r'\bheat[ -]?shock protein\b', r'\bhsp(?:10|20|27|40|60|70|90|100|110)\b',
        r'\b(?:dna[jk]|groel|groes|chaperonin|calnexin|calreticulin)\b',
        r'\b(?:protein disulfide[ -]?isomerase|peptidyl[ -]?prolyl (?:cis[ -]?trans )?isomerase)\b',
        r'\b(?:chaperone|co[ -]?chaperone|prefoldin)\b'],
    'Oxidative stress and detoxification': [
        r'\b(?:superoxide dismutase|catalase|glutathione peroxidase|glutathione reductase)\b',
        r'\b(?:peroxiredoxin|thioredoxin reductase|glutaredoxin)\b',
        r'\b(?:glutathione[ -]?s[ -]?transferase|udp[ -]?glucuronosyltransferase)\b',
        r'\b(?:metallothionein|quinone oxidoreductase|sulfiredoxin)\b'],
    'Energy metabolism': [
        r'\b(?:hexokinase|phosphofructokinase|pyruvate kinase|pyruvate dehydrogenase)\b',
        r'\b(?:glyceraldehyde[ -]?3[ -]?phosphate dehydrogenase|enolase|aldolase)\b',
        r'\b(?:citrate synthase|aconitase|isocitrate dehydrogenase|succinate dehydrogenase)\b',
        r'\b(?:fumarase|malate dehydrogenase|alpha[ -]?ketoglutarate dehydrogenase)\b',
        r'\b(?:atp synthase|cytochrome c oxidase|nad[h]?[ -]?ubiquinone oxidoreductase)\b',
        r'\b(?:electron transfer flavoprotein|ubiquinol[ -]?cytochrome c reductase)\b'],
    'Protein synthesis': [
        r'\b(?:ribosomal protein|ribosome biogenesis|translation initiation factor|translation elongation factor|translation termination factor)\b',
        r'\b(?:aminoacyl[ -]?trna synthetase|trna ligase|rrna methyltransferase)\b',
        r'\b(?:eukaryotic initiation factor|eukaryotic elongation factor)\b'],
    'Protein degradation': [
        r'\b(?:proteasome|ubiquitin[ -]?conjugating enzyme|ubiquitin[ -]?activating enzyme)\b',
        r'\b(?:ubiquitin[ -]?protein ligase|e3 ubiquitin[ -]?protein ligase|deubiquitinase|ubiquitin[ -]?specific protease)\b',
        r'\b(?:lysosomal cathepsin|cathepsin [bcdhklosz]|autophagy[ -]?related protein)\b',
        r'\b(?:autophagin|ubiquitin carboxyl[ -]?terminal hydrolase)\b'],
    'Growth development and molting': [
        r'\b(?:ecdysone receptor|ecdysteroid receptor|ecdysone[ -]?induced protein)\b',
        r'\b(?:juvenile hormone esterase|juvenile hormone epoxide hydrolase|juvenile hormone acid methyltransferase)\b',
        r'\b(?:methyl farnesoate epoxidase|farnesoate epoxidase|chitin synthase|chitinase)\b',
        r'\b(?:cuticle protein|cuticular protein|molting protein|moulting protein)\b',
        r'\b(?:broad[ -]?complex protein|ecdysone[ -]?responsive protein)\b'],
    'Lipid metabolism': [
        r'\b(?:fatty acid synthase|acetyl[ -]?coa carboxylase|acyl[ -]?coa dehydrogenase)\b',
        r'\b(?:acyl[ -]?coa synthetase|carnitine palmitoyltransferase|lipoprotein lipase)\b',
        r'\b(?:triacylglycerol lipase|diacylglycerol acyltransferase|phospholipase)\b',
        r'\b(?:fatty acid desaturase|fatty acid elongase|sterol regulatory element[ -]?binding protein)\b',
        r'\b(?:cholesterol 7[ -]?alpha[ -]?hydroxylase|sterol o[ -]?acyltransferase)\b'],
    'DNA repair and cellular signaling': [
        r'\b(?:dna repair protein|dna mismatch repair|dna excision repair|nucleotide excision repair)\b',
        r'\b(?:rad51|rad52|rad54|brca1|brca2|xeroderma pigmentosum)\b',
        r'\b(?:dna ligase [134]|apurinic[ /-]?apyrimidinic endonuclease|8[ -]?oxoguanine dna glycosylase)\b',
        r'\b(?:map kinase kinase|mitogen[ -]?activated protein kinase|camp[ -]?dependent protein kinase)\b',
        r'\b(?:calmodulin|phospholipase c|inositol[ -]?trisphosphate receptor|ras[ -]?related protein)\b'],
    'Reproduction': [
        r'\b(?:vitellogenin|vitelline membrane protein|yolk protein|oocyte maturation)\b',
        r'\b(?:zona pellucida|sperm[ -]?specific|spermatozoa[ -]?associated|spermatogenesis)\b',
        r'\b(?:oogenesis|meiotic recombination protein|synaptonemal complex protein)\b',
        r'\b(?:boule protein|vasa homolog|nanos homolog|piwi[ -]?like protein)\b'],
}

COMPILED = {family: [re.compile(p, re.I) for p in patterns]
            for family, patterns in RULES.items()}

UNINFORMATIVE = re.compile(
    r"^(?:uncharacteri[sz]ed|hypothetical|unknown|predicted protein|"
    r"putative protein|unnamed protein|protein of unknown function)\b", re.I
)


def protein_name(description):
    if pd.isna(description):
        return ""
    # UniProt FASTA title appends taxonomy metadata beginning with OS=.
    return re.split(r"\s+OS=", str(description), maxsplit=1)[0].strip()


def informative(name):
    return bool(name) and not UNINFORMATIVE.search(name)


def matching_families(name):
    return [(family, next(p.pattern for p in patterns if p.search(name)))
            for family, patterns in COMPILED.items()
            if any(p.search(name) for p in patterns)]



CONTRASTS = [
    ("Warm_vs_Control", "1. DGE_Warm_vs_Control.csv", "6. Eurytemora_Warm_vs_Control_annotated.csv"),
    ("Hot_vs_Control", "2. DGE_Hot_vs_Control.csv", "7. Eurytemora_Hot_vs_Control_annotated.csv"),
    ("Hot_vs_Warm", "3. DGE_Hot_vs_Warm.csv", "8. Eurytemora_Hot_vs_Warm_annotated.csv"),
]

def direction(fc):
    if pd.isna(fc): return "Unavailable"
    if fc > 0: return "Upregulated"
    if fc < 0: return "Downregulated"
    return "Unchanged"

def main():
    if not INPUT.exists():
        raise FileNotFoundError(INPUT)
    df = pd.read_csv(INPUT, sep="\t", low_memory=False)
    required = {"protein_id", "transcript_id", "annotation_source"}
    for db in ("swissprot", "copepoda"):
        required |= {f"{db}_description", f"{db}_identity", f"{db}_query_coverage"}
    missing = required - set(df.columns)
    if missing: raise ValueError(f"Annotation missing: {sorted(missing)}")
    if df["protein_id"].isna().any() or df["protein_id"].duplicated().any():
        raise ValueError("Protein IDs missing or duplicated")
    if df["transcript_id"].isna().any():
        raise ValueError("Missing parent transcript IDs")

    assignments = []
    selected_names, selected_dbs, evidences, family_strings = [], [], [], []
    for row in df.to_dict("records"):
        candidates = []
        for db in ("swissprot", "copepoda"):
            name = protein_name(row.get(f"{db}_description"))
            identity = pd.to_numeric(row.get(f"{db}_identity"), errors="coerce")
            coverage = pd.to_numeric(row.get(f"{db}_query_coverage"), errors="coerce")
            if informative(name) and pd.notna(identity) and pd.notna(coverage) and identity >= MIN_IDENTITY and coverage >= MIN_QUERY_COVERAGE:
                candidates.append((db, name, float(identity), float(coverage)))
        chosen = candidates[0] if candidates else None  # Swiss-Prot preferred when qualifying
        if chosen:
            db, name, identity, coverage = chosen
            hits = matching_families(name)
            selected_names.append(name)
            selected_dbs.append(db)
            evidences.append("screened_informative")
            family_strings.append("; ".join(f for f, _ in hits))
            for family, pattern in hits:
                assignments.append({"protein_id": row["protein_id"], "transcript_id": row["transcript_id"],
                    "functional_family": family, "matched_rule": pattern, "protein_name": name,
                    "selected_database": db, "selected_pident": identity,
                    "selected_query_coverage_pct": coverage})
        else:
            selected_names.append(""); selected_dbs.append("")
            evidences.append("insufficient_annotation_evidence"); family_strings.append("")
    df["selected_protein_name"] = selected_names
    df["selected_database"] = selected_dbs
    df["annotation_evidence"] = evidences
    df["functional_families"] = family_strings
    df["family_count"] = [len(x.split("; ")) if x else 0 for x in family_strings]
    df["family_classification"] = ["Classified" if n else ("Unclassified" if ev == "screened_informative" else "Insufficient annotation evidence") for n, ev in zip(df["family_count"], evidences)]
    matches = pd.DataFrame(assignments, columns=["protein_id", "transcript_id", "functional_family", "matched_rule", "protein_name", "selected_database", "selected_pident", "selected_query_coverage_pct"])
    matches.to_csv(HERE / "9. Eurytemora_protein_family_assignments.csv", index=False)
    df.to_csv(HERE / "10. Eurytemora_protein_family_master.csv", index=False)

    # Collapse protein annotations to one row per transcript BEFORE DGE join.
    transcript = df.groupby("transcript_id", sort=True).agg(
        protein_count=("protein_id", "nunique"),
        proteins_with_families=("family_count", lambda x: int((x > 0).sum()))).reset_index()
    family_map = (matches.groupby("transcript_id")["functional_family"].agg(lambda x: "; ".join(sorted(set(x)))) if len(matches) else pd.Series(dtype="object"))
    transcript["functional_families"] = transcript["transcript_id"].map(family_map).fillna("")
    transcript["family_count"] = transcript["functional_families"].map(lambda x: len(x.split("; ")) if x else 0)
    transcript.to_csv(HERE / "11. Eurytemora_transcript_family_master.csv", index=False)
    family_pairs = matches[["transcript_id", "functional_family"]].drop_duplicates()
    summaries = []
    for contrast, input_name, output_name in CONTRASTS:
        dge = pd.read_csv(HERE / input_name, low_memory=False)
        required_dge = {"transcript_id", "baseMean", "log2FoldChange", "lfcSE", "stat", "pvalue", "padj"}
        if required_dge - set(dge.columns):
            raise ValueError(f"{input_name}: missing {sorted(required_dge - set(dge.columns))}")
        if dge["transcript_id"].isna().any() or dge["transcript_id"].duplicated().any():
            raise ValueError(f"{input_name}: missing or duplicate transcript IDs")
        out = dge.merge(transcript, on="transcript_id", how="left", validate="one_to_one", indicator=True)
        out["protein_annotation_status"] = out.pop("_merge").astype(str).map({"both": "Predicted protein", "left_only": "No predicted protein"})
        for col in ("protein_count", "proteins_with_families", "family_count"):
            out[col] = out[col].fillna(0).astype(int)
        out["functional_families"] = out["functional_families"].fillna("")
        out.insert(1, "contrast", contrast)
        out["regulation"] = out["log2FoldChange"].map(direction)
        if len(out) != len(dge): raise AssertionError("DGE rows changed after join")
        out.to_csv(HERE / output_name, index=False)
        long = dge.merge(family_pairs, on="transcript_id", how="inner", validate="one_to_many")
        long.insert(1, "contrast", contrast)
        long["regulation"] = long["log2FoldChange"].map(direction)
        for family in RULES:
            sub = long.loc[long["functional_family"].eq(family)]
            up = sub.loc[sub["log2FoldChange"].gt(0), "log2FoldChange"]
            down = sub.loc[sub["log2FoldChange"].lt(0), "log2FoldChange"]
            summaries.append({"contrast": contrast, "functional_family": family,
                "unique_transcripts": sub["transcript_id"].nunique(),
                "upregulated": len(up), "downregulated": len(down),
                "unchanged": int(sub["log2FoldChange"].eq(0).sum()),
                "regulation_unavailable": int(sub["log2FoldChange"].isna().sum()),
                "median_log2FoldChange": sub["log2FoldChange"].median(),
                "median_up_log2FoldChange": up.median(),
                "median_down_log2FoldChange": down.median(),
                "up_abs_log2FC_ge_1": int(up.ge(1).sum()),
                "down_abs_log2FC_ge_1": int(down.le(-1).sum())})
        print(f"{contrast}: {len(out):,} DGE transcripts; "
              f"{out['family_count'].gt(0).sum():,} family-classified; "
              f"{out['regulation'].eq('Upregulated').sum():,} up; "
              f"{out['regulation'].eq('Downregulated').sum():,} down")
    pd.DataFrame(summaries).to_csv(HERE / "12. Eurytemora_warming_family_regulation_summary.csv", index=False)
    print("Saved outputs 6–12 in:", HERE)
    print("pvalue and padj are preserved in outputs 6–8, but NOT used for filtering or regulation.")
    print("All transcript counts are unique within each family; families can overlap.")
    print("This is exploratory protein-name screening, not GO enrichment or evidence of significant regulation.")

if __name__ == "__main__":
    main()
