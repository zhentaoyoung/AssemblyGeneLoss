"""Build Additional file 1 (supplementary tables) for the manuscript.

Usage: python 24_additional_file1.py RAW_DIR DERIVED_V2 OUT_XLSX
Sheets:
  Contents
  Table S1a  232 NCBI assembly pairs (02)
  Table S1b  82-species TOGA2 sample: fragmented and long-read assemblies with accessions or source URLs (TOGA2 release
             list), how the fragmented assembly was chosen, TOGA2 transition counts and the false-loss fraction (03b/05b/06),
             and conserved-protein panel fractions (20, 23)
  Table S2a  sensitivity to error-prone contiguous assemblies (27); S2b paired panel tests (20); S2c scaffold-end distances (26);
  Table S2d  phylogenetic regression models (14b and 20, one schema); S2e robustness (20); S2f longevity (17)
  Table S3a  published claims re-examined (claims/claims_status.tsv; verdicts curated by the authors)
  Table S3b  candidate studies screened and not included, with reasons
Numbers are rounded to 4 significant digits (P values to 3); the derived tables keep full precision.
"""
import os, sys
import pandas as pd
raw, der, out = sys.argv[1:4]
here = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
rd = lambda f: pd.read_csv(os.path.join(der, f), sep="\t")
def sig(df, n=4):
    df = df.copy()
    for c in df.columns:
        if pd.api.types.is_float_dtype(df[c]):
            k = 3 if c.lower().startswith("p") or c.endswith("_p") or c == "p_wilcoxon" else n
            df[c] = df[c].map(lambda v: float(f"{v:.{k}g}") if pd.notna(v) else v).astype(object)
    return df
T = pd.read_csv(os.path.join(raw, "toga2", "assemblies_and_species.tsv"), sep="\t").set_index("Directory Name")
pairs = rd("assembly_pairs.tsv")
t = rd("toga2_batch_table_matched.tsv"); s = rd("toga2_sample.tsv")
s1b = t.merge(s[["species", "matched_how", "matched_old_dir", "matched_new_dir", "matched_old_date", "matched_new_date",
                 "matched_subspecies_match", "matched_old_after_new"]], on="species", how="left")
for side in ("old", "new"):
    d = s1b[f"matched_{side}_dir"]
    def ident(x):
        acc, src = str(T.loc[x, "NCBI accession"]), str(T.loc[x, "Source of assembly"])
        if acc.startswith(("GCA_", "GCF_")): return acc
        return src if acc in ("nan", "", src) or acc in src else f"{src}; {acc}"
    s1b[f"{side}_accession_or_source"] = [ident(x) for x in d]
    s1b[f"{side}_toga2_directory"] = d
s1b = s1b.drop(columns=["matched_old_dir", "matched_new_dir"])
po = rd("panel_old_new.tsv").drop(columns=["old_assembly", "new_assembly", "old_contig_n50", "frac", "asym_norm"])
s1b = s1b.merge(po, on="species", how="left")
gs = rd("panel83_gapsplit.tsv").set_index("assembly")
for side in ("old", "new"):
    s1b[f"{side}_pdis_away_from_gaps"] = s1b[f"{side}_assembly"].map(gs["frac_dis_nogap"])
cols = ["model", "response", "term", "n", "lambda", "estimate", "se", "p", "r2", "r2_ols", "aic"]
m1 = rd("pgls_false_loss.tsv")[cols]; m1.insert(0, "script", "14b_pgls_false_loss.R")
m2 = rd("panel_pgls.tsv")[cols]; m2.insert(0, "script", "20_panel_pgls.R")
s2a = pd.concat([m1, m2], ignore_index=True).rename(columns={"r2": "r2_phylogenetic"})
s2b = rd("panel_pgls_robustness.tsv"); s2c = rd("panel_paired_tests.tsv"); s2e = pd.concat([rd("panel_scaffold_ends.tsv").assign(table="by class"),
                 rd("panel_scaffold_ends_by_length.tsv").assign(table="fragmented assemblies, by scaffold length"),
                 rd("panel_scaffold_ends_by_assembly.tsv").assign(table="fragmented assemblies, per assembly")], ignore_index=True)
s2f = rd("sensitivity_noisy_longread.tsv")
s2d = pd.concat([rd("longevity_species_level.tsv").assign(table="species-level PGLS"),
                 rd("longevity_scan_summary.tsv").T.reset_index().set_axis(["quantity", "value"], axis=1).assign(table="gene scan")],
                ignore_index=True)
s3a = pd.read_csv(os.path.join(here, "claims", "claims_status.tsv"), sep="\t")
s3b = pd.DataFrame([
    ("Keane 2015", "Bowhead whale gains and losses of DNA-repair, cell-cycle and ageing genes", "No long-read assembly (contig N50 >= 1 Mb) of the bowhead whale"),
    ("Tejada-Martinez 2021", "Higher turnover of tumour-suppressor genes in cetaceans", "Rate across many genes and species; no specific gene-level claim to test"),
    ("Goh 2020", "Complete loss of AIM2 in bats", "Claim cited from earlier work, not made by the study"),
    ("Athar 2025 (second claim)", "FBXO31 expansion in Myotis", "Cited from earlier work; TOGA2 shows one copy (one-to-one) in both little brown bat assemblies; not counted among the claims"),
], columns=["study", "claim", "reason not included"])
# sheets numbered in order of first citation in the manuscript
D_MODELS = ("Phylogenetic generalised least-squares models (phylolm, Pagel's lambda) of the logit false-loss fraction (y_frac), the "
            "asymmetry (y_asym, thousands of genes) and the normalised asymmetry (y_asym_norm); predictors standardised within each model. "
            "r2_phylogenetic depends on lambda and is not comparable across models; compare models by AIC or r2_ols.")
sheets = [
    ("Table S1a", pairs, f"Older and newer genome assemblies paired for {len(pairs)} mammal species from NCBI (one row per species)."),
    ("Table S1b", sig(s1b), f"The {len(s1b)} species with TOGA2 (hg38 reference) annotations on a fragmented (contig N50 < 100 kb) and a contiguous, "
        "mostly long-read (contig N50 >= 1 Mb) assembly: accessions or sources of both assemblies, how the fragmented assembly was chosen, "
        "TOGA2 transition counts, false-loss fraction (frac), and conserved-protein panel fractions (pdis: disrupted, frameshift or stop at >= 80% "
        "coverage; pmiss: incomplete, i.e. truncated (< 50% aligned) or absent; pnohit: absent; pshort: truncated; pdis_away_from_gaps: disrupted "
        "calls not adjacent to a run of >= 10 N). DNA Zoo assemblies are identified by their TOGA2 assembly name and directory."),
    ("Table S2a", sig(s2f), "False-loss fraction after excluding pairs whose contiguous assembly has a panel frameshift-or-stop fraction above 15% (script 27)."),
    ("Table S2b", sig(s2c), "Paired Wilcoxon signed-rank tests of panel measures between the fragmented and the contiguous assembly of each species."),
    ("Table S2c", sig(s2e), "Distance of panel alignments to the nearer end of the scaffold carrying them: by class (truncated = < 50% of the protein aligned), by scaffold length, and per fragmented assembly."),
    ("Table S2d", sig(s2a), D_MODELS),
    ("Table S2e", sig(s2b), "Robustness of the model with both panel measures: leave-one-species-out and removal of the species with the largest Cook's distances."),
    ("Table S2f", sig(rd("panel_gene_level_summary.tsv")), "Gene-level comparison of panel classes and TOGA2 false losses: among panel genes intact in the contiguous "
        "assembly, the share called lost in the fragmented assembly by panel class there, Mantel-Haenszel odds ratios relative to complete proteins "
        "(82 species), and each class's share of all false losses (script 21)."),
    ("Table S2g", sig(s2d), "Longevity analyses (54 species): phylogenetic models of loss-like gene counts, and the gene-level scan against a phylogenetic "
        "permutation null (permulations) and plain shuffles."),
    ("Table S3a", s3a, "Published claims re-examined, with the assemblies examined for each; verdicts were assigned by the authors."),
    ("Table S3b", s3b, "Candidate studies screened and not included."),
]
contents = pd.DataFrame({"sheet": [x[0] for x in sheets], "description": [x[2] for x in sheets]})
with pd.ExcelWriter(out, engine="openpyxl") as w:
    contents.to_excel(w, sheet_name="Contents", index=False)
    for name, df, _ in sheets: df.to_excel(w, sheet_name=name, index=False)
print("written", out, {name: len(df) for name, df, _ in sheets})
print("S1b accessions missing:", int(s1b["old_accession_or_source"].isna().sum() + s1b["new_accession_or_source"].isna().sum()))
