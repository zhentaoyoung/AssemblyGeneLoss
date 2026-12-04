#!/bin/bash
# Re-run the (v2) local pipeline end to end. Inputs: RAW (NCBI scan, TOGA2 tables, external data) and the
# v1 cluster outputs copied into V2 (panel, copies, retro, pilot, sim). Outputs: V2 tables and figures/drafts_v2.
# Usage: bash scripts/run_v2.sh   (from the repository root)
# One-off before the first run: python scripts/00_toga2_hg38_dirs.py $RAW (writes $RAW/toga2/hg38_dirs.txt).
set -euo pipefail
RAW=${AGL_RAW:-./data/raw}
# output directory and figure/xlsx targets can be redirected for a reproducibility rerun (AGL_V2, AGL_FIGS_OUT, AGL_XLSX);
# the cluster outputs (panel/, copies/, retro/, sim/, pilot/, panel83_*.tsv) must already be in $V2
V2=${AGL_V2:-./data/derived_v2}; FIGS=${AGL_FIGS_OUT:-figures/drafts_v2}; XLSX=${AGL_XLSX:-manuscript/Additional_file_1.xlsx}
PY="python -I -X utf8"; R="Rscript"
$PY scripts/02_select_pairs.py $RAW $V2 > /dev/null
$PY scripts/03b_toga2_sample.py $RAW $V2 $V2                       # reads the pair table written by 02
for m in matched poorest; do $PY scripts/05b_batch_from_sample.py $RAW $V2 $m 4 | tail -1; $PY scripts/06_summarise_toga2_batch.py $RAW $V2 $m > /dev/null; done
# primary analysis = matched: un-suffixed views read by the downstream scripts
for f in toga2_batch_table toga2_batch_summary; do cp $V2/${f}_matched.tsv $V2/$f.tsv; done
cp $V2/toga2_batch_stats_matched.json $V2/toga2_batch_stats.json
rm -rf $V2/toga2_batch; cp -r $V2/toga2_batch_matched $V2/toga2_batch
$PY scripts/08_batch_gc.py $RAW $V2 matched | tail -1; cp $V2/toga2_batch_gc_summary_matched.tsv $V2/toga2_batch_gc_summary.tsv
$PY scripts/09_false_loss_by_tech.py $RAW $V2 > /dev/null
$PY scripts/14a_gap_fraction.py $RAW $V2
"$R" scripts/14b_pgls_false_loss.R $RAW $V2 2>&1 | grep -E "Not in tree|duplicate|species in models"
$PY scripts/16a_gene_features.py $RAW $V2 | tail -1
"$R" scripts/16b_gene_level_model.R $V2 2>&1 | grep -v "built under\|^Warning"
"$R" scripts/17_loss_longevity_old_vs_new.R $RAW $V2 2>&1 | grep -E "species with|n_species|hits01|overlap"
$PY scripts/13b_pseudogenes_filtered.py $RAW $V2 0 0.5 | tail -3
cp $V2/toga2_pseudogenes_filtered_by_species.tsv $V2/toga2_pseudogenes_filtered_by_species_cov.tsv
cp $V2/toga2_pseudogenes_filtered_stats.json $V2/toga2_pseudogenes_filtered_stats_cov.json
$PY scripts/13b_pseudogenes_filtered.py $RAW $V2 20000 0.5 | tail -3
cp $V2/toga2_pseudogenes_filtered_by_species.tsv $V2/toga2_pseudogenes_filtered_by_species_sc20k.tsv
cp $V2/toga2_pseudogenes_filtered_stats.json $V2/toga2_pseudogenes_filtered_stats_sc20k.json
cp $V2/toga2_pseudogenes_filtered_by_species_cov.tsv $V2/toga2_pseudogenes_filtered_by_species.tsv
$PY scripts/15b_panel_pairs.py $V2/panel $RAW
$PY scripts/11_copies_compare.py $V2/copies/copies_summary.tsv $V2/copies/copies_compare.tsv > /dev/null
# Conserved-protein panel. Cluster outputs that must be copied into $V2 first (hpc/): panel83_summary.tsv and
# panel83_per_gene.tsv (panel83_run.sh), panel83_gaps.tsv (panel_gaps.py), panel83_fs_gaps.tsv (panel_fs_gaps.py).
# 23 must run before 20 and 21, which read its outputs.
if [ -s $V2/panel83_per_gene.tsv ] && [ -s $V2/panel83_gaps.tsv ]; then
  $PY scripts/23_panel_gap_split.py $V2 || exit 1
  "$R" scripts/20_panel_pgls.R $V2 2>&1 | grep -v "built under\|^Warning"
  $PY scripts/21_panel_gene_level.py $V2
  $PY scripts/26_panel_scaffold_ends.py $V2
  $PY scripts/27_sensitivity_noisy_longread.py $V2
else echo "panel tables missing in $V2 (panel83_per_gene.tsv, panel83_gaps.tsv): copy the cluster outputs first" >&2; exit 1; fi
for f in fig1_pairs fig2_false_loss fig3_predictors fig4_same_individual fig5_copies fig6_longevity fig7_claims fig8_tp53 figS_supplement; do
  AGL_DERIVED=$V2 AGL_FIGS=$FIGS "$R" scripts/fig/$f.R 2>&1 | grep -v "built under\|^Warning"; done
# supplementary tables (needs openpyxl; run without -I so the user site-packages are visible)
mkdir -p "$(dirname "$XLSX")"; python -X utf8 scripts/24_additional_file1.py $RAW $V2 $XLSX
# Not run here (cluster jobs or one-off steps whose outputs are copied into $V2): 01 (NCBI scan), 10 (TP53 depth, hpc/tp53_*),
# 12 (claim lookups; verdicts curated in claims/claims_status.tsv), 15a (panel draw; frozen as hpc/conserved_panel.faa),
# 18a/18b (retrocopies, hpc/retro_*), 19 (simulation, hpc/sim_*), 22 (download-list rebuild), 25 (reference renumbering).
echo RUN_V2_DONE
