# AssemblyGeneLoss: false gene losses in fragmented mammalian genome assemblies

Code and derived data for: "Frameshifts and truncated gene alignments predict false gene losses in fragmented mammalian genome assemblies better than contig N50: a paired comparison of 82 species" (Zhentao Yang; submitted to Genome Biology).
Archive: https://doi.org/10.5281/zenodo.24849588 (code and data). Code repository: https://github.com/zhentaoyoung/AssemblyGeneLoss.

## Contents
- `scripts/` — local analysis (Python 3.13, R 4.4). `run_v2.sh` reruns all local steps in order; its header lists the
  cluster steps whose outputs must be present first. Numbered scripts follow the order of the analysis (00–27).
- `hpc/` — Slurm/bash scripts for the cluster steps (miniprot 0.18, minimap2 2.28, samtools 1.21): conserved-protein panel,
  gap and scaffold-end annotation, retrocopies, simulation, TP53 depth. They expect `$SCRATCH` and a Slurm allocation.
- `claims/` — published claims re-examined, gene lists queried, and the curated verdicts (`claims_status.tsv`).
- `data/derived_v2/` — every derived table used in the manuscript and Additional files (per-species TOGA2 comparisons as
  `.tar.gz`). `MANIFEST.tsv` lists sizes and SHA-256 checksums.

## Inputs not redistributed (public)
- NCBI assembly metadata: rebuilt by `scripts/01_scan_ncbi_assembly_pairs.py` (NCBI Datasets v2 API).
- TOGA2 annotations: https://genome.senckenberg.de/download/TOGA2/ (hg38 reference; downloaded by scripts 03b, 05b, 12, 13b).
- Genome assemblies: NCBI accessions, DNA Zoo and TOGA2 assembly names are in Additional file 1, Table S1b.
- Upham et al. 2019 mammal tree (Dryad doi:10.5061/dryad.tb03d03) and AnAge build of 3 July 2023.
- Sequencing reads: SRA PRJNA1252734 (SRR33213169), PRJNA1353610, PRJNA624023.

## Raw input layout (`./data/raw`)
- `assemblies_and_species.tsv` — NCBI assembly scan written by `scripts/01_scan_ncbi_assembly_pairs.py`.
- `toga2/hg38_dirs.txt` — TOGA2 assemblies with an hg38 run; written by `python scripts/00_toga2_hg38_dirs.py ./data/raw`.
- TOGA2 per-assembly tables — downloaded into `toga2/` on first use by scripts 05b, 12 and 13b.
- `external/upham2019_DNAonly_4098sp_NDexp_MCC.tre` — Upham et al. 2019 DNA-only node-dated MCC tree (Dryad).
- `external/anage/anage_data.txt` — AnAge build of 3 July 2023.

## Reproducing
1. Extract the per-species archives: `cd data/derived_v2 && for f in *.tar.gz; do tar xzf "$f"; done && cd ../..`.
   These include the cluster outputs (panel, copies, retrocopies, simulation, TP53 depth) that `run_v2.sh` does not rerun.
2. Place the raw inputs as above (paths in the scripts are relative to the repository root).
3. Run `bash scripts/run_v2.sh` from the repository root; set `AGL_V2`, `AGL_FIGS_OUT` and `AGL_XLSX` to write elsewhere. R packages: ape, phylolm,
data.table, sandwich, ggplot2, patchwork, scales, ggrepel; Python packages: pandas, openpyxl (script 24 only).

## Licences
Code: MIT (`LICENSE`). Data: CC BY 4.0 (`LICENSE-DATA`).
