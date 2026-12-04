#!/bin/bash
# IN ALLOCATION: check genome gzip integrity and install miniprot from bioconda into $SCRATCH (per compute_storage.md).
set -uo pipefail
W=$SCRATCH/AssemblyGeneLoss/copies; cd $W
for g in genomes/*.fna.gz; do gzip -t $g 2>/dev/null && echo "OK $g" || echo "BAD $g"; done
module load miniforge/24.3.0-0
export CONDA_PKGS_DIRS=$SCRATCH/conda_pkgs
[ -x $SCRATCH/envs/miniprot/bin/miniprot ] || conda create -y -q -p $SCRATCH/envs/miniprot -c conda-forge -c bioconda miniprot >/dev/null
$SCRATCH/envs/miniprot/bin/miniprot --version
