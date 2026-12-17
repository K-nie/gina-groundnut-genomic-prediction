#!/usr/bin/env bash
# Maximum-likelihood trees from the array genotypes.
# Author: Benjamin Narh-Madey
set -euo pipefail
cd "$(dirname "$0")"
IQ=~/miniconda3/bin/iqtree

# Two states are observed at every site (A and C, with M for the heterozygote), so a
# general time-reversible model collapses to a two-state reversible model with
# estimated state frequencies. +ASC conditions on the site being variable, which is
# the correction the array needs: it ascertains polymorphic sites and carries no
# invariant ones. UFBoot gives branch support in one pass.
"$IQ" -s all_markers.fasta -st DNA -m GTR+F+ASC -B 1000 -T AUTO \
      -pre all_markers --seed 20261215 -redo

# Per-subgenome trees for the tanglegram. No bootstrap: the comparison is of
# topology, and support is reported for the main tree only.
for S in A B; do
  "$IQ" -s ${S}_subgenome.fasta -st DNA -m GTR+F+ASC -T AUTO \
        -pre ${S}_subgenome --seed 20261215 -redo
done
