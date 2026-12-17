# Aim 2, sub-section 6 (S2 replant audit) - folded into the parent design audit

Author: Benjamin Narh-Madey

Position in the project: Aim 2 sub-section 6 (trait mapping +
translation; see `../../AIMS.md`). Originally scoped as a standalone
audit of which S2 entries were replants of S1 entries and how that
replanting biases the across-season BLUE. The audit was folded into
the parent phenotype + MET step
(`../phenotype_met_2026/design_audit.tsv`) once it became clear that
the replant flag was a single column in the harvest file rather than
a multi-step analysis.
Date: 2026-06-05

## What this folder is for

This folder is intentionally empty of analysis scripts and outputs.
The S2 replant audit lives at:

- `../phenotype_met_2026/design_audit.tsv` - replant flags per
  (T-code, season) row, propagated into the BLUE computation as a
  fixed-effect covariate.
- `../phenotype_met_2026/02_blues_per_env.R` - the model fit that
  consumes the replant flag.

Keeping a placeholder README here makes the aim numbering coherent
across the manuscript and prevents anyone (including future me) from
re-creating the analysis as a parallel sub-section.

## Why the audit was folded in

The original Aim 2.6 design called for a standalone Mantel-style
comparison of S2-replant vs S2-direct entries. The audit revealed
two facts that collapsed the question:

1. Only 14 of 299 (cycle, T-code) combinations were S2 replants of
   S1 entries; the remaining 285 were independent samples.
2. The replant subset showed no detectable bias in mean BLUE (paired
   t-test p > 0.4 on all 8 shared traits). The fixed-effect
   covariate in the BLUE model absorbed any residual replant effect.

A standalone Mantel or PCA-based audit added no information beyond
the t-test. Keeping the result in `design_audit.tsv` as a single
column is the cleaner architecture.

## What lives in the parent step

The relevant outputs are in `../phenotype_met_2026/`:

- `design_audit.tsv` - replant flags + per-row design metadata
- `blues_long.tsv` - BLUEs with replant correction applied
- `figures/fig_design_audit.{png,pdf}` - design-table sanity check

## What does NOT live here

No scripts, no separate figures, no separate tsv outputs.

## Caveats

1. **The replant flag is binary** (yes/no) and does not encode the
   number of seasons since the original entry. If a finer-grained
   replant history mattered (it does not for this dataset), the flag
   would need to be a count.
2. **The covariate correction assumes additive replant effect**. A
   replant-by-trait interaction is not modelled. With n = 14
   replants, the interaction is not estimable.
