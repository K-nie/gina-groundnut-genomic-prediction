# Precol wild-introgression check (H4): not testable with this marker set

Author: Benjamin Narh-Madey · Run: 26 Nov 2026

## Question
Do the 114 Senegalese Precol interspecific lines carry genome segments whose alleles are absent from cultivated groundnut, as expected for wild-*Arachis* introgressions?

## Approach
- **Groups.** Precol = accession name contains "Preco" (114 lines; 111 in sNMF cluster C3, 3 in C2). The cultivated reference is C1 + C2 minus Precol and minus the nine 12CS chromosome-segment substitution lines (926 lines).
- **Enriched allele.** An allele with frequency ≥ 0.25 in Precol and ≤ 0.02 in the cultivated reference.
- **Positive control.** The 12CS lines, which carry segments of an *A. ipaensis* × *A. duranensis* synthetic (Fonceka et al. 2012, via Condé et al. 2023).

## Result
- **No enriched markers.** No marker meets the ≥ 0.25 / ≤ 0.02 rule.
- **The data can't show it.** The GINA call set keeps only markers polymorphic in the collection. The lowest cultivated minor-allele frequency is 0.013, and only 5 markers have cultivated MAF ≤ 0.02 (17 ≤ 0.05; 541 ≤ 0.10).
- **Few candidates even at looser cut-offs.** Of the markers with cultivated MAF ≤ 0.05, 6 carry the minor allele at ≥ 0.25 in Precol (13 at ≤ 0.10). The 12CS lines show 10 such markers.
- **Conclusion.** Alleles private to wild donors were largely filtered out before analysis. This marker set cannot locate introgressed segments. Testing H4 needs the raw Axiom_Arachis2 calls, including low-frequency and wild-diagnostic probes, or sequence data.

The script stopped (rc = 1) when it tried to summarise the empty hit set. The counts above come from the follow-up check run in the session that day, using the same allele-frequency definitions. The script is kept for when the raw calls become available.

## Files
`01_precol_private_alleles.R`, `run.log`.
