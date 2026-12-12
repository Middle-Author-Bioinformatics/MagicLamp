# AMRGenie profiles

53 original, unmodified amino-acid HMMER3 profiles:

- 27 NCBIfam-AMRFinder profiles, using sequence and domain trusted cutoffs (TC).
- 7 NCBIfam-AMRFinder regulatory profiles, using TC, reported as support-only:
  BlaI, BlaR1, two MecI types, MecR1, VanR-A, and a multi-type VanS family.
- 19 Pfam profiles, using sequence and domain gathering cutoffs (GA), reported
  exclusively as broad-domain evidence.

`sources.json` records upstream URLs, versioned accessions, retrieval time, and
SHA-256 checksums. The active runtime manifest is
`latest/manifests/AMRGenie.tsv`; target associations, limits, and the reviewed
panel specification are in `latest/manifests/AMRGenie_panel.json`.

NCBI database version: 2026-10-29.1. Pfam versions are recorded individually.
Only manifest-listed models are searched. No model thresholds were invented or
recalibrated. These are HMM family/domain calls, not AMRFinderPlus results.

Sources and attribution:

- NCBI: https://www.ncbi.nlm.nih.gov/pathogens/docs/HMM_catalog/
- NCBIfam-AMRFinder: https://ftp.ncbi.nlm.nih.gov/hmm/NCBIfam-AMRFinder/latest/
- Pfam via EMBL-EBI InterPro: https://www.ebi.ac.uk/interpro/entry/pfam/
- NCBI policies: https://www.ncbi.nlm.nih.gov/home/about/policies/
- EMBL-EBI terms: https://www.ebi.ac.uk/about/terms-of-use

See [AMRGenie](../../docs/AMRGenie.md) for the coverage and interpretation.
