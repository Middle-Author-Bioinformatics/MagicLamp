# AMRGenie

AMRGenie adds the supplied *Staphylococcus aureus* AMR marker panel to the
maintained MagicLamp suite. It searches proteins against 27 original curated
NCBIfam-AMRFinder HMMs and 19 original Pfam HMMs. The Pfam profiles include every
candidate accession in the supplied HTML, plus the MprF-associated PF03706
profile. All profiles are bundled: runs require no network or database download.

It reports sequence evidence, not resistant/susceptible predictions. It does not
run AMRFinderPlus, use its complete reference database or naming rules, infer
exact alleles, inspect point mutations, or analyze rRNA. The panel is scoped to
the supplied targets rather than a comprehensive resistome database.

## Run it

Install/update MagicLamp using [the installation guide](INSTALL.md). Existing
installations need to reinstall the package after pulling this version:

```bash
git pull --ff-only
conda activate magiclamp
bash setup.sh --install-only
magiclamp validate -genie AMRGenie

# One assembled genome per nucleotide FASTA.
magiclamp AMRGenie -bin_dir /path/to/genomes -bin_ext fna -out amr_genomes -t 24

# One annotated proteome per FASTA.
magiclamp AMRGenie -bin_dir /path/to/proteins -bin_ext faa --orfs -out amr_proteins -t 24

# Annotated GenBank CDS translations, retaining genomic positions.
magiclamp AMRGenie -bin_dir /path/to/annotations -bin_ext gbk --gbk -out amr_genbank -t 24

# The normal library alias and direct wrapper also work.
magiclamp OmniGenie -genie amr -bin_dir /path/to/proteins -bin_ext faa --orfs -out amr_omni
python -m latest.AMRGenie --help
```

Use a new/empty output directory. Nucleotide input uses Prodigal before the
protein search; this does not add rRNA or variant analysis. GenBank input uses
existing translated CDSs and skips untranslated/pseudogene features.

`-cat` accepts a panel drug class (for example `beta_lactam`, `macrolide`,
`tetracycline`, `oxazolidinone`), a panel antibiotic (`linezolid`), or
`context_domains` for broad domains alone. Drug/antibiotic filters select
associated broad profiles as well as curated profiles. Targets with no searched
model are explicitly marked as unsearched in the marker report. Shared domain
profiles can be associated with more than one drug class.

The optional override is `-hmm_dir` or `amr_hmms`; profiles must match the
versioned manifest. `--makeplots`, `--norm`, and other shared options work as for
the other genies.

Live progress is enabled by default, showing percent of samples completed,
sample counts, elapsed time, approximate ETA, current stage, and filename.
ETA starts after the first sample completes; mixed sample sizes can change the
estimate. The stage and elapsed time refresh during external searches. Use
`--no-progress` to suppress this display. See the main README for log behavior
and the sample-based estimate's limits.

## Coverage

| Requested markers | Curated HMM coverage | Interpretation |
|---|---|---|
| mecA, mecC | Separate MecA and MecC models | AMR-family evidence; exact alleles not assigned |
| blaZ | BlaZ and mecC-type BlaZ models | Regulation/expression not assessed |
| erm(A/B/C) | Separate models | Induction/regulatory variation not assessed |
| erm(T) | Broad Pfam methyltransferase domain only | No Erm(T)-specific call |
| msr(A/B) | Msr(A) and parent Msr-family models | Parent cannot assign Msr(B) specifically |
| tet(K/L) | Separate models and Tet(K/L/45) parent | Parent remains a group-level call |
| tet(M/O) | Tet(M) and Tet(M/W/O/S) parent | Parent cannot assign Tet(O) specifically |
| aac(6')-Ie-aph(2'')-Ia | Separate AAC and APH component models | Both on one protein produce paired architecture evidence; neither component alone identifies the fusion |
| lnu(A/B) | Separate models | AMR-family evidence |
| vga(A) | Vga-family model | Cannot assign Vga(A) specifically |
| dfrA/dfrS1 | Broad DHFR domain only | No specific model; NCBI places DfrS1 under dfrC, distinct from its DfrA-family HMM |
| dfrG/K | DfrG and DfrD/G/K parent models | Parent cannot assign DfrK specifically |
| native S. aureus dfrB | Broad DHFR domain only | Requires allele analysis; distinct from the short acquired DfrB family |
| cfr | Cfr-family model | Family evidence does not resolve all alleles or their drug effects |
| optrA | OptrA model | AMR-family evidence |
| poxtA | Broad ABC ATPase domain only | No PoxtA-specific call |
| vanA, vanH, vanX | VanA, VanH, VanH-A/Pt, VanX models | Components do not establish a functional VanHAX operon |
| gyrA, grlA/parC, rpoB, rplC, rplD | Shared family/domain profiles | Gene/domain presence is not a resistance-associated variant |
| walK/R, vraS/R, graR/S, cls2 | Shared regulator/kinase/PLD domains | These broad domains cannot identify the specific requested genes |
| mprF | MprF-associated synthase TM profile PF03706 | Native-family context; resistance-associated variants not assessed |
| 23S rRNA | Not searched | Requires nucleotide variants and rRNA copy-fraction analysis |

`latest/manifests/AMRGenie_panel.json` lists each of the 41 individual targets,
model associations, specificity, mechanism, panel drug classes, antibiotics, and
interpretation. `latest/manifests/AMRGenie.tsv` records all 46 active profiles,
source accessions, exact thresholds, checksums, and upstream classification.

## CSV reports

| File | Contents |
|---|---|
| `summary.csv`, `amrgenie-summary.csv` | Passing protein/model hits, with original protein IDs, sequences, scores, positions when available, mechanism, panel drug classes/antibiotics, evidence type, candidate targets, specific family targets, upstream NCBI classes/subclasses, interpretation, and fusion architecture evidence |
| `amr_family_hits.csv` | Detailed rows restricted to curated AMR-family HMMs; broad Pfam domains excluded |
| `amr_category_summary.csv` | One row per sample and panel drug class; separate distinct-protein counts for curated families and broad domains, family names/models, searched-model count and sample status |
| `amr_marker_summary.csv` | One row per sample and target, including all zero-hit/unassessed targets; separate specific-family, group-family, broad-domain and paired-component protein counts, model coverage and interpretation |
| `counts.csv` | Standard model-by-sample matrix |
| `categories.csv` | Standard category-by-sample matrix; Pfam profiles are in `context_domains` |
| `domains.tsv` | All passing domain alignments, including suppressed parent-model alignments |
| `run.json` | Shared provenance plus panel checksum and explicit flags that variants, rRNA, and phenotype are unassessed |

Drug classes and antibiotics in the AMR summaries follow the supplied panel's
associations. They are not comprehensive substrate ranges. The detailed CSV's
`source_drug_class` and `source_drug_subclass` preserve NCBI's model annotations,
which may be broader or different from a panel association. A panel association
is not evidence for resistance to every listed drug.

The two additional count summaries always contain **raw distinct-protein
counts**, even with `--norm`. The usual `counts.csv` and `categories.csv` retain
MagicLamp's normalization behavior. Two component models on one fusion protein
count as one protein within a class. A protein may occur in multiple drug
classes; totals across classes are not additive. A broad-domain count for a
candidate target does not establish that target's presence.

Reviewed parent models are suppressed from summary rows only when a matching
child model hits the same protein. Raw domain output retains them. Competing
sibling models remain visible rather than selecting a gene by comparing scores
from different HMMs. No genomic VanHAX completeness call is made; GenBank/genome
input provides coordinates and neighborhoods for inspection.

Marker `status` values:

| Status | Meaning |
|---|---|
| `family_detected` | A specific family HMM passed both curated cutoffs; not an exact allele or phenotype call |
| `group_family_detected` | A broader curated AMR group passed; the requested member is unresolved |
| `paired_components_detected` | AAC and APH component models passed on the same protein; intact function still needs inspection |
| `partial_components_detected` | At least one component passed, but no same-protein pair |
| `broad_domain_only` | Only associated broad domains passed; target identity/resistance are unresolved |
| `no_family_hit` | Specific model(s) searched with no passing hit; not a susceptibility or definitive gene-absence call |
| `not_resolved_by_panel` | No passing evidence and no specific family assay; not a gene-absence call |
| `not_assessed_nucleotide` | 23S rRNA was not analyzed |
| `not_searched_category_filter` | No model for the target was selected by `-cat` |
| `no_translated_proteins` | Input contained no translated proteins to search |

## Sources, refresh, and verification

NCBI database version **2026-10-29.1**, retrieved 2026-12-09. Original profiles
and metadata came from the [NCBIfam-AMRFinder collection](https://ftp.ncbi.nlm.nih.gov/hmm/NCBIfam-AMRFinder/latest/).
The parent/child relationships used here were checked against NCBI's
`ReferenceGeneHierarchy`/`fam.tsv`. Pfam profiles came from the official
[InterPro API](https://www.ebi.ac.uk/interpro/api/); each version and checksum is
recorded in `hmms/amr/sources.json`. Attribution links are in the library README.
Both sequence and domain TC/GA thresholds are enforced. No cutoffs were newly
calibrated for phenotype prediction.

```bash
# Download to a temporary staging area; refuse changed checksums.
python scripts/update_amr_hmms.py
# Deliberately accept changed models; review and commit profiles and manifests.
python scripts/update_amr_hmms.py --update
# Reuse an explicit download cache, including for offline reproduction.
python scripts/update_amr_hmms.py --cache /path/to/source_cache

magiclamp validate -genie AMRGenie
python -m unittest discover -s tests -v
```

NCBI accessions are pinned in the reviewed panel. A removed/reversioned accession
requires reviewing the panel rather than silently replacing it. With `--cache`,
existing downloads are reused; use a new cache or remove downloaded source files
to fetch upstream changes. Updates stage and validate all profiles before
writing the active library.

Tests include 30 NCBI reference proteins: 22 acquired-marker controls, three
unresolved acquired markers, and five native-target controls. They check the
expected family/domain hits, prevent native/broad evidence from becoming an AMR
family call, and preserve the DfrS1 naming distinction. Fixture headers, sequence
checksums, source URLs, and database version are in
`tests/fixtures/amr_reference_controls.json`. Separate tests cover parent
suppression, sibling retention, split versus same-protein fusion components,
category filtering, and zero-hit samples. Shared tests exercise real HMMER with
protein and GenBank inputs for every genie. These are software/reference checks;
they do not establish sensitivity or specificity against phenotypic AST.
