# AMRGenie

AMRGenie adds the supplied *Staphylococcus aureus* AMR marker panel to the
maintained MagicLamp suite. It searches proteins against 27 original curated
AMR-family HMMs, seven supporting regulatory HMMs, and 19 original Pfam HMMs.
All NCBI HMMs retain their curated TC thresholds. The Pfam profiles include every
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
bash setup.sh --install-only --name magiclamp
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

If your environment has another name, such as `magiclamp4`, use that name for
both `conda activate` and the installer's `--name` argument.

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
| vanA, vanH, vanX | VanA, VanH, VanH-A/Pt, VanX models | Local core order/strand assessed; components alone do not establish a functional operon |
| Supporting regulators | BlaI, BlaR1, MecI (two types), MecR1, VanR-A, multi-type VanS | Supporting context only; not independent AMR determinants or new phenotype targets |
| gyrA, grlA/parC, rpoB, rplC, rplD | Shared family/domain profiles | Gene/domain presence is not a resistance-associated variant |
| walK/R, vraS/R, graR/S, cls2 | Shared regulator/kinase/PLD domains | These broad domains cannot identify the specific requested genes |
| mprF | MprF-associated synthase TM profile PF03706 | Native-family context; resistance-associated variants not assessed |
| 23S rRNA | Not searched | Requires nucleotide variants and rRNA copy-fraction analysis |

`latest/manifests/AMRGenie_panel.json` lists each of the 41 individual targets,
model associations, specificity, mechanism, panel drug classes, antibiotics, and
interpretation. `latest/manifests/AMRGenie.tsv` records all 53 active profiles,
source accessions, exact thresholds, checksums, and upstream classification.

## CSV reports

| File | Contents |
|---|---|
| `amr_clusters.txt` | Readable review with a legend, assessment counts, reasons, and `####` before every cluster; genes sorted by genomic position |
| `amr_clusters.csv` | Visual CSV containing `####` separator rows between groups; do not use it for quantitative counts |
| `amr_hit_assessment.csv` | Compact, separator-free CSV with assessment, candidate/exclusion decision, reason, coordinates and underlying context fields |
| `summary.csv`, `amrgenie-summary.csv` | Passing protein/model hits, with original protein IDs, sequences, scores, positions when available, mechanism, panel drug classes/antibiotics, evidence type, candidate targets, specific family targets, upstream NCBI classes/subclasses, interpretation, and fusion architecture evidence |
| `amr_family_hits.csv` | Detailed rows restricted to curated AMR-family HMMs; broad Pfam domains excluded |
| `amr_category_summary.csv` | One row per sample and panel drug class; separate distinct-protein counts for curated families and broad domains, family names/models, searched-model count and sample status |
| `amr_marker_summary.csv` | One row per sample and target, including all zero-hit/unassessed targets; separate specific-family, group-family, broad-domain and paired-component protein counts, model coverage and interpretation |
| `amr_context_supported.csv` | Family hits with a supported VanHAX core, optional regulatory neighborhood, or ordered same-protein AAC/APH architecture |
| `amr_prioritized_hits.csv` | Supported candidates plus curated AMR-family candidates without a mandatory context requirement; excludes isolated system/fusion components, regulators alone, and broad domains |
| `amr_neighborhoods.csv` | One row per focal curated/regulatory-family protein with coordinates and directly bounded partners, ORF/bp gaps, supporting genes, rule/evidence labels, and boundary warnings; header only for protein-only/disabled clustering |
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
from different HMMs. GenBank/genome input supports a local VanHAX **core**
completeness label; this does not establish a complete functional operon.

## Neighborhood assessment and false-positive risk

AMRGenie defaults to `-d 10`; other genies retain `-d 5`. The AMR-specific
`--amr-max-span-bp` defaults to 20000. Both are exploratory limits, not validated
clinical cutoffs. Clusters must fit within the total ORF and bp bounds, preventing
chains of nearby hits from producing arbitrarily large clusters. Individual
mechanism assessment uses direct pairwise distances independently of cluster
partitions. Focal windows in the neighborhood CSV may overlap.

```bash
MagicLamp.py AMRGenie -bin_dir genomes -bin_ext fna -out amr_context -t 24 \
  -d 10 --amr-max-span-bp 20000
```

| Rule | Additional evidence | Limits |
|---|---|---|
| VanHAX core | Three distinct proteins with specific VanH, VanA and VanX family hits, all pairwise local on one contig, one strand, H-A-X order in transcription direction | Reports `3/3 core`; not a functional operon or resistance prediction. VanR-A/VanS-family partners are recorded separately; the VanS model does not resolve the VanA-specific sensor allele |
| BlaZ regulatory context | Separate local BlaI and BlaR1 proteins, also local to each other | Optional support; missing regulators never remove a BlaZ family hit. Divergent transcription is allowed |
| Mec regulatory context | Separate local MecI/MecR1 or BlaI/BlaR1 proteins | Optional support; regulator deletion/disruption occurs in resistant strains. Does not type SCCmec |
| AAC/APH fusion | Passing AAC and APH alignments on the same protein, AAC before APH at both alignment ends, at most 20 aligned amino acids of overlap | Nearby separate genes do not establish the fusion. The overlap allowance is an exploratory boundary tolerance; architecture is not proof of intact function |
| Broad domains/native targets | Explicit specificity/variant-analysis warning | Generic ligase, ABC, MFS, regulator and other domains are never converted to AMR genes through proximity |

These are explainable evidence labels. No gene is declared a **proven false
positive** solely because its neighbors were not detected. An isolated VanH/VanX
or incomplete VanHAX set warrants review of the proposed system; the sequence
may still be a real gene, a different system component, or separated by an
assembly break. Native target genes still require variant analysis. No mutation
caller or genotype-to-phenotype model is added.

New fields in the detailed summary and family reports:

- `amr_evidence`: `context_supported_candidate`, `fusion_architecture_supported`,
  `amr_family_candidate`, `system_component_requires_review`,
  `component_requires_review`, `regulatory_context_only`, `broad_family_only`,
  or `variant_analysis_required`.
- `context_requirement`, `context_rule`, `context_annotation`: explain whether
  context is required for the proposed mechanism, optional, or unassessed.
- `context_genes`, `context_proteins`, `neighbor_intervening_cds`,
  `neighbor_bp_gaps`, `missing_context_genes`, `context_regulators`: record
  directly local curated-family evidence. Generic Pfam hits cannot fill a
  required gene slot. Empty missing-gene fields do not certify a full operon.
- `neighborhood_span_bp`, `neighborhood_orf_span`: supported system spans.
- `domain_architecture_status`: ordered same-protein fusion evidence, a single
  component, or conflicting arrangement.
- `false_positive_risk`: specificity/system warnings, not probabilities.
  `not_determined` is not a statement that a hit is functional or error-free.
- `contig_boundary`, `contig_length`, `contig_circular`: flag loci near linear
  contig ends or an unjoined circular origin. Unknown lengths remain explicit.

Protein FASTA has no genomic coordinates. With `--orfs` or `--no-cluster`,
genomic support remains unassessed; same-protein domain architecture can still
be evaluated. Contigs, samples, and circular origins are never joined to create
a neighborhood. GenBank CDS ranks include skipped/pseudogene features. Missing
families excluded by `-cat` are identified as unsearched when assessing VanHAX.

The existing AMR-family counts remain raw family evidence. Additional marker
and category count columns separate regulatory support and context-supported
candidates, so missing context does not silently erase the original detections.

The versioned rule description and references are in
`latest/manifests/AMRGenie_context.json`, checksummed in each run:

- [Tn1546/VanHAX and regulatory components](https://doi.org/10.1128/AAC.49.1.470-472.2005).
- [Bla/Mec regulation and disrupted mec regulators](https://doi.org/10.1038/s41586-022-05583-3).
- [AAC/APH bifunctional domain architecture](https://doi.org/10.1107/S1399004714017775).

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

## Readable cluster review and report-only regeneration

Use `amr_clusters.txt` as the entry point for manual review. It contains one
`####`-delimited block per sample/contig/cluster, including singleton clusters.
Each hit has its HMM family, a clear assessment and reason, and the stored context
explanation. Identically named cluster IDs in different samples or contigs stay
separate. Hits without a cluster ID are explicitly shown as unclustered protein
groups, without inventing genomic neighborhoods from protein identifiers.

The original `summary.csv` remains a machine-readable inventory of all passing
protein-family hits. It is not a list of confirmed functional AMR pathways.
`amr_prioritized_hits.csv` includes curated AMR-family candidates without a
mandatory neighbor requirement, so it can resemble `amr_family_hits.csv` when
most detections fall in that class. `amr_context_supported.csv` is genetic-context
or domain-architecture support, not experimental confirmation of AMR function.

The new `amr_assessment` labels make the distinctions explicit:

| Label | Meaning | `exclude_from_determinant_calls` |
|---|---|---|
| `CONTEXT_SUPPORTED_CANDIDATE` | Proposed mechanism has genetic neighborhood support; activity untested | `no` (candidate only) |
| `FUSION_ARCHITECTURE_SUPPORTED` | Expected ordered same-protein AAC/APH architecture; activity untested | `no` (candidate only) |
| `AMR_FAMILY_CANDIDATE` | Curated family match without a mandatory context requirement; group/allele uncertainty may remain | `no` (candidate only) |
| `NOT_AMR_EVIDENCE` | Nonspecific family/domain hit cannot establish an AMR determinant | `yes`, for this hit alone |
| `VARIANT_ANALYSIS_REQUIRED` | Native-target family presence is not resistance evidence | `yes`, from gene presence alone |
| `REGULATOR_ONLY` | Supporting regulation is not an independent determinant | `yes`, for this hit alone |
| `INCOMPLETE_OR_UNSUPPORTED_SYSTEM` | Proposed local multi-gene system was not established | `review` |
| `SYSTEM_ARRANGEMENT_CONFLICT` | Local candidates fail required order/orientation | `review` |
| `FUSION_NOT_ESTABLISHED` | Requested fusion was not established; separate components can still have independent resistance activity | `review` |
| `CONTEXT_NOT_ASSESSED` | Required genomic context is unavailable/disabled | `not_assessed` |
| `ASSESSMENT_UNAVAILABLE` | Stored evidence is missing/unrecognized | `not_assessed` |

An exclusion decision is about interpreting a hit as an AMR determinant. It does
not mean the HMM match is statistically spurious, the gene is absent, or the
isolate is susceptible. Missing partners do not prove a false-positive gene.
Every label has an `assessment_reason`; the underlying evidence and original
counts remain available. The review counts protein/model rows, not distinct genes.

After updating the installed package, regenerate review files from completed
AMRGenie 4.2+ results without repeating the searches:

```bash
MagicLamp.py AMRGenie \
  --report-only /path/to/amr_context_results \
  -out /path/to/amr_cluster_review

less /path/to/amr_cluster_review/amr_clusters.txt
```

The input may also be a detailed `summary.csv` or gzip-compressed summary. A
directory lookup prefers `summary.csv`, then `summary.csv.gz`, then the familiar
`amrgenie-summary.csv`/`.csv.gz` aliases. Sequences are discarded while loading
the review data. Neither search executables nor HMM databases are searched.
The default output is a new `amr_review` subdirectory of the source results;
an explicit output must likewise be new or empty. Source files are preserved.

`amr_review-run.json` records source checksums, original version/parameters,
and the reporting version. This mode reformats existing evidence; it does not
reassess gene neighborhoods, recover missing coordinates, call variants, or
determine gene function. Pre-4.2 summaries without stored `amr_evidence` need a
context-capable analysis first. A present source manifest must identify a
completed AMRGenie run.

Neighborhood tests add positive and conflicting GenBank loci from those reference
proteins, both-strand core arrangements, distance/bp limits, cross-contig and
transitive-chain counterexamples, same-protein component checks, optional
regulator behavior, contig-boundary flags, protein-only limitations, and the
OmniGenie alias. HMMER consensus controls check detection of all seven new
regulatory profiles without counting them as independent AMR determinants.
