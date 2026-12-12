# MagicLamp — latest

A shared, maintained suite for screening protein sequences and genomes against
curated HMM libraries. `MagicLamp.py` dispatches only the `latest/` package
(version 4.2.1). Historical implementations are labeled and retained in `legacy/`.
AbxGenie and BTEXGenie are excluded from this version.

## Install

[Complete installation and GramGenie walkthrough](docs/INSTALL.md) includes
Miniforge setup, prerequisites, input formats, outputs, upgrades, and an offline
installation test.

```bash
git clone https://github.com/Middle-Author-Bioinformatics/MagicLamp.git
cd MagicLamp
bash setup.sh --name magiclamp --plots
conda activate magiclamp
magiclamp doctor --smoke-test --plots

# One assembled nucleotide FASTA per genome; use your own paths.
magiclamp GramGenie -bin_dir /path/to/genomes -bin_ext fna \
  -out /path/to/gramgenie_results -t 24 --makeplots
```

The installer creates a new environment and installs a normal package including
its HMM profiles/manifests and FeGenie reference sequences. It does not require
keeping the clone in place. The commands `magiclamp` and `MagicLamp.py` both work
from any directory; direct `python MagicLamp.py` execution in a checkout remains
supported. Bundled analyses work offline after setup.

The core environment declares Python 3.11, HMMER, Prodigal, BLAST+, Biopython,
pip, setuptools, and wheel. `--plots` adds matplotlib/numpy. HMMER, Prodigal, and
BLAST+ are external programs; pip alone cannot install them. R, DIAMOND, BIT,
MetaBAT, external FeGenie clones, and additional model downloads are not needed.
See `environment.yml`, `environment-plots.yml`, and `pyproject.toml` for bounds.

Omit `--plots` for tables only. Existing environments are not deleted; choose
another `--name`, or use `--install-only` after provisioning dependencies.
The installer does not alter global channel settings or shell startup files.
`--dry-run` shows the selected specification. Normal package updates require
reinstalling; use `pip install -e .` only when intentionally developing in place.

Libraries resolve from the checkout or installed data package. An explicit
`-hmm_dir` takes precedence over the library's optional `*_hmms` environment
variable; the bundled library is the default. Remove stale overrides from older
installations. All built-in overrides must match the versioned manifests.

## Three input modes, consistent across every genie

```bash
# Protein FASTA: retain original IDs; no genomic clustering.
python MagicLamp.py GramGenie -bin_dir proteins -bin_ext faa --orfs -out gram_proteins

# Annotated GenBank: use CDS translations and cluster by genomic gene order.
python MagicLamp.py GramGenie -bin_dir annotations -bin_ext gbk --gbk -out gram_genbank

# Nucleotide FASTA: predict proteins with Prodigal, then cluster.
python MagicLamp.py FeGenie -bin_dir genomes -bin_ext fna -out iron_genomes -t 4
```

`--orfs` and `--gbk` are mutually exclusive. `--proteins` is an alias for
`--orfs`. Protein names never imply genomic positions, including Prodigal-like
names. GenBank input uses existing `/translation` qualifiers; pseudogenes and
untranslated CDSs are skipped but still contribute to gene-order gaps. It does
not call Prodigal or translate missing CDSs automatically.

Clustering uses sample and contig boundaries and the genomic CDS order, with
`-d 5` allowing up to five intervening CDSs between neighboring hits. Clusters
are connected neighborhoods, can include singletons, ignore strand, and do not
wrap across a circular chromosome origin. Use `--no-cluster` to disable them for
GenBank/nucleotide input. Protein input always disables them.
AMRGenie instead defaults to `-d 10` and bounds the total group span by both
10 intervening CDSs between the outermost hits and `--amr-max-span-bp 20000`.
Its mechanism-specific support uses direct distances rather than transitive
cluster membership. Other libraries retain their default of five intervening CDSs.

Use `--meta` only for Prodigal metagenomic mode on nucleotide FASTA. Other common
options are `-t`, `-cat`, `--norm`, `-inflation` (default 1000 proteins), `-ref`
(reference FASTA for separate BLASTP evidence), and `--makeplots`. Run
`python MagicLamp.py GENIE --help` for the exact options. Output directories must
be new or empty. External command failures stop the run and record failure;
unknown options are rejected.

Runs show live progress on stderr: percent completed, finished/total samples,
elapsed time, estimated remaining sample-processing time, the current stage,
and the sample filename. Terminals refresh one line every second, including
while Prodigal, HMMER, or BLASTP is running. Redirected logs use ordinary lines
at sample boundaries and every 30 seconds. Use `--no-progress` to hide it.
Percent is based on completed samples, not HMMER's internal search progress.
ETA starts after the first finished sample and assumes similar sample runtimes;
it is approximate for mixed sample sizes and excludes final report/plot writing.
A single-sample run shows its stage and elapsed time but cannot estimate ETA.
The display reaches 100% only after reports and the final run manifest are saved.

## Maintained commands and models

| Command | Library | Profiles | Threshold policy |
|---|---|---:|---|
| FeGenie | `hmms/iron` | 192 | Curated sequence score + E ≤ 0.1 |
| LithoGenie | `hmms/litho` | 138 | Curated sequence score + E ≤ 0.1 |
| Lucifer | `hmms/lux` | 19 | Curated sequence score + E ≤ 0.1 |
| ATPGenie | `hmms/atp` | 17 + 4 classifiers | TC; separate proteolipid classification |
| PortGenie | `hmms/portna` | 21 | TC |
| RnfGenie | `hmms/rnf` | 6 | TC |
| MotiliGenie | `hmms/motility` | 61 | TC |
| RiboGenie | `hmms/ribo` | 266 | TC |
| ResistiGenie | `hmms/resist` | 55 | TC |
| AMRGenie | `hmms/amr` | 27 AMR + 7 regulatory + 19 broad-domain profiles | NCBI TC; Pfam GA for separate context evidence |
| SporeGenie | `hmms/spore` | 83 | TC |
| GasGenie | `hmms/gas` | 26 | Curated sequence score + E ≤ 0.1 |
| PlasticGenie | `hmms/plastics` | 50 | TC |
| GramGenie | `hmms/gram` | 6 | Pfam GA, sequence and domain |
| OmniGenie | Selected supported library | As above | Same engine and policy |
| HmmGenie | User-supplied library | Variable | GA/TC; explicit E-value otherwise |

GA and TC policies apply both sequence and domain thresholds. Score policies
retain their original curated sequence cutoffs, without inventing domain
thresholds. Exact files, scores, categories, annotation sources, and SHA-256
checksums are versioned under `latest/manifests/`. Only manifest-listed models
are active; other source profiles under `hmms/` are not automatically searched.
24 FeGenie files without a matching curated cutoff are listed in
`latest/manifests/FeGenie_excluded.tsv` and are inactive. Missing legacy category
annotations are explicitly `unclassified`, with HMM header descriptions retained.
No new phenotype-specific cutoffs have been calibrated in this release.

```bash
python MagicLamp.py OmniGenie -genie atp -bin_dir proteins -bin_ext faa --orfs -out atp_out
python MagicLamp.py HmmGenie -hmm_dir my_profiles -bin_dir proteins -bin_ext faa --orfs -out custom_out
# If custom profiles have no GA/TC, choose an E-value explicitly:
python MagicLamp.py HmmGenie -hmm_dir my_profiles --cutoff evalue -eval 1e-10 -bin_dir proteins -bin_ext faa --orfs -out custom_evalue_out
```

OmniGenie resolves the same named libraries, including nested ATP/iron layouts;
`-genie antibiotics` and `-genie btex` are rejected. HmmGenie accepts complete,
single-profile, amino-acid HMMER3 `.hmm`/`.HMM` files recursively. Custom libraries
are explicitly user-selected and are not certified marker sets.

FeGenie runs the bundled Geobacter and Thermincola reference FASTAs by default;
`--skip-reference` explicitly skips those searches. `--heme` and `--hematite`
report legacy motif candidates across proteins. ATPGenie retains its two-pass
subunit/proteolipid workflow; RnfGenie reports local six-subunit completeness.
See [migration and scientific interpretation](docs/MIGRATION.md) before comparing
with old results.

## Common outputs

| File | Meaning |
|---|---|
| `summary.csv` | One row per passing sample/protein/model; original ID, annotation, sequence, scores, coordinates/context when available |
| `domains.tsv` | All passing domain alignments, including repeated domains |
| `counts.csv` | Protein counts by model and sample, including zero-hit samples |
| `categories.csv` | Distinct proteins per category and sample |
| `samples.tsv` | Protein totals, hit totals, and sample search status |
| `clusters.tsv` | Coordinate-supported neighborhoods; header only for `--orfs` |
| `reference_hits.tsv` | Separate BLASTP reference evidence; not merged into HMM calls |
| `run.json` | Inputs/models/reference checksums, software versions, commands, parameters, and completion/failure status |
| `ORF_calls/`, `HMM_results/` | Search sequences, ID maps, predictions, raw search output, logs |
| `context_supported.csv` | FeGenie subset with explicit supporting context/sequence labels |
| `motif_hits.tsv` | FeGenie motif candidates, when requested |
| `heatmap.png` | Optional plot of the same `counts.csv` values |

`GENIE-summary.csv`, `GENIE.heatmap.csv`, and `GENIE-run.json` aliases use a
lowercase genie name. Alias filenames are familiar; their schemas follow latest.
Counts represent proteins, not domain repeats. A protein can count in multiple
models/categories. `--norm` reports proteins per `-inflation` total input/predicted
proteins. Zero-hit samples have zeros; samples without translated proteins have
blank normalized values because the denominator is zero.

A passing HMM is evidence of sequence similarity, not proof of drug resistance,
EET, substrate specificity, iron metabolism, or a Gram-positive phenotype.
GramGenie's six requested Pfam profiles are cell-wall-associated domains and
sortase; individual matches do not establish cell-wall anchoring or taxonomy.
ResistiGenie's historical stress/resistance annotations also need biological
interpretation; this release does not convert them into validated AMR calls.

## AMRGenie: S. aureus marker panel

AMRGenie screens the supplied *S. aureus* AMR target panel using original NCBI
AMRFinder family profiles and separate Pfam domain profiles. It runs through the
same engine as the other genies and supports all three input modes above.

```bash
magiclamp AMRGenie -bin_dir /path/to/genomes -bin_ext fna -out amr_results -t 24
# Existing protein predictions:
magiclamp AMRGenie -bin_dir /path/to/proteins -bin_ext faa --orfs -out amr_proteins -t 24
```

Alongside the common outputs, `amr_family_hits.csv` contains curated AMR family
evidence, `amr_category_summary.csv` groups distinct proteins by the panel's drug
classes, and `amr_marker_summary.csv` reports coverage/status for all 41 targets
in every sample. Broad domains are counted separately from AMR-family evidence.
The detailed CSV includes mechanism, candidate targets, source classification,
and interpretation. These reports do not predict susceptibility.

AMRGenie now assesses bounded genomic neighborhoods: VanH-A-X order/strand,
optional mec/bla regulatory partners, and ordered AAC/APH domains on the same
protein. `amr_context_supported.csv` contains context/architecture-supported
candidates; `amr_prioritized_hits.csv` also retains AMR families without a
mandatory neighborhood requirement. `amr_neighborhoods.csv` lists each focal
curated-family protein and its directly local partners, ORF gaps, and bp gaps.
Regulatory profiles are support-only and do not count as independent resistance
determinants. Broad domains are never promoted through proximity. Isolated
multi-gene components are flagged for review, not declared proven false positives.

Start visual inspection with `amr_clusters.txt` or `amr_clusters.csv`: genes are
sorted within each sample/contig/cluster, and each group begins with `####`.
The CSV is a visual report; use the separator-free `amr_hit_assessment.csv`
for filtering and analysis. It puts a plain assessment, exclusion/review decision,
and explanation ahead of the detailed coordinates and HMM evidence. Nonspecific
domains, native targets requiring variants, regulators alone, incomplete systems,
and supported candidates are explicitly distinguished. None establishes measured
AMR activity or susceptibility.

Existing AMRGenie 4.2+ results can generate these reports without rerunning HMMER:

```bash
MagicLamp.py AMRGenie --report-only /path/to/amr_context_results \
  -out /path/to/amr_cluster_review
```

The source can be a results directory or detailed `summary.csv`/`.csv.gz` file.
The review directory must be new/empty; original results are preserved. This
command reformats stored evidence, with source checksums recorded in
`amr_review-run.json`; it performs no new HMM, neighborhood, or variant analysis.

Several requested genes have group-level HMMs or broad domains only. Native
targets require variant analysis; 23S rRNA requires nucleotide analysis and is
explicitly unassessed. [AMRGenie documentation](docs/AMRGenie.md) lists coverage,
unresolved targets, statuses, output schemas, and reproducible model updates.

## Development and status

```bash
python MagicLamp.py validate
python -m unittest discover -s tests -v
```

CI installs HMMER, Prodigal, BLASTP, and Biopython and checks all maintained
commands with protein and GenBank inputs. Tests also cover profile parsing,
threshold boundaries, repeat retention, zero samples, coordinate gaps, exclusions,
failed runs, and installer registration. They validate implementation, not
biological sensitivity/specificity. Optional plots are tested when installed.

To refresh GramGenie's six original Pfam models:
`python scripts/update_gram_hmms.py --update`. Review and commit both the library
manifest and `latest/manifests/GramGenie.tsv`; without `--update`, changed upstream
checksums are rejected. Other libraries require a reviewed manifest update.

- [Migration and interpretation](docs/MIGRATION.md)
- [Baseline repository audit](docs/REPOSITORY_AUDIT.md)
- [Consolidation verification](docs/LATEST_VALIDATION.md)
- [Historical material and status](legacy/README.md)

The repository retains its existing [license](LICENSE). Preserve original model
attribution and check upstream terms when redistributing HMM collections.
