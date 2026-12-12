"""Readable cluster review and explicit hit assessments, including offline backfill."""
import argparse
from collections import Counter, defaultdict
import csv
from datetime import datetime, timezone
import gzip
import hashlib
import json
from pathlib import Path
import sys
from . import __version__

FIELDS = ["amr_assessment", "amr_candidate_status", "exclude_from_determinant_calls", "assessment_reason"]
REVIEW_FIELDS = ["sample", "amr_assessment", "amr_candidate_status", "exclude_from_determinant_calls",
    "assessment_reason", "cluster_id", "contig", "gene_order", "start", "end", "strand", "protein_id",
    "gene", "model", "accession", "evidence_type", "amr_evidence", "context_status", "context_rule",
    "missing_context_genes", "context_regulators", "domain_architecture_status", "contig_boundary",
    "context_annotation", "target_candidates", "specific_targets"]
LEGEND = {
    "CONTEXT_SUPPORTED_CANDIDATE": "Genetic neighborhood supports the proposed mechanism; activity and susceptibility are not tested.",
    "FUSION_ARCHITECTURE_SUPPORTED": "Ordered same-protein AAC/APH domains support the fusion architecture; activity is not tested.",
    "AMR_FAMILY_CANDIDATE": "Curated AMR-family match, without a mandatory neighbor requirement; group/allele specificity can remain unresolved.",
    "NOT_AMR_EVIDENCE": "Nonspecific family/domain hit; exclude this hit alone from AMR determinant calls, even with a small E-value.",
    "VARIANT_ANALYSIS_REQUIRED": "Native-target family presence is not resistance evidence; identify the gene and inspect relevant variants.",
    "REGULATOR_ONLY": "Supporting regulator; not an independent AMR determinant.",
    "INCOMPLETE_OR_UNSUPPORTED_SYSTEM": "The required local multi-gene system is not established. Missing context is not proof of an erroneous gene hit.",
    "SYSTEM_ARRANGEMENT_CONFLICT": "Candidates occur locally but fail the required arrangement. Inspect order, orientation and assembly.",
    "FUSION_NOT_ESTABLISHED": "The requested fusion is not established. Separate AAC/APH proteins may still have independent resistance activity.",
    "CONTEXT_NOT_ASSESSED": "Required genomic context was not assessed; protein-only input or disabled clustering cannot establish it.",
    "ASSESSMENT_UNAVAILABLE": "Stored evidence is missing or unrecognized; do not infer AMR or a false-positive hit.",
}


def classify(row):
    evidence, kind = row.get("amr_evidence", ""), row.get("evidence_type", "")
    if kind == "regulatory_context" or evidence == "regulatory_context_only":
        label, status, exclude = "REGULATOR_ONLY", "not_evidence_alone", "yes"
    elif evidence == "variant_analysis_required":
        label, status, exclude = "VARIANT_ANALYSIS_REQUIRED", "not_evidence_alone", "yes"
    elif kind == "broad_domain" or evidence == "broad_family_only":
        label, status, exclude = "NOT_AMR_EVIDENCE", "not_evidence_alone", "yes"
    elif evidence == "context_supported_candidate":
        label, status, exclude = "CONTEXT_SUPPORTED_CANDIDATE", "supported_candidate", "no"
    elif evidence == "fusion_architecture_supported":
        label, status, exclude = "FUSION_ARCHITECTURE_SUPPORTED", "supported_candidate", "no"
    elif evidence == "amr_family_candidate":
        label, status, exclude = "AMR_FAMILY_CANDIDATE", "family_candidate", "no"
    elif evidence == "system_component_requires_review":
        if row.get("context_status") == "not_assessed":
            label, status, exclude = "CONTEXT_NOT_ASSESSED", "not_assessed", "not_assessed"
        elif row.get("context_status") == "vanHAX_arrangement_conflict":
            label, status, exclude = "SYSTEM_ARRANGEMENT_CONFLICT", "review_required", "review"
        else:
            label, status, exclude = "INCOMPLETE_OR_UNSUPPORTED_SYSTEM", "review_required", "review"
    elif evidence == "component_requires_review":
        label, status, exclude = "FUSION_NOT_ESTABLISHED", "review_required", "review"
    else:
        label, status, exclude = "ASSESSMENT_UNAVAILABLE", "not_assessed", "not_assessed"
    reason = LEGEND[label]
    missing = row.get("missing_context_genes", "")
    if missing:
        reason += " Missing local components: " + str(missing) + "."
    if row.get("contig_boundary") in {"near_linear_contig_end", "near_circular_origin"} and status == "review_required":
        reason += " Contig/origin boundary may limit neighborhood recovery."
    return dict(zip(FIELDS, [label, status, exclude, reason]))


def annotate(rows):
    for row in rows:
        row.update(classify(row))


def clean(value):
    return " ".join("".join(c if c.isprintable() else " " for c in str(value or "")).split())


def number(value):
    try:
        return int(value)
    except (ValueError, TypeError):
        return 0


def write_reports(out, rows, sample_names=()):
    """Keep machine-readable assessments separate from ####-delimited visual files."""
    out = Path(out)
    groups, counts = defaultdict(list), Counter()
    names = set(sample_names)
    for row in rows:
        names.add(row.get("sample", ""))
        counts[row["amr_assessment"]] += 1
        cluster = row.get("cluster_id", "")
        group = ("cluster", cluster) if cluster else ("unclustered_protein", row.get("protein_id", ""))
        groups[(row.get("sample", ""), row.get("contig", ""), *group)].append(row)
    def row_order(r):
        return (number(r.get("gene_order")), number(r.get("start")), r.get("protein_id", ""), r.get("model", ""))
    ordered = sorted(groups.items(), key=lambda item: (item[0][0], item[0][1],
        min(number(r.get("start")) for r in item[1]), item[0][2], item[0][3]))
    with (out / "amr_hit_assessment.csv").open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=REVIEW_FIELDS, extrasaction="ignore", lineterminator="\n")
        writer.writeheader()
        for _, members in ordered:
            writer.writerows(sorted(members, key=row_order))
    with (out / "amr_clusters.csv").open("w", newline="") as csvout, (out / "amr_clusters.txt").open("w") as report:
        writer = csv.DictWriter(csvout, fieldnames=REVIEW_FIELDS, extrasaction="ignore", lineterminator="\n")
        writer.writeheader()
        report.write("AMRGenie cluster review\n\n")
        report.write("This is genetic evidence, not a measurement of functional AMR or susceptibility.\n"
                     "NOT_AMR_EVIDENCE identifies a misleading AMR interpretation, not a proven erroneous HMM match.\n"
                     "Missing neighbors can reflect incomplete assemblies or unassessed context.\n"
                     "AMR_FAMILY_CANDIDATE and supported candidates still need biological validation.\n"
                     "Clusters are proximity groups, not inferred operons; singleton clusters are included.\n"
                     "Blank cluster IDs are shown as unclustered protein groups, never invented genomic clusters.\n"
                     "Counts below are protein/model hit rows, not distinct genes.\n\n")
        report.write("ASSESSMENT COUNTS AND KEY\n")
        for label, explanation in LEGEND.items():
            report.write("{}: {} -- {}\n".format(label, counts[label], explanation))
        report.write("\nSamples: {} | Hit rows: {} | Review groups: {}\n".format(len(names), len(rows), len(groups)))
        samples_with_hits = {key[0] for key in groups}
        no_hits = sorted(names - samples_with_hits)
        if no_hits:
            report.write("Samples with no passing HMM hits: " + "; ".join(clean(s) for s in no_hits) + "\n")
        for (sample, contig, kind, identifier), members in ordered:
            writer.writerow({"sample": "####"})
            writer.writerows(sorted(members, key=row_order))
            report.write("\n####\nSAMPLE: {}\n{}: {}\nCONTIG: {}\n".format(clean(sample),
                "CLUSTER" if kind == "cluster" else "UNCLUSTERED PROTEIN", clean(identifier), clean(contig) or "not available"))
            positions = [number(r.get("start")) for r in members if r.get("start") not in (None, "")]
            if positions:
                report.write("REGION: {}..{}\n".format(min(positions), max(number(r.get("end")) for r in members)))
            local = Counter(r["amr_assessment"] for r in members)
            report.write("ASSESSMENTS: " + "; ".join("{}={}".format(k, v) for k, v in sorted(local.items())) + "\n")
            if not any(r["amr_candidate_status"] in {"family_candidate", "supported_candidate"} for r in members):
                report.write("NO PRIORITIZED AMR DETERMINANT CANDIDATE IN THIS GROUP.\n")
            for row in sorted(members, key=row_order):
                report.write("\n  {} | {} | {}..{} ({}) | HMM {}\n".format(clean(row.get("protein_id")),
                    clean(row.get("gene")), clean(row.get("start")) or "?", clean(row.get("end")) or "?",
                    clean(row.get("strand")) or "?", clean(row.get("model"))))
                report.write("  ASSESSMENT: {}\n  REASON: {}\n".format(row["amr_assessment"], row["assessment_reason"]))
                if row.get("context_annotation"):
                    report.write("  CONTEXT: " + clean(row["context_annotation"]) + "\n")
                if row.get("domain_architecture_status"):
                    report.write("  DOMAIN ARCHITECTURE: " + clean(row["domain_architecture_status"]) + "\n")
    return dict(hit_rows=len(rows), review_groups=len(groups), samples=len(names), assessment_counts=dict(counts))


def checksum(path):
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1048576), b""):
            digest.update(chunk)
    return digest.hexdigest()


def regenerate(source, destination=None):
    source = Path(source).expanduser().resolve()
    if source.is_dir():
        directory = source
        source = next((source / name for name in ["summary.csv", "summary.csv.gz", "amrgenie-summary.csv",
                       "amrgenie-summary.csv.gz"] if (source / name).is_file()), None)
        if source is None:
            raise ValueError("No AMR summary.csv or compressed summary found")
    else:
        directory = source.parent
    if not source.is_file():
        raise ValueError("Summary file does not exist: " + str(source))
    out = Path(destination).expanduser().resolve() if destination is not None else directory / "amr_review"
    if out.exists() and (not out.is_dir() or any(out.iterdir())):
        raise ValueError("Review output must be a new or empty directory: " + str(out))
    original = {}
    manifest_path = directory / "run.json"
    if manifest_path.is_file():
        original = json.loads(manifest_path.read_text())
        if original.get("effective_library", original.get("genie")) != "AMRGenie":
            raise ValueError("Source run is not an AMRGenie analysis")
        if original.get("status") != "complete":
            raise ValueError("Source AMR run did not complete; review complete results instead")
    opener = gzip.open if source.suffix == ".gz" else open
    csv.field_size_limit(max(csv.field_size_limit(), 10000000))
    with opener(source, "rt", encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle)
        if not {"sample", "protein_id", "model", "amr_evidence", "evidence_type"} <= set(reader.fieldnames or []):
            raise ValueError("Review requires an AMRGenie 4.2+ detailed summary with stored amr_evidence fields")
        # Discard sequences and unused columns so a large summary stays manageable.
        rows = [{k: row.get(k, "") for k in REVIEW_FIELDS} for row in reader]
    annotate(rows)
    out.mkdir(parents=True, exist_ok=True)
    sample_names = [s.get("sample", "") for s in original.get("samples", [])]
    result = write_reports(out, rows, sample_names)
    provenance = dict(suite_version=__version__, generated_utc=datetime.now(timezone.utc).isoformat(),
        mode="review_only", source_summary=str(source), source_sha256=checksum(source),
        source_run_sha256=checksum(manifest_path) if manifest_path.is_file() else None,
        source_suite_version=original.get("suite_version"), source_parameters=original.get("parameters"),
        source_amr_panel=original.get("amr_panel"), hmm_searches_rerun=False,
        limitation="Reformats stored evidence; no new neighborhood, variant, HMM, or functional analysis.", **result)
    (out / "amr_review-run.json").write_text(json.dumps(provenance, indent=2) + "\n")
    print("AMRGenie review: {} ({} hit rows; {} groups; no HMM searches rerun)".format(out, result["hit_rows"], result["review_groups"]))
    return out


def main(argv=None):
    parser = argparse.ArgumentParser(prog="MagicLamp.py AMRGenie --report-only",
        description="Create ####-separated review reports from completed AMRGenie 4.2+ results, without rerunning searches.")
    parser.add_argument("--report-only", type=Path, required=True, help="Results directory or detailed summary.csv[.gz]")
    parser.add_argument("-out", type=Path, help="New/empty review directory; default RESULTS/amr_review")
    args = parser.parse_args(argv)
    try:
        regenerate(args.report_only, args.out)
    except (OSError, ValueError, csv.Error, EOFError) as exc:
        print("AMRGenie review: " + str(exc), file=sys.stderr)
        return 1
    return 0
