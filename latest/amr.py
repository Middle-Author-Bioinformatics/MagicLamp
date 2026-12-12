"""AMR panel interpretation and reports, separate from generic HMM evidence."""
from collections import defaultdict
import json
from pathlib import Path
from . import amr_context, amr_review

AMR_FIELDS = ["drug_classes", "antibiotics", "mechanism", "evidence_type",
              "target_candidates", "specific_targets", "source_drug_class", "source_drug_subclass",
              "interpretation", "architecture_evidence"] + amr_context.FIELDS + amr_review.FIELDS


def panel():
    return json.loads((Path(__file__).parent / "manifests/AMRGenie_panel.json").read_text())


def resolve_parents(hits):
    """Suppress only explicitly reviewed parent models on the same protein.

    Sibling/competing families remain visible; raw domain alignments are retained.
    A larger bit score across unrelated profiles is not a specificity rule.
    """
    suppressed = set()
    for hit in hits:
        for parent in hit["model"].properties.get("parent_models", []):
            suppressed.add((hit["target"], parent))
    return [h for h in hits if (h["target"], h["model"].model_id) not in suppressed]


def annotate_rows(rows, models):
    by_model = {m.model_id: m for m in models}
    components = defaultdict(set)
    for row in rows:
        component = by_model[row["model"]].properties.get("component")
        if component:
            components[(row["sample"], row["protein_id"])].add(component)
    for row in rows:
        props = by_model[row["model"]].properties
        for key in ["drug_classes", "antibiotics"]:
            row[key] = ";".join(props[key])
        row.update(mechanism=props["mechanism"], evidence_type=props["evidence_type"],
                   target_candidates=";".join(props["targets"]),
                   specific_targets=";".join(props["specific_targets"]),
                   source_drug_class=props.get("ncbi_class", ""),
                   source_drug_subclass=props.get("ncbi_subclass", ""),
                   interpretation=props["note"], architecture_evidence="")
        if props["evidence_type"] == "broad_domain":
            row["interpretation"] = "Broad domain only; candidate genes are not identified. " + props["note"]
        elif props["evidence_type"] == "regulatory_context":
            row["interpretation"] = "Regulatory context only; not an independent AMR determinant. " + props["note"]
        else:
            row["interpretation"] = "Curated AMR family HMM evidence; no phenotype or exact allele call. " + props["note"]
        if props.get("component"):
            row["architecture_evidence"] = ("AAC_and_APH_on_same_protein" if
                components[(row["sample"], row["protein_id"])] == {"AAC", "APH"} else "single_component_only")
    amr_review.annotate(rows)


def write_reports(out, models, samples, rows, table):
    config = panel()
    all_specs = config["models"]
    by_model = {m.model_id: m for m in models}
    marker_rows, category_rows = [], []
    per_sample = defaultdict(list)
    for row in rows:
        per_sample[row["sample"]].append(row)
    classes = sorted({c for t in config["targets"] for c in t["drug_classes"]})
    for sample in samples:
        local = per_sample[sample["sample"]]
        for target in config["targets"]:
            gene = target["target"]
            panel_models = [s for s in all_specs if gene in s["targets"]]
            searched = [s for s in panel_models if s["id"] in by_model]
            specific = [s for s in searched if gene in s["specific_targets"]]
            hits = [r for r in local if gene in by_model[r["model"]].properties["targets"]]
            family = [r for r in hits if r["evidence_type"] == "amr_family"]
            exact = [r for r in family if gene in by_model[r["model"]].properties["specific_targets"]]
            broad = [r for r in hits if r["evidence_type"] == "broad_domain"]
            components = [r for r in family if by_model[r["model"]].properties.get("component")]
            if target["feature_type"] == "nucleotide":
                status = "not_assessed_nucleotide"
            elif not searched:
                status = "not_searched_category_filter"
            elif not sample["protein_count"]:
                status = "no_translated_proteins"
            elif exact:
                status = "family_detected"
            elif components:
                status = ("paired_components_detected" if any(r["architecture_evidence"] ==
                    "AAC_and_APH_on_same_protein" for r in components) else "partial_components_detected")
            elif family:
                status = "group_family_detected"
            elif broad:
                status = "broad_domain_only"
            elif specific:
                status = "no_family_hit"
            else:
                status = "not_resolved_by_panel"
            marker_rows.append(dict(sample=sample["sample"], target=gene,
                drug_classes=";".join(target["drug_classes"]), antibiotics=";".join(target["antibiotics"]),
                feature_type=target["feature_type"], mechanism=target["mechanism"], status=status,
                specific_family_proteins=len({r["protein_id"] for r in exact}),
                group_family_proteins=len({r["protein_id"] for r in family if r not in exact}),
                broad_domain_proteins=len({r["protein_id"] for r in broad}),
                regulatory_context_proteins=len({r["protein_id"] for r in hits if r["evidence_type"] == "regulatory_context"}),
                context_supported_proteins=len({r["protein_id"] for r in family if r.get("amr_evidence") in amr_context.SUPPORTED}),
                context_review_proteins=len({r["protein_id"] for r in family if r.get("amr_evidence") in
                                            {"component_requires_review", "system_component_requires_review"}}),
                paired_component_proteins=len({r["protein_id"] for r in components if
                                              r["architecture_evidence"] == "AAC_and_APH_on_same_protein"}),
                models=";".join(sorted({r["model"] for r in hits})),
                protein_ids=";".join(sorted({r["protein_id"] for r in family})),
                panel_model_count=len(panel_models), searched_model_count=len(searched),
                specific_model_count=len(specific), interpretation=target["interpretation"]))
        for drug_class in classes:
            hits = [r for r in local if drug_class in by_model[r["model"]].properties["drug_classes"]]
            family = [r for r in hits if r["evidence_type"] == "amr_family"]
            broad = [r for r in hits if r["evidence_type"] == "broad_domain"]
            category_rows.append(dict(sample=sample["sample"], drug_class=drug_class,
                antibiotics=";".join(sorted({d for t in config["targets"] if drug_class in t["drug_classes"]
                                               for d in t["antibiotics"]})),
                amr_family_proteins=len({r["protein_id"] for r in family}),
                broad_domain_proteins=len({r["protein_id"] for r in broad}),
                regulatory_context_proteins=len({r["protein_id"] for r in hits if r["evidence_type"] == "regulatory_context"}),
                context_supported_proteins=len({r["protein_id"] for r in family if r.get("amr_evidence") in amr_context.SUPPORTED}),
                prioritized_family_proteins=len({r["protein_id"] for r in family if r.get("amr_evidence") in amr_context.PRIORITIZED}),
                family_models=";".join(sorted({r["model"] for r in family})),
                family_names=";".join(sorted({r["gene"] for r in family})),
                search_status=sample["status"],
                searched_model_count=sum(drug_class in m.properties["drug_classes"] for m in models),
                interpretation="Raw distinct-protein counts. Broad domains do not identify resistance genes; no phenotype call."))
    table(out / "amr_marker_summary.csv", list(marker_rows[0]), marker_rows, ",")
    table(out / "amr_category_summary.csv", list(category_rows[0]), category_rows, ",")
    # A compact list of acquired-family evidence excludes broad context domains.
    from .engine import COMMON
    table(out / "amr_family_hits.csv", COMMON + AMR_FIELDS,
          [r for r in rows if r["evidence_type"] == "amr_family"], ",")
    amr_context.write_reports(out, rows, COMMON + AMR_FIELDS, table)
    amr_review.write_reports(out, rows, [s["sample"] for s in samples])
