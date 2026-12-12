"""Conservative AMR mechanism evidence; proximity alone never identifies an ARG."""
from bisect import bisect_left, bisect_right
from collections import defaultdict
from itertools import combinations, product
import json
from pathlib import Path

FIELDS = ["amr_evidence", "context_requirement", "context_rule", "context_genes",
          "context_proteins", "missing_context_genes", "context_regulators",
          "neighbor_intervening_cds", "neighbor_bp_gaps",
          "neighborhood_span_bp", "neighborhood_orf_span", "false_positive_risk",
          "contig_boundary", "contig_length", "contig_circular", "domain_architecture_status"]
PRIORITIZED = {"amr_family_candidate", "context_supported_candidate", "fusion_architecture_supported"}
SUPPORTED = {"context_supported_candidate", "fusion_architecture_supported"}


def rules():
    return json.loads((Path(__file__).parent / "manifests/AMRGenie_context.json").read_text())


def positioned(protein):
    return bool(protein.contig) and all(isinstance(x, int) for x in
                                      [protein.start, protein.end, protein.order])


def near(a, b, gap, span):
    return (positioned(a) and positioned(b) and a.contig == b.contig and
            max(0, abs(a.order - b.order) - 1) <= gap and
            max(a.end, b.end) - min(a.start, b.start) + 1 <= span)


def identity(model):
    props = model.properties
    if props.get("context_gene"):
        return props["context_gene"]
    if props.get("component"):
        return props["component"]
    targets = props.get("specific_targets", [])
    return targets[0] if len(targets) == 1 else ""


def assess(hits, domains, proteins, enabled, gap=10, max_span=20000, searched_models=None):
    """Annotate one sample using direct bounded comparisons, never cluster transitivity."""
    config = rules()["rules"]
    native = {t["target"] for t in json.loads((Path(__file__).parent /
              "manifests/AMRGenie_panel.json").read_text())["targets"] if t["feature_type"] == "mutation"}
    labels, by_contig = defaultdict(set), defaultdict(dict)
    for hit in hits:
        if hit["model"].properties["evidence_type"] != "broad_domain":
            gene = identity(hit["model"])
            if gene:
                labels[hit["target"]].add(gene)
            protein = proteins[hit["target"]]
            if positioned(protein):
                by_contig[protein.contig][hit["target"]] = protein.order
    index = {}
    for contig, members in by_contig.items():
        keys = sorted(members, key=lambda k: (members[k], k))
        index[contig] = (keys, [members[k] for k in keys])
    component_domains = defaultdict(lambda: defaultdict(list))
    for domain in domains:
        component = domain["model"].properties.get("component")
        if component:
            component_domains[domain["target"]][component].append(domain)
    searched = {identity(m) for m in searched_models or []}

    for hit in hits:
        props = hit["model"].properties
        key, gene = hit["target"], identity(hit["model"])
        protein = proteins[key]
        coords = enabled and positioned(protein)
        neighbors = [key]
        if coords and protein.contig in index:
            keys, orders = index[protein.contig]
            lo = bisect_left(orders, protein.order - gap - 1)
            hi = bisect_right(orders, protein.order + gap + 1)
            neighbors = [k for k in keys[lo:hi] if k == key or near(protein, proteins[k], gap, max_span)]
        observed = set().union(*(labels[k] for k in neighbors))
        boundary = "not_assessed"
        if coords:
            boundary = "unknown_contig_length"
            if protein.contig_length:
                boundary = "interior"
                if min(protein.start - 1, protein.contig_length - protein.end) < max_span:
                    boundary = "near_circular_origin" if protein.contig_circular else "near_linear_contig_end"
        hit.update({f: "" for f in FIELDS})
        hit.update(contig_boundary=boundary, contig_length=protein.contig_length,
                   contig_circular=protein.contig_circular,
                   context_genes=";".join(sorted(observed)),
                   context_proteins=";".join(proteins[k].identifier for k in neighbors if k != key),
                   neighbor_intervening_cds=";".join("{}={}".format(proteins[k].identifier,
                       max(0, abs(proteins[k].order - protein.order) - 1)) for k in neighbors if k != key),
                   neighbor_bp_gaps=";".join("{}={}".format(proteins[k].identifier,
                       max(0, max(proteins[k].start, protein.start) - min(proteins[k].end, protein.end) - 1))
                       for k in neighbors if k != key),
                   amr_evidence="amr_family_candidate", context_requirement="not_required",
                   false_positive_risk="not_determined",
                   context_status="family_evidence_only" if coords else "not_assessed")
        if props["evidence_type"] == "broad_domain":
            mutation_only = bool(props["targets"]) and set(props["targets"]) <= native
            hit.update(amr_evidence="variant_analysis_required" if mutation_only else "broad_family_only",
                       false_positive_risk="nonspecific_for_AMR", context_requirement="gene_specificity_required",
                       context_status="nonspecific_domain", context_rule="broad_domain")
            hit["context_annotation"] = ("Broad domain does not identify the candidate gene or establish AMR; "
                                         "nearby genes do not change this. " +
                                         ("Gene-specific variant analysis is required." if mutation_only else ""))
            continue
        if props["evidence_type"] == "regulatory_context":
            hit.update(amr_evidence="regulatory_context_only", context_requirement="determinant_required",
                       context_status="regulator_only", false_positive_risk="regulator_is_not_a_determinant")
            hit["context_annotation"] = "Supporting regulatory-family evidence; not independently counted as an AMR determinant."
            continue
        hit["context_annotation"] = "Curated AMR-family candidate retained without a mandatory neighbor; group models remain group-level, with no allele or phenotype call."
        if props.get("component"):
            hit.update(context_rule="AAC_APH", context_requirement="same_protein_architecture",
                       amr_evidence="component_requires_review", false_positive_risk="fusion_not_established")
            components = component_domains[key]
            paired = bool(components["AAC"] and components["APH"])
            ordered = paired and any(a["ali_from"] < b["ali_from"] and a["ali_to"] < b["ali_to"] and
                                     max(0, min(a["ali_to"], b["ali_to"]) - max(a["ali_from"], b["ali_from"]) + 1)
                                     <= config["AAC_APH"]["max_alignment_overlap_aa"]
                                     for a in components["AAC"] for b in components["APH"])
            hit["domain_architecture_status"] = ("AAC_before_APH_same_protein" if ordered else
                "same_protein_arrangement_conflict" if paired else "single_component")
            if ordered:
                hit.update(amr_evidence="fusion_architecture_supported", false_positive_risk="not_determined",
                           context_status="sequence_supported_fusion_architecture", complex_completeness="2/2 ordered domains")
                hit["context_annotation"] = "AAC alignment precedes APH on the same protein; architecture evidence, not intact function."
            else:
                hit["context_status"] = "fusion_architecture_conflict" if paired else "incomplete_fusion_architecture"
                hit["context_annotation"] = "The requested bifunctional fusion is unresolved; nearby separate proteins cannot establish it."
            continue
        if gene in config["vanHAX"]["core_genes"]:
            required = config["vanHAX"]["core_genes"]
            hit.update(context_rule="vanHAX", context_requirement="multigene_system",
                       amr_evidence="system_component_requires_review", false_positive_risk="system_not_established")
            if not coords:
                hit["context_annotation"] = "VanHAX genomic context not assessed; protein FASTA/disabled clustering cannot establish a local system."
                continue
            choices = [[key] if g == gene else [k for k in neighbors if g in labels[k]] for g in required]
            missing = [g for g, choices_for_gene in zip(required, choices) if not choices_for_gene]
            hit["missing_context_genes"] = ";".join(missing)
            # Insist on three distinct proteins and pairwise bounded proximity.
            sets = [ks for ks in product(*choices) if len(set(ks)) == len(required) and
                    all(near(proteins[a], proteins[b], gap, max_span) for a, b in combinations(ks, 2))]
            def span(ks):
                return max(proteins[k].end for k in ks) - min(proteins[k].start for k in ks) + 1
            sets.sort(key=lambda ks: (span(ks), ks))
            def ordered_core(ks):
                ps = [proteins[k] for k in ks]
                strand = ps[0].strand
                return strand in {-1, 1} and all(p.strand == strand for p in ps) and all(
                    a.order * strand < b.order * strand for a, b in zip(ps, ps[1:]))
            coherent = next((ks for ks in sets if ordered_core(ks)), None)
            if coherent:
                ps = [proteins[k] for k in coherent]
                hit.update(amr_evidence="context_supported_candidate", context_status="supported_vanHAX_core",
                           complex_completeness="3/3 core", false_positive_risk="not_determined",
                           neighborhood_span_bp=span(coherent),
                           neighborhood_orf_span=max(p.order for p in ps) - min(p.order for p in ps) + 1)
                regulators = config["vanHAX"]["regulatory_support"]
                local = {g for k in neighbors if all(near(proteins[k], p, gap, max_span) for p in ps)
                         for g in labels[k] if g in regulators}
                hit["context_regulators"] = ";".join(sorted(local))
                hit["context_annotation"] = ("Distinct, pairwise-local VanH-A-X genes in transcription order on one strand. "
                    "Regulatory-family context: {}. Not a complete functional operon or phenotype call.".format(
                        ";".join(sorted(local)) or "not detected"))
            else:
                status = "vanHAX_arrangement_conflict" if sets else "incomplete_vanHAX_neighborhood"
                hit.update(context_status=status, complex_completeness="{}/3 local core candidates".format(3 - len(missing)))
                unsearched = [g for g in required if searched_models is not None and g not in searched]
                hit["context_annotation"] = ("No supported local VanHAX core. Missing local genes: {}. "
                    "Unsearched component families: {}. Arrangement/assembly limits can explain missing support; "
                    "this is not a proven false-positive gene.".format(";".join(missing) or "none; inspect spacing/order/strand",
                                                                     ";".join(unsearched) or "none"))
            continue
        if gene in {"blaZ", "mecA", "mecC"}:
            options = [config["blaZ"]["optional_regulators"]] if gene == "blaZ" else config["mec"]["optional_regulator_sets"]
            hit.update(context_rule="blaZ" if gene == "blaZ" else "mec", context_requirement="optional_regulatory_support")
            if coords:
                partner_genes = observed & set().union(*(set(o) for o in options))
                hit["context_regulators"] = ";".join(sorted(partner_genes))
                # A regulator must be on another protein, not an overlapping HMM on the determinant.
                pairs = [ks for option in options for ks in product(*[
                    [k for k in neighbors if k != key and g in labels[k]] for g in option])
                    if len(set(ks)) == 2 and near(proteins[ks[0]], proteins[ks[1]], gap, max_span)]
                pair = pairs[0] if pairs else None
                if pair:
                    ps = [protein] + [proteins[k] for k in pair]
                    hit.update(amr_evidence="context_supported_candidate", context_status="regulatory_neighborhood_supported",
                               neighborhood_span_bp=max(p.end for p in ps) - min(p.start for p in ps) + 1,
                               neighborhood_orf_span=max(p.order for p in ps) - min(p.order for p in ps) + 1)
                    hit["context_annotation"] = "Specific nearby regulatory families support this determinant; orientation may be divergent. No SCCmec typing or phenotype call."
                else:
                    hit["context_annotation"] = "No complete optional local regulator pair; determinant retained because regulator loss/disruption does not invalidate it."


def write_reports(out, rows, fields, table):
    table(out / "amr_context_supported.csv", fields,
          [r for r in rows if r.get("amr_evidence") in SUPPORTED], ",")
    table(out / "amr_prioritized_hits.csv", fields,
          [r for r in rows if r.get("amr_evidence") in PRIORITIZED], ",")
    grouped = defaultdict(list)
    for row in rows:
        if row.get("cluster_id") and row["evidence_type"] != "broad_domain":
            grouped[(row["sample"], row["protein_id"])].append(row)
    neighborhoods = []
    for (sample, protein), members in sorted(grouped.items()):
        first = members[0]
        row = {k: first.get(k, "") for k in ["sample", "protein_id", "cluster_id", "contig", "start", "end",
               "strand", "gene_order", "context_genes", "context_proteins", "neighbor_intervening_cds", "neighbor_bp_gaps",
               "context_regulators", "missing_context_genes", "contig_boundary"]}
        row.update(families=";".join(sorted({r["gene"] for r in members})),
                   evidence=";".join(sorted({r["amr_evidence"] for r in members})),
                   context_rules=";".join(sorted({r["context_rule"] for r in members if r["context_rule"]})),
                   interpretation="Focal protein and directly bounded partners. Windows may overlap; not an inferred operon.")
        neighborhoods.append(row)
    table(out / "amr_neighborhoods.csv", ["sample", "protein_id", "cluster_id", "contig", "start", "end", "strand",
          "gene_order", "context_genes", "context_proteins", "neighbor_intervening_cds", "neighbor_bp_gaps",
          "context_regulators", "missing_context_genes", "contig_boundary", "families", "evidence", "context_rules",
          "interpretation"], neighborhoods, ",")
