#!/usr/bin/env python3
"""Refresh AMRGenie's reviewed panel; stage and validate before replacing files."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
from datetime import datetime, timezone
import gzip
import hashlib
import io
import json
from pathlib import Path
import sys
import tarfile
import tempfile
from urllib.request import urlopen

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from latest.models import checksum, profile_header

NCBI = "https://ftp.ncbi.nlm.nih.gov/hmm/NCBIfam-AMRFinder/latest/"
FIELDS = ["model_id", "path", "accession", "name", "gene", "description", "category",
          "cutoff_policy", "sequence_cutoff", "domain_cutoff", "evalue", "sha256",
          "annotation_source", "properties"]


def download(url, cache, filename):
    path = cache / filename
    if not path.exists():
        with urlopen(url, timeout=120) as response:
            data = response.read()
        path.write_bytes(data)
    return path.read_bytes()


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--update", action="store_true", help="Accept changed upstream profiles after review")
    parser.add_argument("--cache", type=Path, help="Optional cache of upstream downloads; remove files to refresh")
    args = parser.parse_args(argv)
    config = json.loads((ROOT / "latest/manifests/AMRGenie_panel.json").read_text())
    manifest = ROOT / "latest/manifests/AMRGenie.tsv"
    with manifest.open() if manifest.exists() else io.StringIO("") as handle:
        existing = {r["model_id"]: r["sha256"] for r in csv.DictReader(handle, delimiter="\t")}
    with tempfile.TemporaryDirectory(prefix="amrgenie refresh ") as directory:
        stage = Path(directory)
        cache = args.cache or stage / "downloads"
        cache.mkdir(parents=True, exist_ok=True)
        metadata = list(csv.DictReader(io.StringIO(download(NCBI + "NCBIfam-AMRFinder.tsv", cache,
                                                       "ncbi.tsv").decode()), delimiter="\t"))
        ncbi = {r["#hmm_accession"]: r for r in metadata}
        archive = download(NCBI + "NCBIfam-AMRFinder.HMM.tar.gz", cache, "ncbi-hmm.tar.gz")
        # Read members without extracting paths supplied by an archive.
        profiles = {}
        with tarfile.open(fileobj=io.BytesIO(archive), mode="r:gz") as tar:
            for member in tar:
                if member.isfile() and member.name.endswith(".HMM"):
                    data = tar.extractfile(member).read()
                    acc = next(line.split()[1] for line in data.decode().splitlines() if line.startswith("ACC "))
                    profiles[acc] = data
        specs = config["models"]
        def fetch(spec):
            accession = spec["id"]
            if accession.startswith("NF"):
                if accession not in ncbi or accession not in profiles:
                    raise ValueError("Reviewed accession missing upstream: " + accession)
                return accession, profiles[accession], NCBI + "NCBIfam-AMRFinder.HMM.tar.gz"
            url = "https://www.ebi.ac.uk/interpro/api/entry/pfam/{}/?annotation=hmm".format(accession)
            data = download(url, cache, accession + ".hmm")
            return accession, gzip.decompress(data) if data.startswith(b"\x1f\x8b") else data, url
        with ThreadPoolExecutor(max_workers=6) as pool:
            fetched = list(pool.map(fetch, specs))
        targets = {t["target"]: t for t in config["targets"]}
        rows, sources = [], []
        for spec, (accession, data, url) in zip(specs, fetched):
            path = stage / (accession + ".hmm")
            path.write_bytes(data)
            header = profile_header(path)
            if header.get("ACC", "").split(".")[0] != accession.split(".")[0]:
                raise ValueError("Wrong accession returned for " + accession)
            if accession.startswith("NF") and header["ACC"] != accession:
                raise ValueError("Unreviewed NCBI model version for " + accession)
            policy = "tc" if accession.startswith("NF") else "ga"
            seq, dom = map(float, header[policy.upper()].rstrip(";").split())
            if policy == "tc" and [seq, dom] != [float(ncbi[accession]["TC1"]), float(ncbi[accession]["TC2"])]:
                raise ValueError("NCBI metadata/cutoff mismatch for " + accession)
            digest = checksum(path)
            if existing and not args.update and existing.get(accession) != digest:
                raise ValueError(accession + " changed upstream; review and rerun with --update")
            chosen = [targets[t] for t in spec["targets"]]
            classes = sorted({x for t in chosen for x in t["drug_classes"]})
            props = dict(spec, evidence_type=spec.get("evidence_type", "amr_family" if policy == "tc" else "broad_domain"),
                         drug_classes=classes,
                         antibiotics=sorted({x for t in chosen for x in t["antibiotics"]}),
                         mechanism=spec.get("mechanism") or "; ".join(sorted({t["mechanism"] for t in chosen})),
                         source_url=url, model_length=int(header["LENG"]),
                         source_db_version=ncbi[accession]["db_version"] if policy == "tc" else header["ACC"])
            if policy == "tc":
                props.update(ncbi_class=ncbi[accession]["class"], ncbi_subclass=ncbi[accession]["subclass"],
                             hierarchy_node=ncbi[accession]["hierarchy_node"])
            rows.append(dict(zip(FIELDS, [accession, path.name, header["ACC"], header["NAME"],
                ncbi[accession]["gene_symbol"] if policy == "tc" else header["NAME"],
                header.get("DESC", header["NAME"]),
                "context_regulators" if spec.get("context_gene") else "/".join(classes) if policy == "tc" else "context_domains",
                policy, seq, dom, "", digest,
                "NCBI AMRFinder regulatory context" if spec.get("context_gene") else
                "NCBI AMRFinder curated family" if policy == "tc" else "Pfam broad domain; not an AMR call",
                json.dumps(props, sort_keys=True)])))
            sources.append(dict(model=accession, accession=header["ACC"], sha256=digest, source_url=url))
        destination = ROOT / "hmms/amr"
        destination.mkdir(exist_ok=True)
        for row in rows:
            (destination / row["path"]).write_bytes((stage / row["path"]).read_bytes())
        with manifest.open("w", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=FIELDS, delimiter="\t", lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)
        provenance = dict(retrieved_utc=datetime.now(timezone.utc).isoformat(),
            ncbi_db_versions=sorted({r["db_version"] for r in metadata}),
            ncbi_archive_sha256=hashlib.sha256(archive).hexdigest(),
            ncbi_metadata_sha256=checksum(cache / "ncbi.tsv"), profiles=sources)
        (destination / "sources.json").write_text(json.dumps(provenance, indent=2) + "\n")
    print("Validated and saved {} AMRGenie profiles".format(len(rows)))


if __name__ == "__main__":
    main()
