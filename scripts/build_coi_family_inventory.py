#!/usr/bin/env python3
"""Build or verify versioned COI family coverage from an exact retained panel."""
from __future__ import annotations

import argparse
from collections import Counter
import csv
from dataclasses import dataclass
import gzip
import hashlib
import io
import json
from pathlib import Path
import re
import tempfile
import xml.etree.ElementTree as ET

from build_coi_reference_panel import ROOT, digest, read_fasta

DEFAULT_SOURCE = ROOT / "data/family_inventory/COI/sources/ncbi-2026-11-01"
SOURCE_TABLES = {
    "groups.csv": ("display_group", "root_taxids", "scope_status", "scope_note"),
    "constituent_orders.csv": ("display_group", "order", "order_taxid", "source_rank", "disposition", "reason"),
    "families.csv": ("display_group", "order", "order_taxid", "family", "family_taxid", "disposition", "reason"),
    "taxon_lineages.csv": ("taxid", "accepted_taxid", "display_group", "order", "order_taxid", "family",
                           "family_taxid", "resolution_status"),
}
PANEL_COLUMNS = ("marker_id", "target_group", "accession", "taxid", "taxonomy_status", "order", "family",
                 "taxonomy_source_sha256", "sequence_sha256", "header_sha256", "qc_status")
ASSIGNMENT_FIELDS = ("display_group", "accession", "taxid", "accepted_taxid", "identity_status",
                     "order", "order_taxid", "family", "family_taxid", "assignment_status", "resolution_status",
                     "assignment_basis", "source_taxonomy_status", "source_order", "source_family",
                     "source_order_taxid", "source_family_taxid", "source_taxonomy_sha256",
                     "source_labels_differ", "qc_status", "verified_marker", "sequence_sha256", "header_sha256")
COUNT_FIELDS = ("retained_records", "verified_records", "assigned_records", "assigned_verified_records",
                "unassigned_records", "unassigned_verified_records", "included_families", "represented_families",
                "sparse_families", "zero_verified_families", "excluded_families", "unresolved_scope_families")
COVERAGE_STATUSES = {
    "included": {"zero_verified", "sparse", "represented"},
    "excluded": {"excluded"},
    "unresolved_scope": {"unresolved_scope"},
}
SCHEMA = "1.0.0"


@dataclass
class Panel:
    path: Path
    manifest: dict
    run_sha256: str
    rows: dict


def sha256(path):
    with path.open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest() if hasattr(hashlib, "file_digest") else digest(handle.read())


def is_sha(value):
    return isinstance(value, str) and re.fullmatch(r"[0-9a-f]{64}", value) is not None


def is_taxid(value):
    return isinstance(value, str) and re.fullmatch(r"[1-9][0-9]*", value) is not None


def checked_artifact(directory, manifest, name):
    entry = manifest.get("artifacts", {}).get(name, {})
    path = directory / name
    if entry.get("path") != name or not is_sha(entry.get("sha256")) or not path.is_file() or sha256(path) != entry["sha256"]:
        raise ValueError(f"Artifact checksum or path failed: {path}")
    return path


def read_table(path, required):
    with path.open(encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle)
        fields = reader.fieldnames or []
        if len(fields) != len(set(fields)) or not set(required).issubset(fields):
            raise ValueError(f"Missing or repeated CSV columns: {path}")
        rows = list(reader)
    if any(None in row or None in row.values() for row in rows):
        raise ValueError(f"Malformed CSV row: {path}")
    return fields, rows


def index_unique(rows, keys, label):
    result = {}
    for row in rows:
        key = tuple(row[field] for field in keys)
        if not all(key) or key in result:
            raise ValueError(f"Incomplete or repeated {label} key: {key}")
        result[key] = row
    return result


def read_panel(directory, supported_groups):
    path = directory / "run_manifest.json"
    manifest = json.loads(path.read_text(encoding="utf-8"))
    groups = manifest.get("groups", ())
    if (manifest.get("marker_id") != "COI" or not manifest.get("release_id")
            or set(groups) != supported_groups or len(groups) != len(supported_groups)):
        raise ValueError("COI acquisition manifest has unexpected display groups")
    panel_table = checked_artifact(directory, manifest, "panel_manifest.csv")
    _, rows = read_table(panel_table, PANEL_COLUMNS)
    by_accession = {key[0]: row for key, row in index_unique(rows, ("accession",), "acquired accession").items()}
    if (set(row["target_group"] for row in rows) != supported_groups or any(row["marker_id"] != "COI" for row in rows)
            or len(rows) != manifest.get("retained_count")
            or sum(verified(row) for row in rows) != manifest.get("verified_marker_count")):
        raise ValueError("COI acquisition manifest totals disagree with panel membership or marker QC")
    sequences = read_fasta(checked_artifact(directory, manifest, "panel.fasta"))
    if sequences.keys() != by_accession.keys():
        raise ValueError("COI panel FASTA and manifest accession versions differ")
    for accession, (header, sequence) in sequences.items():
        row = by_accession[accession]
        if (not sequence or digest(header) != row["header_sha256"] or digest(sequence) != row["sequence_sha256"]):
            raise ValueError(f"COI accession sequence or header checksum failed: {accession}")
    return Panel(directory, manifest, sha256(path), by_accession)


def verified(row):
    # This is the acquisition marker-QC denominator, independent of primer sites.
    return row["qc_status"].startswith("verified")


def assert_retention(prior, current):
    if current.manifest.get("previous_run_manifest_sha256") != prior.run_sha256:
        raise ValueError("COI panel does not name the previous acquisition manifest")
    for accession, previous in prior.rows.items():
        latest = current.rows.get(accession)
        if latest is None or any(latest[key] != previous[key] for key in ("target_group", "sequence_sha256", "header_sha256")):
            raise ValueError(f"COI append-only retention failed: {accession}")


def read_source(directory, supported):
    path = directory / "source.json"
    metadata = json.loads(path.read_text(encoding="utf-8"))
    for field in ("source_id", "source_name", "source_version", "source_url", "retrieved_at_utc"):
        if not metadata.get(field):
            raise ValueError(f"Missing taxonomy source provenance: {field}")
    if not is_sha(metadata.get("source_sha256")):
        raise ValueError("Missing or malformed taxonomy archive SHA-256")
    tables = {name: read_table(checked_artifact(directory, metadata, name), fields)
              for name, fields in SOURCE_TABLES.items()}
    groups = index_unique(tables["groups.csv"][1], ("display_group",), "source display group")
    orders = index_unique(tables["constituent_orders.csv"][1], ("display_group", "order_taxid"), "source order")
    families = index_unique(tables["families.csv"][1], ("display_group", "family_taxid"), "source family")
    lineages = index_unique(tables["taxon_lineages.csv"][1], ("taxid",), "taxon lineage")
    if set(groups) != {(group,) for group in supported}:
        raise ValueError("Taxonomy scope differs from the supported COI display groups")
    if any(not all(groups[(group,)][field] for field in ("root_taxids", "scope_status", "scope_note"))
           for group in supported):
        raise ValueError("Each display group requires explicit taxonomy roots and scope boundaries")
    for (group, taxid), row in orders.items():
        if (group not in supported or not is_taxid(taxid) or not row["order"]
                or row["disposition"] not in {"included", "excluded"}
                or (row["disposition"] == "included" and row["source_rank"] != "order")
                or (row["disposition"] == "excluded" and not row["reason"])):
            raise ValueError(f"Invalid constituent order identity or disposition: {group}/{taxid}")
    for (group, taxid), row in families.items():
        order = orders.get((group, row["order_taxid"]))
        if (group not in supported or not is_taxid(taxid) or not row["family"]
                or row["disposition"] not in COVERAGE_STATUSES):
            raise ValueError(f"Invalid source family identity or disposition: {group}/{taxid}")
        if row["disposition"] == "included" and (
                not order or order["disposition"] != "included" or row["order"] != order["order"]):
            raise ValueError(f"Included family lacks a matching constituent order: {group}/{taxid}")
        if row["disposition"] != "included" and not row["reason"]:
            raise ValueError(f"Excluded or unresolved family needs a reason: {group}/{taxid}")
    if any(not is_taxid(taxid) for taxid, in lineages):
        raise ValueError("Taxonomy lookup contains an invalid source TaxId")
    return metadata, sha256(path), tables, orders, families, lineages


class ArchivedTaxonomy:
    """Recover identity for taxa added after the compact lookup was generated."""

    def __init__(self, directory):
        self.directory = directory
        self.archives = {}

    def lineage(self, row):
        expected = row["taxonomy_source_sha256"]
        taxid = row["taxid"]
        if not is_sha(expected) or not is_taxid(taxid):
            return None
        if expected not in self.archives:
            # The acquisition pipeline stores original responses by content SHA.
            path = self.directory / "raw" / "content" / f"{expected}.xml"
            if not path.is_file():
                self.archives[expected] = {}
            else:
                if sha256(path) != expected:
                    raise ValueError(f"COI archived taxonomy checksum failed: {expected}")
                taxa = ET.parse(path).getroot().findall("./Taxon")
                by_id = {taxon.findtext("TaxId", ""): taxon for taxon in taxa}
                if "" in by_id or len(taxa) != len(by_id):
                    raise ValueError(f"COI archived taxonomy contains absent or repeated TaxIds: {expected}")
                self.archives[expected] = by_id
        node = self.archives[expected].get(taxid)
        if node is None:
            return None
        ranks = {}
        for rank in ("order", "family"):
            matches = [n for n in [*node.findall("./LineageEx/Taxon"), node] if n.findtext("Rank") == rank]
            if len(matches) == 1:
                ranks[rank] = matches[0].findtext("ScientificName", "")
                ranks[f"{rank}_taxid"] = matches[0].findtext("TaxId", "")
        return ranks


def assignment(row, orders, families, lineages, archive):
    group = row["target_group"]
    taxid = row["taxid"]
    lookup = lineages.get((taxid,))
    metadata = {}
    status, basis = "taxid_not_in_snapshot", "dated_taxonomy_lookup"
    if lookup:
        metadata = lookup
        status = lookup["resolution_status"]
        if lookup["display_group"] and lookup["display_group"] != group:
            status = "display_group_conflict"
            metadata = {key: lookup[key] for key in ("accepted_taxid", "identity_status") if key in lookup}
    if not taxid:
        status = "missing_taxid"
    if status == "taxid_not_in_snapshot":
        audited = archive.lineage(row)
        if audited is not None:
            metadata = {**audited, "accepted_taxid": taxid, "identity_status": "archived_exact_taxid"}
            status = "archived_lineage"
            basis = "checksummed_ncbi_efetch"
    order = orders.get((group, metadata.get("order_taxid")))
    if order and order["disposition"] != "included":
        status = "order_excluded"
    family = families.get((group, metadata.get("family_taxid")))
    if status in {"resolved", "merged", "archived_lineage"}:
        if family is None:
            status = "family_outside_inventory" if metadata.get("family_taxid") else "unresolved_family"
        elif family["disposition"] != "included":
            status = f"family_{family['disposition']}"
        elif not order or family["order_taxid"] != order["order_taxid"]:
            status = "order_identity_conflict" if metadata.get("order_taxid") else "unresolved_order"
    assigned = status in {"resolved", "merged", "archived_lineage"}
    canonical_order = order["order"] if order else metadata.get("order", "")
    canonical_family = family["family"] if family else metadata.get("family", "")
    return dict(display_group=group, accession=row["accession"], taxid=taxid,
                accepted_taxid=metadata.get("accepted_taxid", ""), identity_status=metadata.get("identity_status", ""),
                order=canonical_order, order_taxid=metadata.get("order_taxid", ""),
                family=canonical_family, family_taxid=metadata.get("family_taxid", ""),
                assignment_status="assigned" if assigned else "unassigned", resolution_status=status,
                assignment_basis=basis, source_taxonomy_status=row["taxonomy_status"],
                source_order=row["order"], source_family=row["family"],
                source_order_taxid=row.get("order_taxid", ""), source_family_taxid=row.get("family_taxid", ""),
                source_taxonomy_sha256=row["taxonomy_source_sha256"],
                source_labels_differ=int(bool((row["order"] and canonical_order and row["order"] != canonical_order)
                                              or (row["family"] and canonical_family and row["family"] != canonical_family)
                                              or (row.get("order_taxid") and order and row["order_taxid"] != order["order_taxid"])
                                              or (row.get("family_taxid") and family and row["family_taxid"] != family["family_taxid"]))),
                qc_status=row["qc_status"], verified_marker=int(verified(row)),
                sequence_sha256=row["sequence_sha256"], header_sha256=row["header_sha256"])


def coverage_bytes(directory, panel, sparse_below):
    supported = set(panel.manifest["groups"])
    source, source_sha, tables, orders, families, lineages = read_source(directory, supported)
    archive = ArchivedTaxonomy(panel.path)
    assignments = [assignment(row, orders, families, lineages, archive) for _, row in sorted(panel.rows.items())]
    group_stats = {group: Counter() for group in supported}
    order_stats = {key: Counter() for key, row in orders.items() if row["disposition"] == "included"}
    family_stats = {key: Counter() for key in families}
    for row in assignments:
        group = row["display_group"]
        has_family = row["assignment_status"] == "assigned"
        verified_marker = row["verified_marker"]
        order_counts = order_stats.get((group, row["order_taxid"]))
        for stats in [group_stats[group]] + ([order_counts] if order_counts is not None else []):
            stats["retained_records"] += 1
            stats["verified_records"] += verified_marker
            prefix = "assigned" if has_family else "unassigned"
            stats[f"{prefix}_records"] += 1
            stats[f"{prefix}_verified_records"] += verified_marker
        if has_family:
            stats = family_stats[(group, row["family_taxid"])]
            stats["retained_records"] += 1
            stats["verified_records"] += verified_marker

    family_rows = []
    for key, row in sorted(families.items()):
        group, _ = key
        disposition = row["disposition"]
        counts = family_stats[key]
        status = disposition
        if disposition == "included":
            n = counts["verified_records"]
            status = "zero_verified" if not n else "sparse" if n < sparse_below else "represented"
        stats = [group_stats[group]]
        order_counts = order_stats.get((group, row["order_taxid"]))
        if order_counts is not None:
            stats.append(order_counts)
        for counter in stats:
            counter[f"{status}_families"] += 1
            counter["included_families"] += disposition == "included"
        # Blank denominators for exclusions and unknown scope avoid implying absence.
        family_rows.append({**row, "coverage_status": status,
                            **{field: counts[field] if disposition == "included" else ""
                               for field in ("retained_records", "verified_records")}})

    group_rows = []
    for row in sorted(tables["groups.csv"][1], key=lambda item: item["display_group"]):
        group = row["display_group"]
        stats = group_stats[group]
        known_orders = [counts for (name, _), counts in order_stats.items() if name == group]
        group_rows.append({**row, **{field: stats[field] for field in COUNT_FIELDS},
                           "unresolved_order_records": stats["retained_records"] - sum(o["retained_records"] for o in known_orders),
                           "unresolved_order_verified_records": stats["verified_records"] - sum(o["verified_records"] for o in known_orders)})
    order_rows = [{**row, **{field: order_stats[key][field] if key in order_stats else ""
                            for field in COUNT_FIELDS}}
                  for key, row in sorted(orders.items())]
    datasets = {
        "groups.csv": ((*tables["groups.csv"][0], *COUNT_FIELDS, "unresolved_order_records",
                        "unresolved_order_verified_records"), group_rows),
        "constituent_orders.csv": ((*tables["constituent_orders.csv"][0], *COUNT_FIELDS), order_rows),
        "families.csv": ((*tables["families.csv"][0], "coverage_status", "retained_records", "verified_records"), family_rows),
        "assignments.csv": (ASSIGNMENT_FIELDS, assignments),
    }
    artifacts = {}
    for name, (fields, rows) in datasets.items():
        buffer = io.StringIO(newline="")
        writer = csv.DictWriter(buffer, fieldnames=fields, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
        artifacts[name] = buffer.getvalue().encode("utf-8")

    fingerprint = digest(f"{SCHEMA}:{source_sha}:{panel.run_sha256}:{sparse_below}:"
                         + ":".join(digest(content) for content in artifacts.values()))
    manifest = dict(schema_version=SCHEMA, marker_id="COI", inventory_id=f"coi-family-v1-{fingerprint[:16]}",
                    source_id=source["source_id"], source_manifest_sha256=source_sha,
                    panel_release_id=panel.manifest["release_id"], panel_run_manifest_sha256=panel.run_sha256,
                    sparse_below=sparse_below, supported_display_groups=len(supported),
                    retained_count=len(assignments), verified_marker_count=sum(row["verified_marker"] for row in assignments),
                    assignment_resolution_counts=dict(sorted(Counter(row["resolution_status"] for row in assignments).items())),
                    artifacts={name: dict(path=name, sha256=digest(content)) for name, content in artifacts.items()})
    artifacts["manifest.json"] = (json.dumps(manifest, indent=2, ensure_ascii=False) + "\n").encode("utf-8")
    return manifest, artifacts


def run(action, source_dir, panel_dir, output_dir, groups_file, sparse_below, previous_panel_dir=None):
    if sparse_below < 2:
        raise ValueError("Sparse threshold must be at least two verified records")
    _, group_rows = read_table(groups_file, ("order",))
    supported = {row["order"] for row in group_rows if row["order"] != "Bivalvia"}
    if not supported or "" in supported or len(supported) != sum(row["order"] != "Bivalvia" for row in group_rows):
        raise ValueError("COI display group catalog contains missing or repeated groups")
    panel = read_panel(panel_dir, supported)
    if previous_panel_dir is not None:
        assert_retention(read_panel(previous_panel_dir, supported), panel)
    manifest, artifacts = coverage_bytes(source_dir, panel, sparse_below)
    if action == "verify" or output_dir.exists():
        if not output_dir.is_dir():
            raise ValueError(f"COI family inventory is missing: {output_dir}")
        for name, content in artifacts.items():
            path = output_dir / name
            if name == "assignments.csv" and not path.is_file() and path.with_suffix(".csv.gz").is_file():
                observed = gzip.decompress(path.with_suffix(".csv.gz").read_bytes())
            else:
                observed = path.read_bytes() if path.is_file() else None
            if observed != content:
                raise ValueError(f"COI family inventory differs from source and cohort: {path}")
    else:
        output_dir.parent.mkdir(parents=True, exist_ok=True)
        with tempfile.TemporaryDirectory(dir=output_dir.parent, prefix=".family-coverage-") as temp_dir:
            staged = Path(temp_dir) / "inventory"
            staged.mkdir()
            for name, content in artifacts.items():
                (staged / name).write_bytes(content)
            staged.rename(output_dir)
    return manifest


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=("build", "verify"))
    parser.add_argument("--source-dir", type=Path, default=DEFAULT_SOURCE)
    parser.add_argument("--panel-dir", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--groups-file", type=Path, default=ROOT / "data/orders_22.csv")
    parser.add_argument("--sparse-below", type=int, default=3)
    parser.add_argument("--previous-panel-dir", type=Path)
    args = parser.parse_args()
    try:
        manifest = run(**vars(args))
    except (EOFError, OSError, ValueError, ET.ParseError) as error:
        parser.exit(1, f"COI family inventory: {error}\n")
    print(f"{manifest['inventory_id']}: {manifest['retained_count']} retained, "
          f"{manifest['verified_marker_count']} verified across {manifest['supported_display_groups']} display groups")


if __name__ == "__main__":
    main()
