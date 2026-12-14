#!/usr/bin/env python3
"""Normalize the arthropod family scope of an archived NCBI taxonomy dump."""

from __future__ import annotations

import argparse
from array import array
import csv
from datetime import date, datetime, timezone
import hashlib
import json
from pathlib import Path
import tempfile
from zipfile import ZipFile


ARCHIVE_ROOT = "https://ftp.ncbi.nlm.nih.gov/pub/taxonomy/taxdump_archive/"
NCBI_TAXONOMY_DOC = "https://www.ncbi.nlm.nih.gov/datasets/docs/v2/data-processing/taxonomy-processing/taxonomy/"
ARTHROPODA = 6656
GROUP_ROOTS = {
    "Acari": 6933, "Amphipoda": 6821, "Araneae": 6893, "Blattodea": 85823,
    "Coleoptera": 7041, "Collembola": 30001, "Decapoda": 6683, "Diptera": 7147,
    "Ephemeroptera": 30073, "Hemiptera": 7524, "Hymenoptera": 7399, "Isopoda": 29979,
    "Lepidoptera": 7088, "Megaloptera": 50553, "Neuroptera": 7516, "Odonata": 6961,
    "Orthoptera": 6993, "Plecoptera": 50622, "Psocodea": 1930602, "Siphonaptera": 7509,
    "Thysanoptera": 30262, "Trichoptera": 30263,
}
COMPOSITE_RANKS = {"Acari": "subclass", "Collembola": "class"}
MEMBERS = ("nodes.dmp", "names.dmp", "merged.dmp", "delnodes.dmp")
SEPARATOR = b"\t|\t"
SCOPE_NOTE = (
    "Family-rank descendants of this root in the dated NCBI Taxonomy snapshot. "
    "Completeness against specialist checklists and non-INSDC taxonomy has not been verified."
)


def sha256(handle):
    digest = hashlib.sha256()
    for block in iter(lambda: handle.read(1024 * 1024), b""):
        digest.update(block)
    return digest.hexdigest()


def file_sha256(path):
    with path.open("rb") as handle:
        return sha256(handle)


def rows(archive, member):
    with archive.open(member) as handle:
        for line in handle:
            yield line.removesuffix(b"\n").removesuffix(b"\r").removesuffix(b"\t|").split(SEPARATOR)


class Taxonomy:
    def __init__(self, archive, panel_taxids, roots):
        # The dump contains millions of nodes. Dense integer arrays keep all
        # parent links and rank indexes without storing millions of dictionaries.
        self.parents = array("I", [0])
        self.rank_indexes = bytearray(1)
        self.rank_labels = [""]
        rank_indexes = {}
        self.families = []
        self.orders = []
        with archive.open("nodes.dmp") as handle:
            for line in handle:
                taxid_raw, parent_raw, rank_raw, _ = line.split(SEPARATOR, 3)
                taxid, parent = int(taxid_raw), int(parent_raw)
                if taxid >= len(self.parents):
                    extra = taxid + 16384 - len(self.parents)
                    self.parents.extend(array("I", [0]) * extra)
                    self.rank_indexes.extend(bytes(extra))
                if rank_raw not in rank_indexes:
                    rank_indexes[rank_raw] = len(self.rank_labels)
                    self.rank_labels.append(rank_raw.decode("ascii"))
                self.parents[taxid] = parent
                self.rank_indexes[taxid] = rank_indexes[rank_raw]
                if rank_raw == b"family":
                    self.families.append(taxid)
                if rank_raw == b"order":
                    self.orders.append(taxid)

        self.merged = {int(old): int(current) for old, current in rows(archive, "merged.dmp")}
        self.deleted = {int(taxid) for (taxid,) in rows(archive, "delnodes.dmp")} & panel_taxids
        self.groups_by_root = {value: name for name, value in roots.items()}
        self.family_scopes = {}
        self.order_scopes = {}
        for taxid in self.families:
            group, order_ids, _ = self.ranked_scope(taxid)
            if group:
                self.family_scopes[taxid] = (group, order_ids)
        for taxid in self.orders:
            group, _, _ = self.ranked_scope(taxid)
            if group:
                self.order_scopes[taxid] = group

        names_needed = set(roots.values()) | set(self.family_scopes) | set(self.order_scopes)
        names_needed.update(self.accepted_taxid(taxid)[0] for taxid in panel_taxids)
        self.names, self.homonyms = {}, []
        name_to_group = {name.encode(): name for name in roots}
        for taxid_raw, name, _, name_class in rows(archive, "names.dmp"):
            if name_class != b"scientific name":
                continue
            taxid = int(taxid_raw)
            if taxid in names_needed:
                self.names[taxid] = name.decode("utf-8")
            if name in name_to_group and taxid not in self.groups_by_root:
                self.homonyms.append((taxid, name_to_group[name]))

    def rank(self, taxid):
        return self.rank_labels[self.rank_indexes[taxid]]

    def ranked_scope(self, taxid):
        orders, families = [], []
        for node in self.ancestors(taxid):
            rank = self.rank(node)
            if rank == "order":
                orders.append(node)
            if rank == "family":
                families.append(node)
            if node in self.groups_by_root:
                return self.groups_by_root[node], orders, families
        return "", [], []

    def ancestors(self, taxid):
        visited = set()
        while taxid:
            if taxid in visited or taxid >= len(self.parents) or not self.parents[taxid]:
                raise ValueError(f"Invalid parent lineage at NCBI taxid {taxid}")
            visited.add(taxid)
            yield taxid
            parent = self.parents[taxid]
            if parent == taxid:
                if taxid != 1:
                    raise ValueError(f"Unexpected self-parent at NCBI taxid {taxid}")
                return
            taxid = parent

    def accepted_taxid(self, taxid):
        if not taxid:
            return 0, "missing_taxid"
        if taxid < len(self.parents) and self.parents[taxid]:
            return taxid, "current"
        current = taxid
        visited = set()
        while current in self.merged:
            if current in visited:
                raise ValueError(f"Cycle in merged NCBI taxids from {taxid}")
            visited.add(current)
            current = self.merged[current]
        if current != taxid:
            if current >= len(self.parents) or not self.parents[current]:
                return 0, "merged_target_not_in_snapshot"
            return current, "merged"
        return 0, "deleted_taxid" if taxid in self.deleted else "taxid_not_in_snapshot"

    def name(self, taxid):
        if not taxid:
            return ""
        if taxid not in self.names:
            raise ValueError(f"NCBI taxid {taxid} lacks a scientific name in the archive")
        return self.names[taxid]


def project_taxonomy(archive, panel_taxids, roots=GROUP_ROOTS):
    # Blank source taxids have no identity to key here; cohort reconciliation
    # reports missing_taxid on the individual accession.
    panel_taxids = panel_taxids - {0}
    taxonomy = Taxonomy(archive, panel_taxids, roots)
    groups, orders, families, lineages = [], [], [], []
    for group, root in sorted(roots.items()):
        expected_rank = COMPOSITE_RANKS.get(group, "order")
        lineage = list(taxonomy.ancestors(root))
        if (taxonomy.name(root) != group or taxonomy.rank(root) != expected_rank or
                ARTHROPODA not in lineage):
            raise ValueError(f"Unexpected NCBI scope root for {group}: {root}")
        groups.append(dict(display_group=group, root_taxids=root, root_rank=expected_rank,
                           scope_status="snapshot_bounded", scope_note=SCOPE_NOTE))

    for taxid, group in sorted(taxonomy.order_scopes.items(), key=lambda item: (item[1], item[0])):
        orders.append(dict(display_group=group, order=taxonomy.name(taxid), order_taxid=taxid,
                           source_rank="order", disposition="included", reason=""))

    for taxid, group in sorted(taxonomy.homonyms, key=lambda item: (item[1], item[0])):
        orders.append(dict(display_group=group, order=group, order_taxid=taxid,
                           source_rank=taxonomy.rank(taxid), disposition="excluded",
                           reason="same scientific name as display group, outside its NCBI scope root"))

    for taxid, (group, order_ids) in sorted(taxonomy.family_scopes.items(),
                                            key=lambda item: (item[1][0], item[0])):
        order_id = order_ids[0] if len(order_ids) == 1 else 0
        families.append(dict(display_group=group, order=taxonomy.name(order_id),
                             order_taxid=order_id or "", family=taxonomy.name(taxid), family_taxid=taxid,
                             parent_taxid=taxonomy.parents[taxid],
                             disposition="included" if order_id else "unresolved_scope",
                             reason="" if order_id else "no unique order-rank node within scope root"))

    for taxid in sorted(panel_taxids):
        accepted, identity_status = taxonomy.accepted_taxid(taxid)
        group, order_ids, family_ids = taxonomy.ranked_scope(accepted) if accepted else ("", [], [])
        order_id = order_ids[0] if len(order_ids) == 1 else 0
        family_id = family_ids[0] if len(family_ids) == 1 else 0
        if not accepted:
            status = identity_status
        elif not group:
            status = "outside_inventory_scope"
        elif not order_id:
            status = "unresolved_order"
        elif not family_id:
            status = "unresolved_family"
        else:
            status = "merged" if identity_status == "merged" else "resolved"
        lineages.append(dict(taxid=taxid or "", accepted_taxid=accepted or "", display_group=group,
                             order=taxonomy.name(order_id), order_taxid=order_id or "",
                             family=taxonomy.name(family_id), family_taxid=family_id or "",
                             resolution_status=status, identity_status=identity_status,
                             accepted_name=taxonomy.name(accepted),
                             accepted_rank=taxonomy.rank(accepted) if accepted else ""))
    return {
        "groups.csv": groups,
        "constituent_orders.csv": orders,
        "families.csv": families,
        "taxon_lineages.csv": lineages,
    }


CSV_FIELDS = {
    "groups.csv": ("display_group", "root_taxids", "scope_status", "scope_note", "root_rank"),
    "constituent_orders.csv": ("display_group", "order", "order_taxid", "source_rank", "disposition", "reason"),
    "families.csv": ("display_group", "order", "order_taxid", "family", "family_taxid",
                     "disposition", "reason", "parent_taxid"),
    "taxon_lineages.csv": ("taxid", "accepted_taxid", "display_group", "order", "order_taxid",
                           "family", "family_taxid", "resolution_status", "identity_status",
                           "accepted_name", "accepted_rank"),
}


def panel_taxids(path):
    with path.open(encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle)
        if not reader.fieldnames or "taxid" not in reader.fieldnames:
            raise ValueError(f"Panel taxonomy has no taxid column: {path}")
        for row in reader:
            value = (row["taxid"] or "").strip()
            if value and (not value.isascii() or not value.isdecimal() or int(value) <= 0):
                raise ValueError(f"Invalid NCBI taxid in {path}: {value}")
            yield int(value) if value else 0


def build_source(archive_path, snapshot_date, retrieved_at, out_dir, panels, expected_sha256):
    archive_hash = file_sha256(archive_path)
    if archive_hash != expected_sha256:
        raise ValueError(f"NCBI archive SHA-256 mismatch: {archive_hash}")
    panel_inputs = sorted(({"name": path.name, "sha256": file_sha256(path)} for path in panels),
                          key=lambda item: (item["name"], item["sha256"]))
    taxids = {taxid for path in panels for taxid in panel_taxids(path)}
    with ZipFile(archive_path) as archive:
        tables = project_taxonomy(archive, taxids)
        member_hashes = {}
        for name in MEMBERS:
            with archive.open(name) as handle:
                member_hashes[name] = sha256(handle)

    out_dir.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=out_dir.parent) as temporary:
        stage = Path(temporary) / out_dir.name
        stage.mkdir()
        artifacts = {}
        for name, records in tables.items():
            target = stage / name
            with target.open("w", encoding="utf-8", newline="") as handle:
                writer = csv.DictWriter(handle, CSV_FIELDS[name], lineterminator="\n")
                writer.writeheader()
                writer.writerows(records)
            artifacts[name] = {"path": name, "sha256": file_sha256(target)}
        source = {
            "schema_version": "1.0.0",
            "source_id": f"ncbi-{snapshot_date}",
            "source_name": "NCBI Taxonomy",
            "source_version": str(snapshot_date),
            "source_url": f"{ARCHIVE_ROOT}taxdmp_{snapshot_date}.zip",
            "source_documentation": NCBI_TAXONOMY_DOC,
            "source_sha256": archive_hash,
            "retrieved_at_utc": retrieved_at,
            "archive_members_sha256": member_hashes,
            "lineage_inputs": panel_inputs,
            "artifacts": artifacts,
            "scope_policy": {
                "family_inclusion": "Exact family-rank nodes in the configured arthropod clades, with a unique order-rank node in the clade.",
                "unresolved_scope": "Keep family-rank nodes without a unique order placement. Keep unknown identities and ranks in the lineage table.",
                "root_exclusion": "Record scientific-name homonyms outside the chosen arthropod root as excluded scope candidates.",
                "other_exclusions": "Unranked categories, subfamilies, uncatalogued taxa and family names available only from other authorities are outside the included family denominator.",
                "composite_groups": "Use Acari and Collembola as display roots and retain source-ranked constituent orders.",
                "source_boundary": "NCBI-curated INSDC taxonomy supports snapshot-bounded coverage. Other inventories and source-wide taxonomic completeness are unverified.",
                "reference_boundary": "This archive enumerates source taxonomy. A cohort reconciliation is required to establish eligible-reference coverage.",
                "taxonomy_identity": "Use scientific names with taxids from names.dmp and nodes.dmp. Resolve only NCBI-documented retired IDs in merged.dmp and report deleted and missing IDs.",
            },
        }
        (stage / "source.json").write_text(json.dumps(source, indent=2, sort_keys=True) + "\n", encoding="utf-8")
        if out_dir.exists():
            if (set(path.name for path in out_dir.iterdir()) != set(path.name for path in stage.iterdir()) or
                    any(file_sha256(path) != file_sha256(out_dir / path.name) for path in stage.iterdir())):
                raise ValueError(f"Refusing to overwrite a different normalized taxonomy snapshot: {out_dir}")
        else:
            stage.rename(out_dir)


def utc_timestamp(value):
    parsed = datetime.fromisoformat(value.removesuffix("Z") + ("+00:00" if value.endswith("Z") else ""))
    if parsed.utcoffset() != timezone.utc.utcoffset(parsed):
        raise ValueError("Archive retrieval timestamp must be in UTC")
    return parsed.isoformat(timespec="seconds").replace("+00:00", "Z")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", required=True, type=Path, help="Downloaded NCBI dated taxdmp_YYYY-MM-DD.zip")
    parser.add_argument("--snapshot-date", required=True, type=date.fromisoformat)
    parser.add_argument("--retrieved-at-utc", required=True, type=utc_timestamp)
    parser.add_argument("--expected-sha256", required=True)
    parser.add_argument("--panel", action="append", default=[], type=Path, help="Panel manifest CSV to project by taxid; repeatable")
    parser.add_argument("--out-dir", required=True, type=Path)
    args = parser.parse_args()
    build_source(args.archive, args.snapshot_date, args.retrieved_at_utc, args.out_dir, args.panel, args.expected_sha256)


if __name__ == "__main__":
    main()
