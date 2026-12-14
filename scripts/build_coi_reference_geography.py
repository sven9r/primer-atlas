#!/usr/bin/env python3
"""Extract reported specimen origins from a frozen COI release's GenBank XML."""

from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import io
import json
import re
import tempfile
from collections import Counter, defaultdict
from decimal import Decimal
from pathlib import Path
from xml.etree import ElementTree as ET

ROOT = Path(__file__).resolve().parents[1]
PANEL_PREFIX = "data/derived/coi_reference_panel/"
SOURCE_QUALIFIERS = ("geo_loc_name", "country", "locality", "lat_lon")
COORDINATES = re.compile(r"([0-9]+(?:\.[0-9]+)?)\s*([NS])\s+([0-9]+(?:\.[0-9]+)?)\s*([EW])", re.I)
LOCATION_PLACEHOLDERS = {
    "", "missing", "not applicable", "not collected", "not provided",
    "restricted access", "unknown", "unavailable",
}


def sha256(data):
    return hashlib.sha256(data).hexdigest()


def verified_bytes(root, artifact):
    path = root / artifact["local_path"]
    data = path.read_bytes()
    if len(data) != artifact["bytes"] or sha256(data) != artifact["sha256"]:
        raise ValueError(f"Release artifact checksum or byte count differs: {path}")
    return data


def cohort_rows(root, artifact):
    rows = {}
    for row in csv.DictReader(io.StringIO(verified_bytes(root, artifact).decode("utf-8"))):
        accession = row["accession"]
        if not re.fullmatch(r"[A-Z][A-Z_]*[0-9]+\.[0-9]+", accession) or accession in rows:
            raise ValueError(f"Missing or repeated exact accession version: {accession}")
        rows[accession] = row
    if artifact.get("rows", len(rows)) != len(rows):
        raise ValueError("Release artifact row count differs")
    return rows


def source_qualifiers(data, accessions):
    result = {}
    for record in ET.fromstring(data).findall("./GBSeq"):
        accession = record.findtext("GBSeq_accession-version")
        if accession not in accessions:
            continue
        if accession in result:
            raise ValueError(f"GenBank XML repeats {accession}")
        qualifiers = defaultdict(list)
        for feature in record.findall("./GBSeq_feature-table/GBFeature"):
            if feature.findtext("GBFeature_key") != "source":
                continue
            for qualifier in feature.findall("./GBFeature_quals/GBQualifier"):
                name = qualifier.findtext("GBQualifier_name")
                if name in SOURCE_QUALIFIERS:
                    qualifiers[name].append(qualifier.findtext("GBQualifier_value"))
        result[accession] = dict(qualifiers)
    if result.keys() != accessions:
        raise ValueError(f"Ledger archive omits accession versions: {sorted(accessions - result.keys())[:5]}")
    return result


def usable_location(value):
    value = (value or "").strip()
    return value if value.casefold() not in LOCATION_PLACEHOLDERS else ""


def unambiguous_value(qualifiers, name):
    values = {usable_location(value) for value in qualifiers.get(name, [])} - {""}
    return values.pop() if len(values) == 1 else ""


def reported_coordinates(value):
    match = COORDINATES.fullmatch(value)
    if not match:
        return "", ""
    latitude, ns, longitude, ew = match.groups()
    if Decimal(latitude) > 90 or Decimal(longitude) > 180:
        return "", ""
    return (
        ("-" if ns.upper() == "S" else "") + latitude,
        ("-" if ew.upper() == "W" else "") + longitude,
    )


def geography_row(record, evidence, qualifiers):
    label = unambiguous_value(qualifiers, "geo_loc_name") or unambiguous_value(qualifiers, "country")
    country, _, detail = label.partition(":")
    country = usable_location(country)
    locality = usable_location(detail) or unambiguous_value(qualifiers, "locality")
    latitude, longitude = reported_coordinates(unambiguous_value(qualifiers, "lat_lon"))
    resolution = next(
        name for name, value in [
            ("coordinates", latitude), ("locality", locality), ("country", country), ("unresolved", True),
        ] if value
    )
    archive = evidence["source_file"]
    reason = ""
    if resolution == "unresolved":
        reason = "No usable specimen origin qualifier" if archive else "No archived GenBank source"
    return {
        "marker_id": "COI",
        "target_group": record["target_group"],
        "accession": record["accession"],
        "geo_loc_name_raw": next(iter(qualifiers.get("geo_loc_name", [])), ""),
        "country_raw": next(iter(qualifiers.get("country", [])), ""),
        "lat_lon_raw": next(iter(qualifiers.get("lat_lon", [])), ""),
        "country_or_territory": country,
        "locality": locality,
        "normalized_location": " · ".join(filter(None, (country, locality))),
        "geographic_resolution": resolution,
        "latitude": latitude,
        "longitude": longitude,
        "missing_location_reason": reason,
        "source_status": "verified_archived_genbank" if archive else "archive_unavailable",
        "source_file": archive,
        "source_sha256": evidence["source_sha256"],
        "source_acquired_at_utc": evidence["source_acquired_at_utc"],
        "source_qualifiers_json": json.dumps(qualifiers, ensure_ascii=False, sort_keys=True, separators=(",", ":")),
    }


def write_atomically(path, data):
    with tempfile.NamedTemporaryFile(dir=path.parent, delete=False) as handle:
        staged = Path(handle.name)
        try:
            handle.write(data)
            handle.close()
            staged.chmod(0o644)
            staged.replace(path)
        finally:
            staged.unlink(missing_ok=True)


def build(root, release_version, *, manifest_path=None, output=None):
    if not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9._-]*", release_version):
        raise ValueError("Supply the release version, without a path")
    manifest_path = manifest_path or root / "data" / "releases" / "COI" / release_version / "manifest.json"
    release = json.loads(manifest_path.read_bytes())
    if release["marker_id"] != "COI" or release["release_version"] != release_version:
        raise ValueError("Release identity differs from the requested COI cohort")
    retained = release["coi_retained_state"]
    artifacts = retained["artifacts"]
    records = cohort_rows(root, artifacts["records"])
    ledger = cohort_rows(root, artifacts["ledger"])
    if not records or len(records) != retained["retained_records"] or records.keys() != ledger.keys():
        raise ValueError("Release records and ledger have different retained accessions")

    archives = {
        artifact["restore_path"][len(PANEL_PREFIX):]: artifact
        for key, artifact in artifacts.items()
        if key.startswith("source_") and artifact["restore_path"].startswith(PANEL_PREFIX)
    }
    by_source = defaultdict(set)
    for accession, record in records.items():
        evidence = ledger[accession]
        for field in ("target_group", "sequence_sha256", "header_sha256"):
            if record[field] != evidence[field]:
                raise ValueError(f"Release records and ledger disagree on {field} for {accession}")
        path = evidence["source_file"]
        if path:
            if path not in archives or evidence["source_sha256"] != archives[path]["sha256"]:
                raise ValueError(f"Ledger source lacks matching release proof for {accession}")
            by_source[path].add(accession)

    qualifiers = {}
    for path, accessions in by_source.items():
        qualifiers.update(source_qualifiers(verified_bytes(root, archives[path]), accessions))
    rows = [
        geography_row(record, ledger[accession], qualifiers.get(accession, {}))
        for accession, record in records.items()
    ]
    body = io.StringIO(newline="")
    writer = csv.DictWriter(body, fieldnames=list(rows[0]), lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
    binary = io.BytesIO()
    with gzip.GzipFile(fileobj=binary, filename="", mode="wb", mtime=0) as zipped:
        zipped.write(body.getvalue().encode("utf-8"))
    data = binary.getvalue()

    counts = Counter(row["geographic_resolution"] for row in rows)
    name = "geography.csv.gz"
    sidecar = {
        "schema_version": "1.0.0",
        "marker_id": "COI",
        "release_version": release_version,
        "records_sha256": artifacts["records"]["sha256"],
        "ledger_sha256": artifacts["ledger"]["sha256"],
        "source_archive_count": len(by_source),
        "source_type": "Release-archived NCBI Nucleotide GenBank XML source features",
        "resolution_counts": counts,
        "geography": {"path": name, "sha256": sha256(data), "bytes": len(data), "rows": len(rows)},
    }
    output = output or root / "data" / "coi_geography" / release_version
    output.mkdir(parents=True, exist_ok=True)
    write_atomically(output / name, data)
    write_atomically(output / "manifest.json", (json.dumps(sidecar, indent=2, sort_keys=True) + "\n").encode("utf-8"))
    return sidecar


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--release", required=True)
    parser.add_argument("--root", type=Path, default=ROOT)
    args = parser.parse_args()
    print(json.dumps(build(args.root, args.release), indent=2, sort_keys=True))
