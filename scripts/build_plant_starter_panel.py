#!/usr/bin/env python3
"""Freeze an annotated plant ITS mapping exemplar from archived NCBI XML.

Offline use after an explicit source fetch, for example:
  python3 scripts/build_plant_starter_panel.py --input ncbi-X52320.1.xml
"""

import argparse
import csv
import gzip
import hashlib
import json
from pathlib import Path
import xml.etree.ElementTree as ET


ACCESSION = "X52320.1"
TEMPLATE_ID = "PLANTS_X52320.1_ITS_PLANT"
LENGTH_BP = 1100
FEATURES = [
    ("<1..228", "rRNA", "18S / SSU", "gene", 1, 228, "partial SSU in source"),
    ("229..496", "misc_feature", "ITS1", "spacer", 229, 496, "source annotated"),
    ("497..660", "rRNA", "5.8S", "gene", 497, 660, "source annotated"),
    ("661..847", "misc_feature", "ITS2", "spacer", 661, 847, "source annotated"),
    ("848..4222", "rRNA", "25S / LSU", "gene", 848, LENGTH_BP, "partial LSU flank retained"),
]


def sha256(raw):
    return hashlib.sha256(raw).hexdigest()


def write_csv(path, rows):
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), quoting=csv.QUOTE_ALL,
                                lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def freeze(input_path, output, retrieved_date):
    original = input_path.read_bytes()
    records = ET.fromstring(original).findall("GBSeq")
    if len(records) != 1 or records[0].findtext("GBSeq_accession-version") != ACCESSION:
        raise ValueError("The input must contain exactly the frozen X52320.1 record")
    record = records[0]
    if record.findtext("GBSeq_organism") != "Arabidopsis thaliana":
        raise ValueError("Unexpected source organism")
    sequence = record.findtext("GBSeq_sequence", "").upper()
    if len(sequence) != 4310 or int(record.findtext("GBSeq_length", "0")) != 4310:
        raise ValueError("Unexpected source record length")
    if set(sequence) - set("ACGT"):
        raise ValueError("The pinned exemplar requires unambiguous source bases")
    features = {(f.findtext("GBFeature_location"), f.findtext("GBFeature_key")): f
                for f in record.findall("./GBSeq_feature-table/GBFeature")}
    if any((location, kind) not in features for location, kind, *_ in FEATURES):
        raise ValueError("Source annotation boundaries differ from the frozen contract")
    expected_notes = {"229..496": "ITS1 (intrageneic spacer)",
                      "661..847": "ITS2 (intragenic spacer)"}
    for location, note in expected_notes.items():
        qualifiers = {q.findtext("GBQualifier_name"): q.findtext("GBQualifier_value")
                      for q in features[(location, "misc_feature")].findall("./GBFeature_quals/GBQualifier")}
        if qualifiers.get("note") != note:
            raise ValueError("Source spacer identity differs from the frozen contract")

    output.mkdir(parents=True, exist_ok=True)
    (output / "source").mkdir(exist_ok=True)
    source_name = "source/ncbi-X52320.1.xml.gz"
    source_path = output / source_name
    # Fix the gzip header across Python and operating system versions.
    with source_path.open("wb") as raw, gzip.GzipFile(
        filename="", fileobj=raw, mode="wb", mtime=0
    ) as compressed:
        compressed.write(original)
    archived = source_path.read_bytes()
    excerpt = sequence[:LENGTH_BP]
    scope = ("Single Arabidopsis thaliana genomic rDNA clone ATR3, ecotype Co10. "
             "Exact first 1,100 source bases retain a partial 18S flank, complete ITS1, 5.8S and ITS2, "
             "and the first 253 bases of 25S. A mapping exemplar; taxonomic coverage and PCR performance "
             "are evaluated separately. Source positions and local positions are identical.")
    rows = [{
        "template_id": TEMPLATE_ID, "sequence": excerpt, "marker_id": "ITS_PLANT",
        "organism": "Arabidopsis thaliana", "source_url": f"https://www.ncbi.nlm.nih.gov/nuccore/{ACCESSION}",
        "version": "plant-starter-v1", "group_id": "PLANTS", "target_group": "PLANTS",
        "accession_version": ACCESSION, "source_feature": "contiguous genomic nrDNA interval",
        "source_feature_location": f"1..{LENGTH_BP}", "source_start": 1, "source_end": LENGTH_BP,
        "source_strand": "+", "sequence_length": LENGTH_BP, "sequence_sha256": sha256(excerpt.encode("ascii")),
        "source_sequence_sha256": sha256(sequence.encode("ascii")), "source_record_length": len(sequence),
        "raw_source_file": source_name, "raw_source_sha256": sha256(archived),
        "source_status": "NCBI genomic source annotation", "partial": "true", "scope_note": scope,
        "retrieved_date": retrieved_date, "source_taxonomy": record.findtext("GBSeq_taxonomy", ""),
    }]
    landmarks = [{
        "template_id": TEMPLATE_ID, "accession_version": ACCESSION,
        "landmark_id": f"plant_{index}", "label": label, "start": start, "end": end,
        "landmark_type": kind, "boundary_status": status,
        "source_feature_location": location,
        "source_note": f"NCBI {ACCESSION} {feature} {location}; {status}",
    } for index, (location, feature, label, kind, start, end, status) in enumerate(FEATURES, 1)]
    write_csv(output / "templates.csv", rows)
    write_csv(output / "landmarks.csv", landmarks)
    (output / "templates.fasta").write_text(f">{TEMPLATE_ID} Arabidopsis thaliana {ACCESSION}:1-1100\n{excerpt}\n",
                                             encoding="ascii")
    manifest = {
        "schema_version": 1, "version": "plant-starter-v1", "created_date": retrieved_date,
        "status": "starter_mapping_panel", "n_templates": 1, "n_source_accessions": 1,
        "scope": scope, "coordinate_contract": "One-based inclusive ungapped bases from the exact contiguous X52320.1:1-1100 interval; no concatenation or inferred primer coordinates.",
        "sources": [{"file": source_name, "sha256": sha256(archived), "uncompressed_sha256": sha256(original),
                     "accessions": [ACCESSION], "endpoint": "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi",
                     "params": {"db": "nuccore", "id": ACCESSION, "rettype": "gb", "retmode": "xml"}}],
        "artifacts": {name: {"sha256": sha256((output / name).read_bytes()), "bytes": (output / name).stat().st_size}
                      for name in ("templates.csv", "templates.fasta", "landmarks.csv")},
        "builder": "scripts/build_plant_starter_panel.py",
    }
    (output / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, required=True)
    parser.add_argument("--output", type=Path, default=Path("data/pinned/PLANT_STARTER/v1"))
    parser.add_argument("--retrieved-date", default="2026-11-05")
    args = parser.parse_args()
    freeze(args.input, args.output, args.retrieved_date)
