#!/usr/bin/env python3
"""Build a small voucher-backed Madagascar–Finland pilot from saved BOLD exports."""

import argparse
import ast
import csv
import hashlib
import json
import re
import subprocess
from collections import Counter, defaultdict
from pathlib import Path


DATASETS = {"DS-MICROMA": {"Madagascar"}, "DS-FILEPRO": {"Finland", "Aland"}}
REGION = {"DS-MICROMA": "Madagascar", "DS-FILEPRO": "Finland"}
TERMINAL_PRIMERS = ({"LepF1", "LCO1490"}, {"LepR1", "HCO2198"})
ANCHOR = Path("data/reference/coi_reference_NC_001322.1.fasta")
OUTPUT_FIELDS = (
    "template", "order", "family", "region", "locality_key", "dataset", "country", "site", "coordinate",
    "institution", "voucher_id", "voucher_evidence", "voucher_type", "sample_id", "accession", "bin_uri",
    "primers_forward", "primers_reverse",
)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def primer_names(value):
    # BOLD TSV uses a list of strings, some containing comma-separated primers.
    return set(re.findall(r"([A-Za-z0-9_]+):[A-Za-z]+", value))


def read_candidates(path, dataset, audit):
    with path.open(encoding="utf-8-sig", newline="") as handle:
        for record in csv.DictReader(handle, delimiter="\t"):
            audit["source_rows"] += 1
            if record["country/ocean"] not in DATASETS[dataset]:
                audit["outside_region"] += 1
                continue
            family = record["family"].strip()
            if record["order"] != "Lepidoptera" or record["marker_code"] != "COI-5P" or not re.fullmatch(r"[A-Z][a-z]+idae", family):
                audit["marker_or_family_unresolved"] += 1
                continue
            museum_id = record["museumid"].strip()
            if museum_id.lower() in {"none", "na", "n/a", "unknown", "not provided"}:
                museum_id = ""
            registered = record["voucher_type"] == "Vouchered:Registered Collection"
            voucher_id = museum_id or (record["sampleid"].strip() if registered else "")
            if not voucher_id or not record["inst"].strip() or not record["processid"]:
                audit["voucher_unresolved"] += 1
                continue
            try:
                lat, lon = ast.literal_eval(record["coord"])
                if not (-90 <= lat <= 90 and -180 <= lon <= 180) or (lat == 0 and lon == 0):
                    raise ValueError
            except (ValueError, TypeError, SyntaxError):
                audit["coordinate_unresolved"] += 1
                continue
            forward, reverse = (primer_names(record[key]) for key in ("primers_forward", "primers_reverse"))
            if not (forward and reverse and forward <= TERMINAL_PRIMERS[0] and reverse <= TERMINAL_PRIMERS[1]):
                audit["generating_primers_outside_screen"] += 1
                continue
            sequence = record["nuc"].upper().replace("-", "")
            if not re.fullmatch(r"[ACGTRYSWKMBDHVN]+", sequence) or sum(sequence.count(base) for base in "ACGT") < 500:
                audit["short_or_ambiguous_coi"] += 1
                continue
            region = REGION[dataset]
            yield dict(template=record["processid"], order="Lepidoptera", family=family, region=region,
                       locality_key=f"{region}:{lat:.1f},{lon:.1f}", dataset=dataset, country=record["country/ocean"],
                       site=record["site"], coordinate=record["coord"], institution=record["inst"],
                       voucher_id=voucher_id, voucher_evidence="museum ID" if museum_id else "registered collection sample ID",
                       voucher_type=record["voucher_type"], sample_id=record["sampleid"], accession=record["insdc_acs"],
                       bin_uri=record["bin_uri"], primers_forward=record["primers_forward"],
                       primers_reverse=record["primers_reverse"], sequence=sequence)


def save_csv(path, rows, fields):
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, extrasaction="ignore", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def select(rows, directory):
    grouped = defaultdict(list)
    for row in rows:
        grouped[row["family"], row["region"]].append(row)
    families = sorted({row["family"] for row in rows})
    regions = list(REGION.values())
    eligible = {family for family in families if all(
        len(grouped[family, region]) >= 6 and len({r["locality_key"] for r in grouped[family, region]}) >= 3
        for region in regions
    )}
    report, selected = [], []
    for family in families:
        for region in regions:
            candidates = grouped[family, region]
            by_locality = defaultdict(list)
            seen_clusters = set()
            for row in candidates:
                key = (row["locality_key"], row["bin_uri"] or row["sequence"])
                if key not in seen_clusters:
                    seen_clusters.add(key)
                    by_locality[row["locality_key"]].append(row)
            # Round-robin across collection cells. The hash gives a stable order without
            # privileging the most northerly sites or any particular collecting project.
            sites = sorted(by_locality, key=lambda key: hashlib.sha256(key.encode()).digest())
            sample = []
            if family in eligible:
                for depth in range(max(map(len, by_locality.values()))):
                    sample.extend(by_locality[site][depth] for site in sites if len(by_locality[site]) > depth)
                    if len(sample) >= 24:
                        break
                sample = sample[:24]
                selected.extend(sample)
            report.append(dict(family=family, region=region, candidates=len(candidates),
                               locality_cells=len(sites), selected=len(sample),
                               contributes_to_pilot=family in eligible))
    save_csv(directory / "family_inventory.csv", report, tuple(report[0]))
    return selected


def build(directory):
    audit, sources, rows = {}, {}, []
    for dataset in DATASETS:
        path = directory / (dataset + ".tsv")
        audit[dataset] = Counter()
        sources[dataset] = {"sha256": sha(path), "bytes": path.stat().st_size}
        source_manifest = directory / (dataset + ".json")
        if source_manifest.is_file():
            sources[dataset]["retrieval"] = json.loads(source_manifest.read_text())
        rows.extend(read_candidates(path, dataset, audit[dataset]))
    rows.sort(key=lambda row: (-sum(row["sequence"].count(base) for base in "ACGT"), row["template"]))
    seen, deduped = set(), []
    for row in rows:
        identities = {(row["institution"].casefold(), row["voucher_id"].casefold()), ("BOLD", row["template"])}
        if row["accession"]:
            identities.add(("INSDC", row["accession"].split(".")[0]))
        if seen & identities:
            audit[row["dataset"]]["duplicate_identity"] += 1
        else:
            deduped.append(row)
            audit[row["dataset"]]["eligible"] += 1
        seen.update(identities)
    chosen = select(deduped, directory)
    if not chosen:
        raise ValueError("No common families pass the collection and voucher screen")
    raw = directory / "selected_fragments.fasta"
    raw.write_text("".join(f">{r['template']}\n{r['sequence']}\n" for r in chosen), encoding="ascii")
    aligned = directory / "Lepidoptera_COX1_reference_aligned.fasta"
    command = ["mafft", "--thread", "4", "--quiet", "--keeplength", "--addfragments", str(raw), str(ANCHOR)]
    result = subprocess.check_output(command, text=True)
    aligned.write_text("\n".join(line if line.startswith(">") else line.upper()
                                  for line in result.splitlines()) + "\n", encoding="ascii")
    save_csv(directory / "selected_specimens.csv", chosen, OUTPUT_FIELDS)
    manifest = {"source_files": sources, "intake_counts": audit, "selected": len(chosen),
                "families": sorted({r['family'] for r in chosen}), "reference_sha256": sha(ANCHOR),
                "alignment_sha256": sha(aligned), "mafft_command": command,
                "software": subprocess.check_output(["mafft", "--version"], stderr=subprocess.STDOUT, text=True).strip()}
    (directory / "pilot_manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
    print(f"Selected {len(chosen)} from {len(manifest['families'])} shared families.")


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("directory", type=Path)
    build(cli.parse_args().directory)
