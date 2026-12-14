#!/usr/bin/env python3
"""Acquire an append-only, accession-versioned arthropod COI panel.

Original responses and legacy FASTA bytes are archived. New templates are
explicitly annotated COI features, not arbitrary complete mitochondrial records.
Query counts, retained records, marker QC and primer-site scoreability are
different quantities; this builder establishes only the first three.
"""
from __future__ import annotations

import argparse
import collections
import csv
import hashlib
import importlib.metadata
import json
import math
import os
import re
import shutil
import subprocess
import sys
import time
from pathlib import Path
import xml.etree.ElementTree as ET

from fetch_coi_family_taxonomy import GROUP_ROOTS

ROOT = Path(__file__).resolve().parents[1]
CLIENT = ROOT / "vendor/ncbi_entrez/ncbi_entrez.py"
SCRIPT_SHA256 = hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
QUERY_SUFFIX = ("[Organism:exp] AND (COI[Gene] OR CO1[Gene] OR COX1[Gene] OR COXI[Gene])"
                " AND 500:20000[SLEN] NOT COII[Title]")
FIELDS = ("marker_id", "target_group", "accession", "entrez_uid", "taxid", "organism", "order", "family", "genus", "species",
          "taxonomy_status", "taxonomy_source_sha256", "taxonomy_source_file", "first_release_id", "added_at_utc", "header",
          "sequence_sha256", "header_sha256", "template_length_bp", "qc_status", "sequence_kind",
          "feature_start", "feature_end", "feature_strand", "feature_boundary_state", "marker_length_bp",
          "source_sha256", "source_file", "source_acquired_at_utc", "previous_run_manifest_sha256",
          "baseline_source", "original_raw_bytes_available", "published_release_id",
          "published_artifact_url", "published_artifact_sha256", "order_taxid", "family_taxid")
FAMILY_GAP_SEARCHES_PER_GROUP = 3
FAMILY_GAP_SEARCH_LIMIT = 24
REQUEST_DELAYS = (0.4, 2, 4, 8, 16, 32)
_RUNTIME_REPORTED = False


def digest(value):
    return hashlib.sha256(value.encode() if isinstance(value, str) else value).hexdigest()


def file_hash(path):
    return digest(Path(path).read_bytes())


def utc_now():
    return time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())


def read_csv(path):
    with Path(path).open() as handle:
        return list(csv.DictReader(handle))


def write_csv(path, rows, fields):
    with Path(path).open("w") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def accession_from_header(header):
    token = header.split()[0]
    token = re.sub(r"^_R_", "", token)
    if "|" in token:
        candidates = [part for part in token.split("|") if re.fullmatch(r"[A-Z][A-Z_]*[0-9]+\.[0-9]+", part)]
        if len(candidates) != 1:
            raise ValueError("Legacy header lacks one unique accession version")
        token = candidates[0]
    if not re.fullmatch(r"[A-Z][A-Z_]*[0-9]+\.[0-9]+", token):
        raise ValueError("Reference identity must contain an accession version: " + token)
    return token


def read_fasta(path):
    records, header, parts = {}, None, []
    for line in Path(path).read_text().splitlines():
        if line.startswith(">"):
            if header is not None:
                accession = accession_from_header(header)
                if accession in records:
                    raise ValueError("Repeated FASTA accession version: " + accession)
                records[accession] = (header, "".join(parts))
            header, parts = line[1:], []
        elif line.strip():
            if header is None:
                raise ValueError("FASTA sequence lacks a header")
            parts.append(line.strip())
    if header is not None:
        accession = accession_from_header(header)
        if accession in records:
            raise ValueError("Repeated FASTA accession version: " + accession)
        records[accession] = (header, "".join(parts))
    return records


def write_fasta(path, records):
    with Path(path).open("w") as handle:
        for header, sequence in records.values():
            handle.write(">" + header + "\n")
            for start in range(0, len(sequence), 80):
                handle.write(sequence[start:start + 80] + "\n")


def safe_transport_message(message):
    """Keep helper diagnostics useful without exposing credential-bearing URLs."""
    if not isinstance(message, str):
        return "Malformed helper error message"
    for name in ("NCBI_API_KEY", "NCBI_EUTILS_API_KEY"):
        secret = os.environ.get(name)
        if secret:
            message = message.replace(secret, "[redacted]")
    message = re.sub(r"https?://[^\s<>]+", "[redacted URL]", message, flags=re.I)
    message = re.sub(r"\bBearer\s+[A-Za-z0-9._~+/-]+=*", "Bearer [redacted]", message, flags=re.I)
    message = re.sub(
        r"((?:api[_-]?key|access[_-]?token|authorization|password|secret)\s*[\"']?\s*[:=]\s*)"
        r"(?:\"[^\"]*\"|'[^']*'|[^\s,;]+)",
        r"\1[redacted]", message, flags=re.I)
    # A helper response is data, so it must not create extra log lines/commands.
    return re.sub(r"[\x00-\x1f\x7f]+", " ", message)[:500]


def helper_failure(response):
    """Decode nonzero helper exits before deciding whether another call helps."""
    try:
        reply = json.loads(response.stdout)
    except (json.JSONDecodeError, TypeError):
        return ("invalid_helper_reply", "Helper did not return structured JSON "
                f"(exit {response.returncode}); raw output withheld", None, False)
    if not isinstance(reply, dict):
        return "invalid_helper_reply", "Helper returned a non-object JSON value", None, False
    error = reply.get("error", {})
    if not isinstance(error, dict):
        error = {}
    code = error.get("code", "helper_exit")
    if not isinstance(code, str) or not re.fullmatch(r"[A-Za-z0-9_]{1,80}", code):
        code = "helper_error"
    raw_message = error.get("message", f"Helper exited with status {response.returncode}")
    status = error.get("http_status")
    if not isinstance(status, int) or isinstance(status, bool) or not 400 <= status <= 599:
        # requests.HTTPError includes this prefix before its (possibly secret) URL.
        match = re.search(r"\b([45]\d\d)\s+(?:Client|Server)\s+Error\b", str(raw_message), re.I)
        status = int(match.group(1)) if match else None
    message = safe_transport_message(raw_message)
    retry = code in {"network_error", "invalid_response", "missing_raw_response"}
    if status is not None:
        retry = status in {408, 429} or status >= 500
    if re.search(r"CERTIFICATE_VERIFY_FAILED|certificate verify failed", message, re.I):
        retry = False
    return code, message, status, retry


def report_helper_runtime():
    global _RUNTIME_REPORTED
    if _RUNTIME_REPORTED:
        return
    try:
        requests_version = importlib.metadata.version("requests")
    except importlib.metadata.PackageNotFoundError:
        requests_version = "unavailable"
    print(f"NCBI helper runtime: Python {sys.version.split()[0]}; "
          f"executable {sys.executable}; requests {requests_version}", file=sys.stderr, flush=True)
    _RUNTIME_REPORTED = True


def request(endpoint, params, output, offline=False, refresh=False):
    key = digest(json.dumps(dict(endpoint=endpoint, params=params), sort_keys=True))[:24]
    suffix = "json" if params.get("retmode") == "json" else "xml"
    destination = output / "raw" / "cache" / f"{endpoint}_{key}.{suffix}"
    destination.parent.mkdir(parents=True, exist_ok=True)
    if not destination.exists() or refresh:
        if offline:
            raise RuntimeError("Offline acquisition cache missing: " + destination.name)
        report_helper_runtime()
        # Failed refreshes must not overwrite the existing cached response or
        # mistake that old response for a successful newly fetched response.
        pending = destination.with_name(f".{destination.name}.{os.getpid()}.pending")
        config = dict(endpoint=endpoint, params=params, max_items=4, max_depth=2,
                      timeout_sec=60, save_raw=True, raw_output_path=str(pending))
        last_error = "unknown"
        try:
            for attempt, delay in enumerate(REQUEST_DELAYS, start=1):
                pending.unlink(missing_ok=True)
                time.sleep(delay)
                try:
                    response = subprocess.run([sys.executable, str(CLIENT)], input=json.dumps(config),
                                              capture_output=True, text=True, timeout=90, check=False)
                    try:
                        reply = json.loads(response.stdout)
                    except (json.JSONDecodeError, TypeError):
                        reply = None
                    if (response.returncode == 0 and isinstance(reply, dict)
                            and reply.get("ok") is True and pending.exists() and pending.stat().st_size):
                        pending.replace(destination)
                        break
                    if response.returncode == 0 and isinstance(reply, dict) and reply.get("ok") is True:
                        code, message, status, retry = ("missing_raw_response",
                            "Helper reported success without saving a nonempty response", None, True)
                    else:
                        code, message, status, retry = helper_failure(response)
                except subprocess.TimeoutExpired:
                    code, message, status, retry = "helper_timeout", "Helper exceeded its 90-second limit", None, True
                except (FileNotFoundError, PermissionError) as error:
                    code, message, status, retry = "helper_launch_error", type(error).__name__, None, False
                except (OSError, subprocess.SubprocessError) as error:
                    code, message, status, retry = "helper_process_error", type(error).__name__, None, True
                last_error = f"{code}" + (f"; HTTP {status}" if status is not None else "") + f"; {message}"
                again = retry and attempt < len(REQUEST_DELAYS)
                print(f"NCBI {endpoint} attempt {attempt}/{len(REQUEST_DELAYS)} failed: {last_error}; "
                      + (f"retry in {REQUEST_DELAYS[attempt]}s" if again else "no further retry"),
                      file=sys.stderr, flush=True)
                if not again:
                    raise RuntimeError(f"NCBI {endpoint} failed after {attempt} attempt(s): {last_error}")
        finally:
            pending.unlink(missing_ok=True)
    # Immutable content addresses keep old source hashes valid across refreshes.
    source_hash = file_hash(destination)
    frozen = output / "raw" / "content" / f"{source_hash}.{suffix}"
    frozen.parent.mkdir(parents=True, exist_ok=True)
    if not frozen.exists():
        shutil.copy2(destination, frozen)
    return frozen


def qualifiers(feature):
    result = collections.defaultdict(list)
    for qualifier in feature.findall("./GBFeature_quals/GBQualifier"):
        result[qualifier.findtext("GBQualifier_name", "")].append(qualifier.findtext("GBQualifier_value", ""))
    return result


def is_coi_feature(feature):
    values = qualifiers(feature)
    genes = [re.sub(r"[^a-z0-9]", "", value.lower()) for value in values.get("gene", [])]
    products = values.get("product", [])
    return any(gene in {"coi", "co1", "cox1", "coxi", "mtco1", "mtcox1"} for gene in genes) or any(
        re.search(r"\bcytochrome\s+(?:c\s+)?oxidase\s+(?:subunit\s+)?(?:i|1)\b", product, re.I)
        for product in products)


def reverse_complement(sequence):
    return sequence.translate(str.maketrans("ACGTURYSWKMBDHVN", "TGCAAYRSWMKVHDBN"))[::-1]


def extract_coi(record, minimum=500, maximum=2000, max_ambiguity=0.02):
    sequence = record.findtext("GBSeq_sequence", "").upper()
    if not sequence or re.search(r"[^ACGTURYSWKMBDHVN]", sequence):
        return None, "missing_or_invalid_record_sequence"
    candidates = [feature for feature in record.findall("./GBSeq_feature-table/GBFeature")
                  if feature.findtext("GBFeature_key") in {"CDS", "gene"} and is_coi_feature(feature)]
    cds = [feature for feature in candidates if feature.findtext("GBFeature_key") == "CDS"]
    candidates = cds or candidates
    if len(candidates) != 1:
        return None, "missing_coi_feature" if not candidates else "ambiguous_coi_features"
    feature = candidates[0]
    values = qualifiers(feature)
    if "pseudo" in values or "pseudogene" in values:
        return None, "annotated_pseudogene"
    intervals = feature.findall("./GBFeature_intervals/GBInterval")
    if len(intervals) != 1:
        return None, "compound_coi_feature_withheld"
    interval = intervals[0]
    left, right = interval.findtext("GBInterval_from"), interval.findtext("GBInterval_to")
    if not left or not right:
        return None, "missing_coi_feature_bounds"
    left, right = int(left), int(right)
    start, end = min(left, right), max(left, right)
    if start < 1 or end > len(sequence):
        return None, "coi_feature_outside_record"
    complement = interval.find("GBInterval_iscomp")
    strand = -1 if (complement is not None and complement.get("value", "true") != "false") or left > right else 1
    marker = sequence[start - 1:end]
    if strand == -1:
        marker = reverse_complement(marker)
    ambiguous = sum(base not in "ACGT" for base in marker)
    if len(marker) < minimum or len(marker) > maximum:
        return None, "coi_feature_length_outside_qc"
    if len(marker) - ambiguous < minimum or ambiguous / len(marker) > max_ambiguity:
        return None, "coi_feature_ambiguity_outside_qc"
    location = feature.findtext("GBFeature_location", "")
    # Fuzzy ends describe a partial marker, while its record coordinates still
    # identify real sequenced bases. Never interpret them as complete-gene ends.
    boundary = "partial" if "<" in location or ">" in location else "complete_annotated_interval"
    return dict(sequence=marker, feature_start=start, feature_end=end, feature_strand=strand,
                feature_boundary_state=boundary, marker_length_bp=len(marker)), "verified_marker_feature"


def record_identity(record):
    accession = record.findtext("GBSeq_accession-version", "")
    uid = next((value.text.split(":", 1)[1] for value in record.findall("./GBSeq_other-seqids/GBSeqid")
                if (value.text or "").startswith("gi:")), "")
    taxids = []
    for feature in record.findall("./GBSeq_feature-table/GBFeature"):
        if feature.findtext("GBFeature_key") == "source":
            taxids.extend(value.split(":", 1)[1] for value in qualifiers(feature).get("db_xref", []) if value.startswith("taxon:"))
    return accession, uid, taxids[0] if len(set(taxids)) == 1 else ""


def taxonomy_rows(document):
    result = {}
    for taxon in document.findall("./Taxon"):
        taxid = taxon.findtext("TaxId", "")
        nodes = list(taxon.findall("./LineageEx/Taxon")) + [taxon]
        row = dict(taxid=taxid, organism=taxon.findtext("ScientificName", ""), taxonomy_status="resolved")
        for rank in ("order", "family", "genus", "species"):
            matches = [node for node in nodes if node.findtext("Rank") == rank]
            row[rank] = matches[0].findtext("ScientificName", "") if len(matches) == 1 else ""
            if rank in ("order", "family"):
                row[rank + "_taxid"] = matches[0].findtext("TaxId", "") if len(matches) == 1 else ""
        row["lineage_names"] = [node.findtext("ScientificName", "") for node in nodes]
        row["lineage_taxids"] = [node.findtext("TaxId", "") for node in nodes]
        result[taxid] = row
    return result


def plan_targets(groups, previous_counts, target_total, minimum, growth=0.01, monthly=False):
    if minimum < 1 or target_total < minimum * len(groups) or growth < 0:
        raise ValueError("Reference target cannot be below the per-group minimum")
    targets = {group: max(minimum, math.ceil(previous_counts.get(group, 0) * (1 + growth))
                         if monthly else previous_counts.get(group, 0)) for group in groups}
    total = max(target_total, sum(targets.values()))
    while sum(targets.values()) < total:
        group = min(groups, key=lambda value: (targets[value], groups.index(value)))
        targets[group] += 1
    return targets


def diverse_selection(rows, number):
    # Round-robin source organism labels, without claiming those labels are
    # accepted species identities. This reduces repeated-label dominance.
    bins = collections.defaultdict(list)
    for row in sorted(rows, key=lambda item: (-int(item.get("marker_length_bp") or 0), digest(item["accession"]))):
        bins[row.get("organism") or row["accession"]].append(row)
    queues = [collections.deque(bins[key]) for key in sorted(bins)]
    selected = []
    while queues and len(selected) < number:
        for queue in queues:
            if len(selected) == number:
                break
            selected.append(queue.popleft())
        queues = [queue for queue in queues if queue]
    return selected


def load_family_priorities(directory, previous_dir, groups):
    directory = Path(directory)
    manifest_path = directory / "manifest.json"
    families_path = directory / "families.csv"
    manifest = json.loads(manifest_path.read_text())
    previous_run = Path(previous_dir) / "run_manifest.json"
    if (manifest.get("marker_id") != "COI"
            or manifest.get("panel_run_manifest_sha256") != file_hash(previous_run)):
        raise ValueError("COI family coverage must describe the exact previous acquisition run")
    artifact = manifest.get("artifacts", {}).get(families_path.name, {})
    if artifact.get("path") != families_path.name or artifact.get("sha256") != file_hash(families_path):
        raise ValueError("COI family coverage scientific input checksum failed")
    sparse_below = manifest.get("sparse_below")
    if type(sparse_below) is not int or sparse_below < 2:
        raise ValueError("COI family coverage lacks a valid sparse threshold")
    gaps = {group: {} for group in groups}
    seen = set()
    for row in read_csv(families_path):
        if row["disposition"] != "included":
            continue
        group = row["display_group"]
        key = (row["order_taxid"], row["family_taxid"])
        count = int(row["verified_records"])
        expected_status = "zero_verified" if count == 0 else "sparse" if count < sparse_below else "represented"
        if (group not in gaps or any(not re.fullmatch(r"[1-9][0-9]*", taxid) for taxid in key)
                or key[1] in seen or count < 0 or count > int(row["retained_records"])
                or row["coverage_status"] != expected_status):
            raise ValueError("COI family coverage contains invalid family identities or counts")
        seen.add(key[1])
        if count < sparse_below:
            gaps[group][key] = count
    return gaps, sparse_below, [manifest_path, families_path]


def archive_family_priorities(paths, output, sparse_below):
    if not paths:
        return None
    provenance = dict(sparse_below=sparse_below, max_family_queries_per_group=FAMILY_GAP_SEARCHES_PER_GROUP,
                      candidate_limit_per_query=FAMILY_GAP_SEARCH_LIMIT, artifacts={})
    for path in paths:
        checksum = file_hash(path)
        archived = output / "raw" / "content" / f"{checksum}{path.suffix}"
        archived.parent.mkdir(parents=True, exist_ok=True)
        if not archived.exists():
            shutil.copy2(path, archived)
        if file_hash(archived) != checksum:
            raise ValueError("COI family coverage archive checksum failed")
        provenance["artifacts"][path.name] = dict(sha256=checksum, path=str(archived.relative_to(output)))
    return provenance


def family_key(row):
    return row["order_taxid"], row["family_taxid"]


def gap_order(counts, release_id):
    return sorted(counts, key=lambda key: (counts[key], digest(release_id + ":" + key[1])))


def gap_selection(rows, gaps, sparse_below, number, release_id):
    # Fill one accession at a time in the least-covered family. Once its
    # verified count reaches the sparse threshold, leave it to the broad pool.
    buckets = collections.defaultdict(list)
    for row in rows:
        key = family_key(row)
        if key in gaps:
            buckets[key].append(row)
    queues = {key: collections.deque(diverse_selection(bins, len(bins))) for key, bins in buckets.items()}
    counts = {key: gaps[key] for key in queues}
    selected = []
    while queues and len(selected) < number:
        key = gap_order(counts, release_id)[0]
        selected.append(queues[key].popleft())
        counts[key] += 1
        if counts[key] >= sparse_below or not queues[key]:
            del queues[key]
            del counts[key]
    return selected


def import_previous(directory, output):
    records = read_fasta(directory / "panel.fasta")
    metadata = read_csv(directory / "panel_manifest.csv")
    if len(metadata) != len(records) or {row["accession"] for row in metadata} != set(records):
        raise RuntimeError("Previous manifest and FASTA accession sets differ")
    previous_hash = file_hash(directory / "run_manifest.json")
    previous_manifest = output / "raw" / "lineage" / f"{previous_hash}.json"
    previous_manifest.parent.mkdir(parents=True, exist_ok=True)
    if not previous_manifest.exists():
        shutil.copy2(directory / "run_manifest.json", previous_manifest)
    for row in metadata:
        header, sequence = records[row["accession"]]
        if digest(sequence) != row["sequence_sha256"] or digest(header) != row["header_sha256"]:
            raise RuntimeError("Previous sequence or header hash differs: " + row["accession"])
        row["previous_run_manifest_sha256"] = previous_hash
    for folder in ("raw", "legacy_raw"):
        source = directory / folder
        if source.exists() and source.resolve() != (output / folder).resolve():
            shutil.copytree(source, output / folder, dirs_exist_ok=True)
    return records, {row["accession"]: row for row in metadata}, previous_hash


def verify_retained_marker_qc(records, metadata, output):
    """Recheck stored raw evidence without changing a retained sequence/header."""
    source_cache, taxon_cache = {}, {}
    for accession, row in metadata.items():
        source = row.get("source_file")
        if not source:
            row["qc_status"] = "retained_marker_source_unavailable"
            continue
        path = output / source
        expected_hash = row.get("source_sha256")
        if source not in source_cache:
            if not path.exists() or file_hash(path) != expected_hash:
                raise RuntimeError("Retained marker source checksum failed: " + accession)
            source_cache[source] = {node.findtext("GBSeq_accession-version"): node
                                    for node in ET.parse(path).getroot().findall("./GBSeq")}
        node = source_cache[source].get(accession)
        if node is None:
            raise RuntimeError("Retained marker source omits its accession version: " + accession)
        taxon_hash = row.get("taxonomy_source_sha256")
        if taxon_hash and taxon_hash not in taxon_cache:
            taxonomy_path = output / (row.get("taxonomy_source_file") or f"raw/content/{taxon_hash}.xml")
            if not taxonomy_path.exists() or file_hash(taxonomy_path) != taxon_hash:
                raise RuntimeError("Retained taxonomy source checksum failed: " + accession)
            taxon_cache[taxon_hash] = taxonomy_rows(ET.parse(taxonomy_path).getroot())
        taxon = taxon_cache.get(taxon_hash, {}).get(row.get("taxid"), {})
        for rank in ("order", "family"):
            if not row.get(rank + "_taxid") and rank in taxon and taxon[rank] == row.get(rank):
                row[rank + "_taxid"] = taxon[rank + "_taxid"]
        feature, reason = extract_coi(node)
        if row["target_group"] not in taxon.get("lineage_names", []):
            row["qc_status"] = "retained_taxonomy_membership_unresolved"
        elif feature is None:
            row["qc_status"] = "retained_marker_unverified_" + reason
        else:
            expected = feature["sequence"] if row.get("sequence_kind") == "extracted_coi_feature" else node.findtext("GBSeq_sequence", "").upper()
            if records[accession][1].upper() != expected:
                row["qc_status"] = "retained_raw_differs_from_marker_source"
            else:
                row["qc_status"] = "verified_retained_marker_evidence"


def archive_legacy(directory, output, groups):
    result, archived = {}, []
    for path in sorted(directory.glob("*/*_GB.fasta")):
        group = path.parent.name
        destination = output / "legacy_raw" / group / path.name
        destination.parent.mkdir(parents=True, exist_ok=True)
        if destination.exists() and file_hash(destination) != file_hash(path):
            raise RuntimeError("Archived legacy FASTA changed: " + path.name)
        if not destination.exists():
            shutil.copy2(path, destination)
        archived.append(dict(target_group=group, path=str(destination.relative_to(output)), sha256=file_hash(path),
                             active_group=group in groups, records=len(read_fasta(path))))
        if group not in groups:
            continue
        for accession, (header, sequence) in read_fasta(path).items():
            if accession in result and result[accession][1:3] != (header, sequence):
                raise RuntimeError("Legacy accession has conflicting sequence/header/group evidence: " + accession)
            result[accession] = (group, header, sequence, file_hash(path))
    return result, archived


def run(args):
    output = Path(args.output_dir).resolve()
    group_rows = [row for row in read_csv(args.groups_file) if row["order"] != "Bivalvia"]
    groups = [row["order"] for row in group_rows]
    unsupported = set(groups) - GROUP_ROOTS.keys()
    if unsupported:
        raise ValueError("COI groups lack confirmed NCBI clade TaxIds: " + ", ".join(sorted(unsupported)))
    root_taxids = {group: str(GROUP_ROOTS[group]) for group in groups}
    gaps, sparse_below, coverage_paths = {group: {} for group in groups}, 0, []
    if getattr(args, "family_coverage_dir", None):
        if not args.previous_dir:
            raise ValueError("COI family coverage requires a previous acquisition directory")
        gaps, sparse_below, coverage_paths = load_family_priorities(args.family_coverage_dir, args.previous_dir, groups)
    output.mkdir(parents=True, exist_ok=True)
    built_at = utc_now()
    records, metadata, previous_hash = {}, {}, ""
    if args.previous_dir:
        records, metadata, previous_hash = import_previous(Path(args.previous_dir), output)
        verify_retained_marker_qc(records, metadata, output)
    family_provenance = archive_family_priorities(coverage_paths, output, sparse_below)
    legacy, legacy_files = archive_legacy(Path(args.legacy_raw_dir), output, groups) if args.legacy_raw_dir else ({}, [])
    if args.previous_dir:
        previous_manifest = json.loads((Path(args.previous_dir) / "run_manifest.json").read_text())
        inherited = {row["path"]: row for row in previous_manifest.get("legacy_archives", [])}
        inherited.update({row["path"]: row for row in legacy_files})
        legacy_files = list(inherited.values())
    published = read_csv(args.published_baseline) if args.published_baseline else []
    required = {row["accession"]: row for row in published if row["target_group"] in groups}
    for accession, (group, header, sequence, source_hash) in legacy.items():
        required.setdefault(accession, dict(target_group=group, accession=accession, template=header,
                                           baseline_source="local legacy raw FASTA"))
    counts = collections.Counter(row["target_group"] for row in metadata.values())
    for accession, row in required.items():
        if accession not in metadata:
            counts[row["target_group"]] += 1
    targets = plan_targets(groups, counts, args.target_total, args.minimum_per_group,
                           args.growth, monthly=bool(args.previous_dir or required))
    for accession, prior in required.items():
        if accession in metadata:
            if prior.get("published_release_id") and not metadata[accession].get("published_release_id"):
                metadata[accession]["first_release_id"] = prior["published_release_id"]
                if metadata[accession].get("sequence_kind") == "published_accession_record_recovery":
                    metadata[accession]["baseline_source"] = "published release accession recovery"
            for field in ("published_release_id", "published_artifact_url", "published_artifact_sha256"):
                if prior.get(field) and not metadata[accession].get(field):
                    metadata[accession][field] = prior[field]
    searches, rejections, taxonomy_cache = [], [], {}

    def fetch_taxonomy(taxids):
        missing = sorted(set(taxids) - set(taxonomy_cache) - {""})
        for start in range(0, len(missing), 100):
            ids = missing[start:start + 100]
            path = request("efetch", dict(db="taxonomy", id=",".join(ids), retmode="xml"),
                           output, args.offline)
            values = taxonomy_rows(ET.parse(path).getroot())
            for taxid, row in values.items():
                row["taxonomy_source_sha256"] = file_hash(path)
                row["taxonomy_source_file"] = str(path.relative_to(output))
                taxonomy_cache[taxid] = row
            for taxid in ids:
                taxonomy_cache.setdefault(taxid, dict(taxid=taxid, taxonomy_status="unresolved",
                                                     taxonomy_source_sha256=file_hash(path)))

    def acquire(ids, group, mandatory=False):
        candidates = []
        for start in range(0, len(ids), 100):
            selected = ids[start:start + 100]
            path = request("efetch", dict(db="nuccore", id=",".join(selected), rettype="gb", retmode="xml"),
                           output, args.offline)
            fetched = list(ET.parse(path).getroot().findall("./GBSeq"))
            response_hash = file_hash(path)
            if not fetched:
                raise RuntimeError("NCBI returned no sequence records for an acquisition batch")
            identities = [record_identity(record) for record in fetched]
            returned_accessions = [identity[0] for identity in identities]
            returned_uids = [identity[1] for identity in identities]
            requested = set(selected)
            returned = set(returned_accessions) if all("." in value for value in selected) else set(returned_uids)
            if len(fetched) != len(selected) or returned != requested or len(set(returned_accessions)) != len(fetched):
                raise RuntimeError("NCBI returned a different accession-version/UID set from the requested batch")
            fetch_taxonomy([identity[2] for identity in identities])
            for record, (accession, uid, taxid) in zip(fetched, identities):
                if accession in metadata:
                    continue
                feature, status = extract_coi(record)
                taxon = taxonomy_cache.get(taxid, {})
                membership = (group in taxon.get("lineage_names", []) if mandatory
                              else root_taxids[group] in taxon.get("lineage_taxids", []))
                if not membership and not mandatory:
                    rejections.append(dict(target_group=group, accession=accession, reason="taxonomy_membership_unresolved", source_sha256=response_hash))
                    continue
                if feature is None and not mandatory:
                    rejections.append(dict(target_group=group, accession=accession, reason=status, source_sha256=response_hash))
                    continue
                legacy_value = legacy.get(accession)
                prior = required.get(accession, {})
                if legacy_value is not None:
                    header, sequence = legacy_value[1:3]
                    original_available = True
                    source_record = record.findtext("GBSeq_sequence", "").upper()
                    if sequence.upper() != source_record:
                        status = "legacy_raw_differs_from_accession_record"
                    elif feature is not None:
                        status = "verified_legacy_marker_record"
                    else:
                        status = "legacy_marker_unverified_" + status
                    kind = "legacy_raw_record"
                elif mandatory:
                    header = prior.get("template") or prior.get("header") or accession
                    sequence = record.findtext("GBSeq_sequence", "").upper()
                    original_available = False
                    status = "verified_published_marker_recovery" if feature is not None else "published_marker_unverified_" + status
                    kind = "published_accession_record_recovery"
                else:
                    sequence = feature["sequence"]
                    header = accession + " " + group + " annotated COI feature"
                    original_available, kind = True, "extracted_coi_feature"
                if not sequence:
                    raise RuntimeError("Retained accession has no recoverable sequence: " + accession)
                expected_hash = prior.get("sequence_sha256")
                if expected_hash and digest(sequence) != expected_hash:
                    raise RuntimeError("Recovered published sequence hash differs: " + accession)
                row = dict(marker_id="COI", target_group=group, accession=accession, entrez_uid=uid, taxid=taxid,
                           organism=taxon.get("organism") or record.findtext("GBSeq_organism", ""),
                           taxonomy_status=taxon.get("taxonomy_status", "unresolved"),
                           taxonomy_source_sha256=taxon.get("taxonomy_source_sha256", ""),
                           taxonomy_source_file=taxon.get("taxonomy_source_file", ""),
                           first_release_id=prior.get("first_release_id") or prior.get("published_release_id") or args.release_id,
                           added_at_utc=prior.get("added_at_utc") or built_at, header=header,
                           sequence_sha256=digest(sequence), header_sha256=digest(header), template_length_bp=len(sequence),
                           qc_status=status, sequence_kind=kind, source_sha256=response_hash,
                           source_file=str(path.relative_to(output)),
                           source_acquired_at_utc=time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime(path.stat().st_mtime)),
                           previous_run_manifest_sha256=previous_hash,
                           baseline_source=prior.get("baseline_source") or ("published release accession recovery" if mandatory else "new NCBI annotated COI feature"),
                           original_raw_bytes_available=original_available)
                for rank in ("order", "family", "genus", "species", "order_taxid", "family_taxid"):
                    row[rank] = taxon.get(rank, "")
                if feature is not None:
                    row.update({key: value for key, value in feature.items() if key != "sequence"})
                if mandatory and not membership:
                    row["qc_status"] = "retained_taxonomy_membership_unresolved"
                for field in ("published_release_id", "published_artifact_url", "published_artifact_sha256"):
                    row[field] = prior.get(field, "")
                row["_sequence"] = sequence
                candidates.append(row)
            print(f"{group}: recovered/fetched {min(start + 100, len(ids))}/{len(ids)} records; accepted candidates={len(candidates)}", flush=True)
        return candidates

    def discover(group, term, limit, strategy, **provenance):
        path = request("esearch", dict(db="nuccore", term=term, retmode="json", retmax=limit, idtype="acc"),
                       output, args.offline, args.refresh)
        search = json.loads(path.read_text())["esearchresult"]
        audit = dict(target_group=group, strategy=strategy, query=term, available_query_records=int(search["count"]),
                     fetched_candidate_limit=limit, source_sha256=file_hash(path),
                     source_file=str(path.relative_to(output)), **provenance)
        searches.append(audit)
        return search.get("idlist", []), audit

    # Recover every previously published identity before searching for additions.
    for group in groups:
        ids = sorted(accession for accession, row in required.items() if row["target_group"] == group and accession not in metadata)
        for row in acquire(ids, group, mandatory=True) if ids else []:
            sequence = row.pop("_sequence")
            records[row["accession"]] = (row["header"], sequence)
            metadata[row["accession"]] = row
    verified_counts = collections.Counter(row["target_group"] for row in metadata.values()
                                         if row["qc_status"].startswith("verified"))
    verified_targets = plan_targets(groups, verified_counts, args.target_total, args.minimum_per_group)
    for group in groups:
        retained_n = sum(row["target_group"] == group for row in metadata.values())
        targets[group] = max(targets[group], retained_n + max(0, verified_targets[group] - verified_counts[group]))
    qa = []
    for group in groups:
        previous_n = counts[group]
        retained = [row for row in metadata.values() if row["target_group"] == group]
        requested = max(0, targets[group] - len(retained))
        group_gaps = gaps[group]
        pool, gap_searches, examined = [], [], set(metadata)
        if requested:
            for key in gap_order(group_gaps, args.release_id)[:FAMILY_GAP_SEARCHES_PER_GROUP]:
                order_id, family_id = key
                ids, audit = discover(group, "txid" + family_id + QUERY_SUFFIX, FAMILY_GAP_SEARCH_LIMIT, "family_gap",
                                      order_taxid=order_id, family_taxid=family_id, prior_verified_records=group_gaps[key])
                batch = list(dict.fromkeys(value for value in ids[:FAMILY_GAP_SEARCH_LIMIT] if value not in examined))
                found = acquire(batch, group)
                examined.update(batch)
                pool.extend(found)
                audit["candidate_records_examined"] = len(batch)
                matches = {row["accession"] for row in found if family_key(row) == key}
                audit["eligible_records_in_requested_family"] = len(matches)
                gap_searches.append((audit, matches))
        gap_capacity = len(gap_selection(pool, group_gaps, sparse_below, requested, args.release_id))
        uids, search = discover(group, group + QUERY_SUFFIX, max(2000, targets[group] * 3), "group_pool")
        uids = list(dict.fromkeys(uid for uid in uids if uid not in examined))
        broad_pool, consumed = [], 0
        while len(broad_pool) + gap_capacity < requested and consumed < len(uids):
            batch_size = max(100, math.ceil((requested - len(broad_pool) - gap_capacity) * 1.25))
            batch = uids[consumed:consumed + batch_size]
            broad_pool.extend(acquire(batch, group))
            consumed += len(batch)
        search["candidate_records_examined"] = consumed
        pool.extend(broad_pool)
        gap_chosen = gap_selection(pool, group_gaps, sparse_below, requested, args.release_id)
        gap_ids = {row["accession"] for row in gap_chosen}
        remaining = [row for row in pool if row["accession"] not in gap_ids]
        chosen = gap_chosen + diverse_selection(remaining, requested - len(gap_chosen))
        chosen_ids = {row["accession"] for row in chosen}
        for audit, matches in gap_searches:
            audit["selected_additions_in_requested_family"] = len(chosen_ids & matches)
        for row in chosen:
            sequence = row.pop("_sequence")
            records[row["accession"]] = (row["header"], sequence)
            metadata[row["accession"]] = row
        after = sum(row["target_group"] == group for row in metadata.values())
        verified = sum(row["target_group"] == group and row["qc_status"].startswith("verified") for row in metadata.values())
        qa.append(dict(target_group=group, previous_retained=previous_n, target_retained=targets[group],
                       added_new=after - previous_n, retained_after=after, verified_marker_records=verified,
                       minimum_per_group=args.minimum_per_group, target_met=after >= targets[group],
                       minimum_met=verified >= args.minimum_per_group, verified_target=verified_targets[group],
                       verified_target_met=verified >= verified_targets[group],
                       available_query_records=search["available_query_records"],
                       candidate_records_examined=consumed + sum(audit["candidate_records_examined"] for audit, _ in gap_searches),
                       family_gap_searches=len(gap_searches), family_gap_additions=len(gap_chosen),
                       target_shortfall_reason="" if after >= targets[group] else "bounded candidates exhausted before target; query counts are pre-QC",
                       release_id=args.release_id))
        print(f"{group}: retained={after}, target={targets[group]}, verified marker records={verified}", flush=True)
    rows = sorted(metadata.values(), key=lambda row: (groups.index(row["target_group"]), row["accession"]))
    write_fasta(output / "panel.fasta", {row["accession"]: records[row["accession"]] for row in rows})
    for name in ("panel_manifest.csv", "ledger.csv", "taxonomy.csv"):
        write_csv(output / name, rows, FIELDS)
    write_csv(output / "growth_qa.csv", qa, list(qa[0]))
    write_csv(output / "rejections.csv", rejections, ("target_group", "accession", "reason", "source_sha256"))
    artifacts = {name: dict(sha256=file_hash(output / name), path=name) for name in (
        "panel.fasta", "panel_manifest.csv", "ledger.csv", "taxonomy.csv", "growth_qa.csv", "rejections.csv")}
    manifest = dict(schema_version="1.0.0", marker_id="COI", release_id=args.release_id, built_at_utc=built_at,
                    target_total_minimum=args.target_total, minimum_per_group=args.minimum_per_group,
                    monthly_growth_fraction=args.growth, previous_run_manifest_sha256=previous_hash,
                    retained_count=len(rows), verified_marker_count=sum(row["qc_status"].startswith("verified") for row in rows),
                    published_baseline_count=len(published), archived_legacy_records=sum(row["records"] for row in legacy_files),
                    archived_legacy_active_records=sum(row["records"] for row in legacy_files if row.get("active_group")),
                    groups=groups, group_taxonomy_root_taxids=root_taxids, targets=targets, searches=searches,
                    legacy_archives=legacy_files, artifacts=artifacts,
                    source_client_sha256=file_hash(CLIENT), acquisition_code_sha256=SCRIPT_SHA256,
                    limitations=["Query counts precede marker-feature and taxonomy QC.",
                                 "A retained COI fragment does not establish either primer binding site.",
                                 "Public accession recoveries cannot prove unavailable original raw-file byte identity.",
                                 "Sampling uses bounded searches with order/family priorities when supplied and balances source organism labels. Unsuccessful gap queries do not establish taxon absence from GenBank."])
    if family_provenance is not None:
        manifest["family_prioritization"] = family_provenance
    (output / "run_manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
    if any(not row["target_met"] or not row["verified_target_met"] for row in qa):
        raise RuntimeError("One or more groups did not meet the retained target; inspect growth_qa.csv")
    print(f"COI panel complete: {len(rows)} unique accession versions across {len(groups)} target groups", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", default=str(ROOT / "data/derived/coi_reference_panel"))
    parser.add_argument("--groups-file", default=str(ROOT / "data/orders_22.csv"))
    parser.add_argument("--previous-dir")
    parser.add_argument("--legacy-raw-dir")
    parser.add_argument("--published-baseline")
    parser.add_argument("--family-coverage-dir", help="Validated family inventory for the exact previous acquisition run")
    parser.add_argument("--target-total", type=int, default=10000)
    parser.add_argument("--minimum-per-group", type=int, default=100)
    parser.add_argument("--growth", type=float, default=0.01)
    parser.add_argument("--release-id", default=time.strftime("%Y-%m-%d", time.gmtime()))
    parser.add_argument("--offline", action="store_true")
    parser.add_argument("--refresh", action="store_true")
    args = parser.parse_args()
    run(args)


if __name__ == "__main__":
    main()
