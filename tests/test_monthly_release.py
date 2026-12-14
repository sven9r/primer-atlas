"""Offline release gates. All storage and command clients are local fixtures."""
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
from coi_release_sidecar import sidecar
from check_release_files import check

BASE = "https://fixture.invalid/data"
VERSION = "123-2-COI"


class MonthlyRelease(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.addCleanup(os.chdir, Path.cwd())
        os.chdir(temp.name)
        self.folder = Path("data/releases/COI") / VERSION
        self.folder.mkdir(parents=True)
        self.path = self.folder / "manifest.json"
        self.prefix = f"{BASE}/releases/COI/{VERSION}/"
        state = {}
        csv = ("accession,target_group,sequence_sha256,header_sha256,source_file,"
               "source_sha256,source_acquired_at_utc\nTEST1.1,Fixture,a,b,,,\n")
        for key in ("records", "ledger", "panel_run_manifest"):
            path = self.folder / key
            path.write_text(csv if key != "panel_run_manifest" else "{}")
            state[key] = dict(local_path=str(path), url=self.prefix + key,
                              bytes=path.stat().st_size,
                              sha256=hashlib.sha256(path.read_bytes()).hexdigest())
        self.release = dict(marker_id="COI", release_version=VERSION,
                            artifacts={"coi_state_" + k: v for k, v in state.items()},
                            coi_retained_state=dict(retained_records=1, artifacts=state),
                            coi_family_inventory_required=True,
                            coi_family_inventory=dict(panel_run_manifest_sha256=state["panel_run_manifest"]["sha256"]))
        self.path.write_text(json.dumps(self.release))
        sidecar(self.path, VERSION, BASE, stage=True)
        self.release = json.loads(self.path.read_bytes())

    def test_roundtrip(self):
        sidecar(self.path, VERSION, BASE)
        self.assertEqual(self.release["artifacts"]["coi_geography"]["rows"], 1)
        with self.assertRaises(FileExistsError):
            sidecar(self.path, VERSION, BASE, stage=True)

    def test_reject_stale_inventory(self):
        self.release["coi_family_inventory"]["panel_run_manifest_sha256"] = "old"
        self.path.write_text(json.dumps(self.release))
        with self.assertRaisesRegex(ValueError, "inventory"):
            sidecar(self.path, VERSION, BASE)

    def test_reject_old_url(self):
        self.release["artifacts"]["coi_geography"]["url"] = self.prefix.replace(VERSION, "old") + "geography.csv.gz"
        self.path.write_text(json.dumps(self.release))
        with self.assertRaisesRegex(ValueError, "outside"):
            sidecar(self.path, VERSION, BASE)

    def test_reject_rehashed_stale_sidecar(self):
        entry = self.release["artifacts"]["coi_geography_manifest"]
        path = Path(entry["local_path"])
        proof = json.loads(path.read_bytes())
        proof["ledger_sha256"] = "old"
        path.write_text(json.dumps(proof))
        entry.update(bytes=path.stat().st_size, sha256=hashlib.sha256(path.read_bytes()).hexdigest())
        self.path.write_text(json.dumps(self.release))
        with self.assertRaisesRegex(ValueError, "sidecar differs"):
            sidecar(self.path, VERSION, BASE)

    def test_reject_corrupt_payload(self):
        (self.folder / "coi_geography/geography.csv.gz").write_bytes(b"partial")
        with self.assertRaisesRegex(ValueError, "sidecar differs"):
            sidecar(self.path, VERSION, BASE)

    def test_unlisted_file_blocks_upload(self):
        (self.folder / "leftover").write_text("stale")
        with patch.dict(os.environ, MARKER_ID="COI", RELEASE_ID=VERSION, ATLAS_DATA_BASE_URL=BASE):
            with self.assertRaisesRegex(ValueError, "Unexpected release file"):
                check("local")

    def test_fungal_upload_set_is_independent(self):
        folder = Path("data/releases/ITS_FUNGAL/123-2-ITS_FUNGAL")
        folder.mkdir(parents=True)
        path = folder / "index.json"
        path.write_text("{}")
        entry = dict(local_path=str(path), url=BASE + "/" + str(path.relative_to("data")),
                     bytes=2, sha256=hashlib.sha256(path.read_bytes()).hexdigest())
        (folder / "manifest.json").write_text(json.dumps(dict(
            marker_id="ITS_FUNGAL", release_version=folder.name, artifacts=dict(index=entry))))
        with patch.dict(os.environ, MARKER_ID="ITS_FUNGAL", RELEASE_ID=folder.name, ATLAS_DATA_BASE_URL=BASE):
            check("local")

    def test_publication_boundary(self):
        for name, body in {
            "aws": """case "$2" in
                list-objects-v2) if [ "$FAULT" = exists ]; then echo 1; else echo 0; fi ;;
                sync) [ "$FAULT" != sync ] ;;
                cp) cp "$3" latest.json ;;
                *) exit 99 ;;
                esac""",
            "curl": """for arg do url=$arg; done
                file=${url#*/releases/}
                if [ "$FAULT" = "$file" ]; then echo broken; else cat "data/releases/$file"; fi""",
            "Rscript": '[ "$FAULT" != retention ]',
        }.items():
            Path(name).write_text("#!/bin/sh\n" + body + "\n")
            Path(name).chmod(0o755)
        env = dict(PATH=str(Path.cwd()) + os.pathsep + os.environ["PATH"],
                   R2_ACCOUNT_ID="mock", R2_BUCKET="mock", AWS_ACCESS_KEY_ID="mock",
                   AWS_SECRET_ACCESS_KEY="mock", ATLAS_DATA_BASE_URL=BASE,
                   RELEASE_ID=VERSION, MARKER_ID="COI", VALIDATED_CHECKSUM="validated.sha256")
        checksum = hashlib.sha256(self.path.read_bytes()).hexdigest()
        for fault in ("exists", "sync", f"COI/{VERSION}/manifest.json",
                      f"COI/{VERSION}/coi_geography/geography.csv.gz", "retention",
                      "changed", "stage", "promote"):
            with self.subTest(fault=fault):
                digest = "0" * 64 if fault == "changed" else checksum
                Path("validated.sha256").write_text(f"{digest}  {self.path}\n")
                Path("latest.json").write_bytes(b"previous")
                result = subprocess.run(["bash", ROOT / "scripts/publish_r2.sh"],
                    env=dict(env, FAULT=fault, PROMOTE_RELEASE="false" if fault == "stage" else "true"),
                    capture_output=True, text=True)
                self.assertEqual(result.returncode == 0, fault in ("stage", "promote"), result.stderr)
                expected = self.path.read_bytes() if fault == "promote" else b"previous"
                self.assertEqual(Path("latest.json").read_bytes(), expected)
