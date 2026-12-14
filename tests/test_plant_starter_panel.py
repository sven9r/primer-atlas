#!/usr/bin/env python3
"""Replay the frozen Plant ITS starter panel from its archived source."""

import gzip
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest


ROOT = Path(__file__).resolve().parents[1]
PANEL = ROOT / "data/pinned/PLANT_STARTER/v1"


class PlantSourceChecks(unittest.TestCase):
    def test_frozen_panel_rebuilds_byte_for_byte(self):
        manifest = json.loads((PANEL / "manifest.json").read_text(encoding="utf-8"))
        source, = manifest["sources"]
        with tempfile.TemporaryDirectory() as temp:
            scratch = Path(temp)
            xml = scratch / "ncbi-X52320.1.xml"
            xml.write_bytes(gzip.decompress((PANEL / source["file"]).read_bytes()))
            output = scratch / "replay"
            subprocess.run([
                sys.executable,
                str(ROOT / manifest["builder"]),
                "--input", str(xml),
                "--output", str(output),
                "--retrieved-date", manifest["created_date"],
            ], check=True)

            for name in ("manifest.json", source["file"], *manifest["artifacts"]):
                with self.subTest(artifact=name):
                    self.assertEqual((PANEL / name).read_bytes(), (output / name).read_bytes())


if __name__ == "__main__":
    unittest.main()
