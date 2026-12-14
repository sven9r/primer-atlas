"""Offline coverage, provenance and append-only fixture for COI family releases."""
import csv
import gzip
import json
from pathlib import Path
import sys
import tempfile
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
import build_coi_family_inventory as inventory
from build_coi_reference_panel import digest, write_fasta


class FamilyInventoryTests(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)
        self.catalog = self.root / "catalog.csv"
        self.catalog.write_text("order\nAcari\nCollembola\nBivalvia\n")
        self.source = self.root / "source"
        self.source.mkdir()
        scopes = {
            "groups.csv": [
                ("Acari", "1", "snapshot_scope", "Dated source descendants"),
                ("Collembola", "2", "snapshot_scope", "Dated source descendants"),
            ],
            "constituent_orders.csv": [
                ("Acari", "Ixodida", "11", "order", "included", ""),
                ("Acari", "Trombidiformes", "12", "order", "included", ""),
                ("Collembola", "Entomobryomorpha", "21", "order", "included", ""),
                ("Collembola", "Neelipleona", "22", "order", "included", ""),
            ],
            "families.csv": [
                ("Acari", "Ixodida", "11", "Ixodidae", "111", "included", ""),
                ("Acari", "Ixodida", "11", "Argasidae", "112", "included", ""),
                ("Acari", "Trombidiformes", "12", "Tetranychidae", "121", "included", ""),
                ("Acari", "Trombidiformes", "12", "Eriophyidae", "122", "included", ""),
                ("Acari", "Trombidiformes", "12", "Excluded family", "123", "excluded", "Source policy fixture"),
                ("Collembola", "", "", "Family X", "200", "unresolved_scope", "No explicit order"),
                ("Collembola", "Entomobryomorpha", "21", "Isotomidae", "211", "included", ""),
                ("Collembola", "Neelipleona", "22", "Neelidae", "221", "included", ""),
            ],
            "taxon_lineages.csv": [
                ("501", "501", "Acari", "Ixodida", "11", "Ixodidae", "111", "resolved"),
                ("502", "501", "Acari", "Ixodida", "11", "Ixodidae", "111", "merged"),
                ("503", "503", "Acari", "Trombidiformes", "12", "Tetranychidae", "121", "resolved"),
                ("504", "504", "Acari", "Trombidiformes", "12", "Excluded family", "123", "excluded_family"),
                ("601", "601", "Collembola", "Entomobryomorpha", "21", "Isotomidae", "211", "resolved"),
                ("602", "602", "Collembola", "Entomobryomorpha", "21", "", "", "unresolved_family"),
                ("603", "603", "Collembola", "", "", "Family X", "200", "unresolved_order"),
            ],
        }
        for name, rows in scopes.items():
            with (self.source / name).open("w", newline="") as handle:
                writer = csv.writer(handle)
                writer.writerow(inventory.SOURCE_TABLES[name])
                writer.writerows(rows)
        self.write_manifest(self.source, "source.json", scopes, source_id="fixture-taxonomy",
                            source_name="Fixture NCBI Taxonomy", source_version="2026-11-01",
                            source_url="https://example.org/dated.tar.gz", source_sha256="1" * 64,
                            retrieved_at_utc="2026-11-19T00:00:00Z")
        self.first_rows = [
            ("AB100001.1", "Acari", "501", True),
            ("AB100002.1", "Acari", "502", True),
            ("AB100003.1", "Acari", "503", False),
            ("AB100004.1", "Acari", "504", True),
            ("AB100005.1", "Acari", "", True),
            ("AB200001.1", "Collembola", "601", True),
            ("AB200002.1", "Collembola", "602", True),
            ("AB200003.1", "Collembola", "603", True),
            ("AB200004.1", "Collembola", "501", True),
        ]
        self.first = self.make_panel("first", self.first_rows)

    def write_manifest(self, directory, file, names, **contents):
        path = directory / file
        contents["artifacts"] = {name: {"path": name, "sha256": inventory.sha256(directory / name)} for name in names}
        path.write_text(json.dumps(contents) + "\n")
        return inventory.sha256(path)

    def make_panel(self, release, definitions, prior="", changed_accession=""):
        path = self.root / release
        path.mkdir()
        taxa = path / "raw" / "content"
        taxa.mkdir(parents=True)
        xml = b"""<TaxaSet><Taxon><TaxId>505</TaxId><Rank>species</Rank><LineageEx>
        <Taxon><TaxId>11</TaxId><ScientificName>Ixodida</ScientificName><Rank>order</Rank></Taxon>
        <Taxon><TaxId>112</TaxId><ScientificName>Argasidae</ScientificName><Rank>family</Rank></Taxon>
        </LineageEx></Taxon></TaxaSet>"""
        archive_sha = digest(xml)
        (taxa / f"{archive_sha}.xml").write_bytes(xml)
        sequences, rows = {}, []
        for accession, group, taxid, verified in definitions:
            header = accession + " fixture COI reference"
            sequence = "ACGT" * 175 if accession != changed_accession else "TGCA" * 175
            sequences[accession] = (header, sequence)
            rows.append(dict(marker_id="COI", target_group=group, accession=accession, taxid=taxid,
                             taxonomy_status="resolved", order="", family="Prior label" if taxid == "502" else "",
                             taxonomy_source_sha256=archive_sha if taxid == "505" else "",
                             sequence_sha256=digest(sequence), header_sha256=digest(header),
                             qc_status="verified_marker_feature" if verified else "retained_marker_unverified"))
        write_fasta(path / "panel.fasta", sequences)
        with (path / "panel_manifest.csv").open("w", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=inventory.PANEL_COLUMNS)
            writer.writeheader()
            writer.writerows(rows)
        self.write_manifest(path, "run_manifest.json", ("panel.fasta", "panel_manifest.csv"), marker_id="COI",
                            release_id=release, groups=["Acari", "Collembola"], retained_count=len(rows),
                            verified_marker_count=sum(row[3] for row in definitions),
                            previous_run_manifest_sha256=prior)
        return path

    def run_inventory(self, action, panel, output, previous=None):
        return inventory.run(action, self.source, panel, output, self.catalog, 3, previous)

    def rows(self, file, key):
        with file.open() as handle:
            return {row[key]: row for row in csv.DictReader(handle)}

    def test_exact_taxon_identity_totals_and_distinct_absence(self):
        out = self.root / "out"
        manifest = self.run_inventory("build", self.first, out)
        self.assertEqual(self.run_inventory("verify", self.first, out), manifest)
        families = self.rows(out / "families.csv", "family")
        self.assertEqual(families["Ixodidae"]["coverage_status"], "sparse")
        self.assertEqual(families["Argasidae"]["retained_records"], "0")
        self.assertEqual(families["Tetranychidae"]["retained_records"], "1")
        self.assertEqual(families["Tetranychidae"]["coverage_status"], "zero_verified")
        self.assertEqual(families["Family X"]["verified_records"], "")
        self.assertEqual(families["Excluded family"]["coverage_status"], "excluded")
        self.assertEqual(families["Excluded family"]["retained_records"], "")
        groups = self.rows(out / "groups.csv", "display_group")
        self.assertEqual(groups["Acari"]["retained_records"], "5")
        self.assertEqual(groups["Acari"]["assigned_records"], "3")
        self.assertEqual(groups["Acari"]["unassigned_verified_records"], "2")
        self.assertEqual(groups["Collembola"]["unresolved_order_records"], "2")
        orders = self.rows(out / "constituent_orders.csv", "order")
        self.assertEqual(orders["Neelipleona"]["retained_records"], "0")
        self.assertEqual(orders["Entomobryomorpha"]["unassigned_verified_records"], "1")
        assignments = self.rows(out / "assignments.csv", "accession")
        self.assertEqual(assignments["AB100002.1"]["accepted_taxid"], "501")
        self.assertEqual(assignments["AB100002.1"]["source_labels_differ"], "1")
        self.assertEqual(assignments["AB200004.1"]["resolution_status"], "display_group_conflict")
        self.assertEqual(assignments["AB200003.1"]["resolution_status"], "unresolved_order")
        self.assertEqual(assignments["AB100005.1"]["resolution_status"], "missing_taxid")

    def test_second_immutable_build_adds_verified_family_and_preserves_version(self):
        first_out, second_out = self.root / "out1", self.root / "out2"
        a = self.run_inventory("build", self.first, first_out)
        before = (first_out / "families.csv").read_bytes()
        prior = inventory.sha256(self.first / "run_manifest.json")
        records = [*self.first_rows, ("AB100001.2", "Acari", "505", True)]
        second = self.make_panel("second", records, prior=prior)
        b = self.run_inventory("build", second, second_out, previous=self.first)
        self.assertNotEqual(a["inventory_id"], b["inventory_id"])
        self.assertEqual(a["retained_count"] + 1, b["retained_count"])
        self.assertEqual((first_out / "families.csv").read_bytes(), before)
        assignments = self.rows(second_out / "assignments.csv", "accession")
        self.assertEqual(assignments["AB100001.2"]["assignment_basis"], "checksummed_ncbi_efetch")
        families = self.rows(second_out / "families.csv", "family")
        self.assertEqual(families["Argasidae"]["coverage_status"], "sparse")
        with self.assertRaisesRegex(ValueError, "differs from source and cohort"):
            self.run_inventory("build", second, first_out, previous=self.first)
        for name, rows, changed in (
            ("mutated", records, "AB100001.1"),
            ("removed", records[1:], ""),
        ):
            invalid = self.make_panel(name, rows, prior=prior, changed_accession=changed)
            with self.subTest(name=name), self.assertRaisesRegex(ValueError, r"append-only retention failed: AB100001.1"):
                self.run_inventory("build", invalid, self.root / name / "out", previous=self.first)

    def test_compact_version_verifies_against_uncompressed_artifact_checksums(self):
        out = self.root / "compact"
        manifest = self.run_inventory("build", self.first, out)
        assignments = out / "assignments.csv"
        assignments.with_suffix(".csv.gz").write_bytes(gzip.compress(assignments.read_bytes(), mtime=0))
        assignments.unlink()
        self.assertEqual(self.run_inventory("verify", self.first, out), manifest)

    def test_build_and_verify_fail_on_modified_evidence(self):
        out = self.root / "out"
        self.run_inventory("build", self.first, out)
        (out / "families.csv").write_text("tampered coverage\n")
        with self.assertRaisesRegex(ValueError, "differs from source and cohort"):
            self.run_inventory("verify", self.first, out)
        (self.source / "families.csv").write_text("tampered taxonomy\n")
        with self.assertRaisesRegex(ValueError, "Artifact checksum"):
            self.run_inventory("verify", self.first, out)
        (self.first / "panel.fasta").write_text("tampered FASTA\n")
        with self.assertRaisesRegex(ValueError, "Artifact checksum"):
            self.run_inventory("verify", self.first, out)


if __name__ == "__main__":
    unittest.main()
