#!/usr/bin/env python3
"""Exercise source identity, lineage resolution, and scope exclusions offline."""

import importlib.util
import io
import unittest
from zipfile import ZipFile

spec = importlib.util.spec_from_file_location("coi_taxonomy", "scripts/fetch_coi_family_taxonomy.py")
coi_taxonomy = importlib.util.module_from_spec(spec)
spec.loader.exec_module(coi_taxonomy)


def fixture_taxdump():
    nodes = [
        (1, 1, "no rank", "root"),
        (6656, 1, "phylum", "Arthropoda"),
        (6933, 6656, "subclass", "Acari"),
        (6935, 6933, "order", "Ixodida"),
        (83136, 6933, "order", "Trombidiformes"),
        (6937, 6935, "family", "Ixodidae"),
        (6956, 6937, "genus", "Ixodes"),
        (999000, 6956, "species", "Ixodes test"),
        (999001, 6933, "family", "Testidae"),
        (999002, 6935, "no rank", "unclassified Ixodida"),
        (999003, 6935, "subfamily", "Testinae"),
        (50622, 6656, "order", "Plecoptera"),
        (1266065, 1, "genus", "Plecoptera"),
    ]
    output = io.BytesIO()
    with ZipFile(output, "w") as archive:
        archive.writestr("nodes.dmp", "".join(f"{t}\t|\t{p}\t|\t{r}\t|\t\t|\n" for t, p, r, _ in nodes))
        archive.writestr("names.dmp", "".join(f"{t}\t|\t{n}\t|\t\t|\tscientific name\t|\n" for t, _, _, n in nodes))
        archive.writestr("merged.dmp", "998999\t|\t998998\t|\n998998\t|\t999000\t|\n")
        archive.writestr("delnodes.dmp", "998997\t|\n")
    output.seek(0)
    return output


class TaxdumpTests(unittest.TestCase):
    def setUp(self):
        with ZipFile(fixture_taxdump()) as dump:
            self.tables = coi_taxonomy.project_taxonomy(
                dump, {0, 6937, 999000, 998999, 998997, 998996, 999001, 999002, 1266065},
                {"Acari": 6933, "Plecoptera": 50622},
            )

    def test_scope_retains_orders_rank_ambiguity_and_homonyms(self):
        families = {row["family_taxid"]: row for row in self.tables["families.csv"]}
        self.assertEqual(set(families), {6937, 999001})
        self.assertEqual(families[6937]["order_taxid"], 6935)
        self.assertEqual(families[999001]["disposition"], "unresolved_scope")
        self.assertEqual(families[999001]["order_taxid"], "")
        orders = {row["order_taxid"]: row for row in self.tables["constituent_orders.csv"]}
        self.assertEqual(orders[83136]["order"], "Trombidiformes")
        self.assertEqual(orders[1266065]["disposition"], "excluded")
        self.assertEqual(orders[1266065]["source_rank"], "genus")
        self.assertEqual(orders[50622]["disposition"], "included")

    def test_mapped_retired_deleted_and_missing_taxids(self):
        lineages = {row["taxid"]: row for row in self.tables["taxon_lineages.csv"]}
        self.assertEqual(lineages[999000]["resolution_status"], "resolved")
        self.assertEqual(lineages[6937]["resolution_status"], "resolved")
        self.assertEqual(lineages[998999]["resolution_status"], "merged")
        self.assertEqual(lineages[998999]["accepted_taxid"], 999000)
        self.assertEqual(lineages[998999]["family_taxid"], 6937)
        self.assertEqual(lineages[998997]["resolution_status"], "deleted_taxid")
        self.assertEqual(lineages[998996]["resolution_status"], "taxid_not_in_snapshot")
        self.assertEqual(lineages[1266065]["resolution_status"], "outside_inventory_scope")
        self.assertNotIn("", lineages)
        self.assertEqual(lineages[999001]["resolution_status"], "unresolved_order")
        self.assertEqual(lineages[999001]["family_taxid"], 999001)
        self.assertEqual(lineages[999002]["resolution_status"], "unresolved_family")
        self.assertEqual(lineages[999002]["order_taxid"], 6935)


if __name__ == "__main__":
    unittest.main()
