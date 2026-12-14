# Versioned COI family coverage

The inventory reconciles an immutable COI acquisition cohort with the family-rank nodes in a dated NCBI Taxonomy archive. The initial snapshot covers all 22 arthropod display groups. It includes 20 order roots, six constituent orders of Acari and four of Collembola. Bivalvia lies outside the arthropod acquisition scope. The source tables preserve each family's scientific name, TaxId and parent TaxId, along with the order's TaxId and rank. They retain out-of-scope candidates where encountered, including the genus *Plecoptera* (TaxId 1266065), a homonym of the stonefly order (TaxId 50622). Families without a unique order placement remain in the source table with an unresolved disposition. [NCBI Taxonomy documentation](https://www.ncbi.nlm.nih.gov/datasets/docs/v2/data-processing/taxonomy-processing/taxonomy/)

The denominator is bounded by the [1 November 2026 NCBI Taxonomy archive](https://ftp.ncbi.nlm.nih.gov/pub/taxonomy/taxdump_archive/taxdmp_2026-11-01.zip). Completeness against specialist checklists, fossil lineages and other taxonomic inventories remains unverified across the 22 groups. For example, the snapshot contains 128 Araneae family nodes, and the World Spider Catalog v27 reports 139 families on 19 November 2026. A family-level crosswalk would be needed to interpret the difference. [World Spider Catalog v27](https://wsc.nmbe.ch/)

## First reconciled cohort

Coverage version `coi-family-v1-8bff9461e4501607` describes the local acquisition `2026-10-11-coi-growing-02`.

| Measurement | Count |
| --- | ---: |
| Display groups | 22 |
| Retained accession versions | 12,860 |
| Marker-verified accession versions | 11,977 |
| Marker-verified with an inventory family assignment | 11,711 |
| Marker-verified with family assignment unresolved | 266 |
| Families in scope | 2,230 |
| Families with zero verified assignments | 1,658 |
| Families with one or two verified assignments | 260 |
| Families with at least three verified assignments | 312 |

The unresolved verified records comprise 203 deleted source TaxIds, 50 with no unique family rank and 13 with no unique order rank. Historical accession TaxIds, names and acquisition QC remain in the evidence. The first cohort includes 19 retained records resolved through six documented TaxId merges. All 12,721 prior retained accession versions reconstruct the predecessor FASTA at its recorded SHA-256, `cdb5bb4f5c8e4cf52cdfdf4a1f1bbb6ca96b245f471b8aca95a89fb830f02d85`. The current cohort adds 139 accession versions. The real predecessor check used the frozen predecessor manifest and its FASTA checksum. The offline two-cohort fixture checks the prior panel manifest and every previous accession's group, header and sequence explicitly.

Zero means an included family has zero marker-verified assignments in the specified cohort. A family can retain legacy records and still have zero verified assignments. Unassigned accessions remain in group denominators, and order totals reconcile through the unresolved-order counts. Excluded or unresolved family scope has blank denominators. Primer-site scoreability requires separate evidence.

## Build and verify

The tracked source directory contains the normalized tables and a source manifest with the original archive URL, retrieval timestamp, member and artifact hashes, and the panel manifest hash used for the compact TaxId lookup. To rebuild normalized tables from a downloaded archive, use `scripts/fetch_coi_family_taxonomy.py` with the snapshot date, retrieval timestamp and expected SHA-256 listed in that manifest. Pass one or more acquisition panel manifests with `--panel`. Store the raw archive in `data/external/`.

Generate a fresh coverage bundle from a retained acquisition directory.

```sh
python3 scripts/build_coi_family_inventory.py build \
  --panel-dir data/derived/coi_reference_panel \
  --output-dir data/derived/coi_family_coverage/local
```

To verify, use `verify` with the same arguments. For a consecutive build, pass `--previous-panel-dir` to validate the exact prior acquisition manifest and each prior accession version's sequence, header and group. The builder verifies its source CSVs and acquisition manifest, reconciles every accession version to the panel FASTA, and verifies or atomically writes the family, group, order and assignment tables. It refuses to replace a different existing bundle. For TaxIds missing from the compact lookup, the builder can consult checksummed archived NCBI EFetch taxonomy and resolve a family only when its family and order IDs align with the inventory. Deleted dataset TaxIds stay explicit.

The tracked cohort bundle stores `assignments.csv.gz` to reduce storage. Its manifest and verifier use the decoded CSV bytes. The release builder stages the uncompressed assignments and normalized taxonomy with independent artifact checksums. The manifest's `coi_family_inventory.coverage` links to the outputs. For a family-level join use `display_group`, `accession` and `assignment_status` from `coi_family_inventory_assignments`. Order and family aggregation may use `order_taxid` and `family_taxid` on assigned rows.

Monthly acquisition rebuilds prior coverage when a retained panel and configured source are present. Use `COI_FAMILY_TAXONOMY_DIR` to select a different normalized source, or `COI_FAMILY_COVERAGE_DIR` to select a verified bundle for the exact previous acquisition. Family discovery is bounded to three family queries per group and 24 accession versions per query. Candidate selection prioritizes confirmed families with zero or sparse verified representation up to the sparse threshold, then fills the growth target from the remaining eligible pool. Original records retain their accession version and sequence/header checksums. Gap queries establish search and QC outcomes for that attempt.

Offline acquisition requires the cached responses for the selected family queries and their candidate fetches as well as the broad search inputs. Coverage build and verification use the local panel, source tables and archived taxonomy responses.
