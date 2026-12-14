# Reported specimen origins in the COI reference

The Reference library shows origins for the active target group, country and locality. The world map plots reported GenBank coordinates on a bundled Natural Earth land map. Multiple accessions at identical coordinates share a marker. The location table also includes accessions with textual geography and unknown origins. Country and locality are the submitted labels, which can vary in precision and spelling. The archived qualifiers describe specimen origins. Taxon ranges and sampling coverage require separate evidence.

## Choosing a comparison source

Open **More → Compare regions · COI**. When the active scoring release lacks matching specimen origins, the app opens **Specimen origins · Nov 2026**. The 19 November inventory contains 12,860 specimens with 160 country or territory labels. Use Filters to choose two subsets. For example, Canada has 564 records and Germany has 17. Lineages compares group and family counts. Overview maps the reported coordinates, and Records lets you download the selected metadata. The inventory CSV identifies its source and omits scoring columns.

**BeePrime · study** uses the study’s own accession-level evidence. Regional scores for other pairs require verified origin data for the corresponding scoring release. The COI alignment tab appears only for sources with matching frozen alignments. The app keeps the November inventory separate from all scored collections.

In scored comparisons, the app uses accession-level scores for the chosen assay and reference. Changing the taxonomic stratum changes the eligible total, the country counts in the selectors, the map and the exported rows. The sidebar reports how many eligible records have a country or territory label. The breakdown counts usable coordinates first, then locality without coordinates, then country without locality or coordinates, then unknown. A coordinate can be usable even when its country is unreported. Site-profile denominators include all accessions in the selected subset, including sequences with unavailable sites. The original BeePrime study keeps its separate provenance. Where only its bundled exact Hymenoptera scores are available, regional comparison uses that scored subset and identifies its size.

## Comparing deeper lineages

Open Compare regions → Lineages and choose two disjoint geographic subsets. Each subset accepts more than one country or territory and can be refined by exact reported locality. The Hawaiʻi preset requires a submitted USA origin and an explicit Hawaiian state or island locality. The pinned panel has 65 such records across five target groups. Multicountry subsets let you define a study region such as a set of European countries with explicit membership.

Set the rank to target group, family, subfamily, genus or species. The table shows which lineages are shared, unique to one subset, or unresolved, plus the total and both-site-scorable references for each side. Named-species counts and intersection sizes show whether a shared lineage contains different species. Provisional species labels stay unresolved. Subfamily coverage depends on the cohort and is absent from the pinned retained release. Where the retained BeePrime partition is available, the region view offers it separately from the original publication and expanded study collections.

Inspect one lineage to apply that filter to the map, binding-site profiles and sequence export. A resolved shared lineage can also be compared across the frozen COI alignment. Alignment-column profiles give the observed A/C/G/T denominator, consensus, base counts, and the total variation distance between the two base-frequency distributions. Gaps and ambiguous bases reduce the observed denominator. These are descriptive contrasts among the available references.

In the pinned reference, BF2 + BR2 for Diptera → Tephritidae → *Bactrocera* has 30 China and three Hawaiʻi references, all scorable at both sites, with median penalties of zero in both groups. The two groups have 11 and one named species respectively and zero shared named species. Both groups have canonical base evidence in 1,493 of 1,536 alignment columns.

## Reproducing the retained-cohort artifact

```sh
python3 scripts/build_coi_reference_geography.py --release 20261119-coi-family-inventory-qa
ATLAS_PREVIEW_COI_RELEASE=20261119-coi-family-inventory-qa Rscript tests/test_region_comparison.R
```

The builder reads the retained records, accession ledger and archived GenBank XML from the named local release. It checks the release's byte counts and SHA-256 digests and matches the exact `GBSeq_accession-version` within the ledger-designated source archive. It emits a deterministic `geography.csv.gz` and manifest in `data/coi_geography/<release>/`. The CSV retains the original source qualifiers, archive identity, digest and acquisition time. For this cohort, the builder matched all 12,860 accession versions across 168 archived XML files. Of these, 3,280 have coordinates, 2,430 have locality without coordinates, 2,697 have country only, and 4,453 have no usable origin. The artifact SHA-256 is `8ae0e1a792acf01dbe96dbf2ab0f20409de02fbdf926b3fe76811acddc7674c2`.

The Shiny loader discovers a sidecar by the active full release ID, checks the retained-records SHA-256, validates the compressed file, and verifies every accession-version and target group before joining. Releases without a verified sidecar expose unknown origins. The bundled general COI preview has no accession-level geography or exact score partition for ANML. The world map and its coastline asset are shared across both routes.

## Integration

The Connect manifest includes the tracked files under `data/coi_geography` as well as the renderer and coastline. The named local preview also needs its matching full-state release under `data/releases/COI/<release>/`. [Natural Earth land geometry](https://www.naturalearthdata.com/downloads/110m-physical-vectors/110m-land/)
