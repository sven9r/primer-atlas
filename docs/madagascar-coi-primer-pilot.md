# Madagascar regional COI primer pilot

The pilot compares three internal COI primer pairs on four Lepidoptera families represented in two BOLD collections. It tests whether primer choices differ by collection region within the sampled families. See **Compare regions → Primer pilot** in the local Atlas or the [frozen aggregate tables](../data/pinned/COI/regional-pilots/2026-11-20-madagascar-finland/).

## Evidence and sampling

The published Madagascar survey recovered micromoths from 47 families and reported that 88.4% of its barcode clusters were new to BOLD at the time. This made variation in primer-site fit a plausible pilot hypothesis. The Finnish comparison uses the Lepidoptera component of a study of COI evolution. [Madagascar survey](https://pubmed.ncbi.nlm.nih.gov/30184444/) · [COI evolution study](https://pmc.ncbi.nlm.nih.gov/articles/PMC5062346/)

The source exports contain 2,956 records from the Madagascar micromoth survey and 4,628 in the Finnish Lepidoptera collection. The Finland subset includes records labeled Finland or Åland. The original studies differ in sampling design and taxonomic scope. The pilot uses shared named families, and its estimates describe the sampled specimens. [Madagascar dataset](https://doi.org/10.5883/DS-MICROMA) · [Finnish dataset](https://doi.org/10.5883/DS-FILEPRO)

Eligible records have a named lepidopteran family, COI-5P, a documented collection coordinate, a museum ID or registered-collection sample ID with a repository, and at least 500 canonical bases. The workflow checks reported specimen IDs, BOLD Process IDs and INSDC accessions for duplicates. It screens for the documented terminal LepF1/LepR1 and LCO1490/HCO2198 protocols and retains internal assays. It selects families with at least six eligible records and three collection grid cells on both sides, then takes up to 24 references per region and family, distributing choices across 0.1° coordinate cells and allowing at most one record per BOLD BIN per cell. A sequence proxy is used when a BIN is missing. The selected cohort includes 96 Madagascar and 82 Finland references in Cosmopterigidae, Crambidae, Depressariidae and Gelechiidae.

## What the pilot measured

| Primer pair | Madagascar, both sites scorable | Finland, both sites scorable | Madagascar mean penalty | Madagascar 3′ mismatch fraction |
| --- | ---: | ---: | ---: | ---: |
| BF1 + BR1 | 59 / 96 | 82 / 82 | 56.2 | 19.8% |
| fwh2 | 60 / 96 | 82 / 82 | 63.9 | 9.4% |
| fwh2 + EPTDr2n | 96 / 96 | 81 / 82 | 86.0 | 0.0% |

The penalty and 3′ columns compare the same 59 Madagascar and 81 Finland specimens for all three assays, averaging across collection cells within each family and giving the four families equal weight. Coverage uses all selected specimens. A scorable primer site contains canonical bases throughout the window plus at least 40 observed bases on either side. Gaps and unavailable bases reduce scoreability. An observed 3′ mismatch is within the final three bases of either primer. Among the three assays, fwh2 had the lowest mean penalty for Madagascar’s Crambidae and Gelechiidae. These trade-offs give three candidates for local validation under different requirements. Differences in study design, locality coverage and unsampled families limit regional inference. [PrimerMiner scoring method](https://doi.org/10.1111/2041-210X.12687)

## Reproduction

Save the two full BOLD TSV exports as `DS-MICROMA.tsv` and `DS-FILEPRO.tsv` in the local pilot directory. Check their byte counts and SHA-256 digests against the [pilot manifest](../data/pinned/COI/regional-pilots/2026-11-20-madagascar-finland/manifest.json). The manifest records the original queries and MAFFT command. BOLD deposit metadata did not specify redistribution terms for these snapshots. The package contains aggregate outputs. Local inputs and specimen-level evidence stay in the scratch directory. [BOLD API documentation](https://portal.boldsystems.org/api)

```sh
python3 scripts/prepare_regional_coi_pilot.py tmp/madagascar-coi-pilot
Rscript scripts/score_regional_coi_pilot.R tmp/madagascar-coi-pilot
```

The scripts check exact specimen membership against the MAFFT alignment anchored to `NC_001322.1`, score the Atlas binding geometry with the pinned PrimerMiner runtime, and write the intake manifest, family inventory and scores by specimen, family and order. The next expansion can use the same checks to obtain independent Madagascar specimens and add a mainland African comparison. Replicating a region across independent studies would help assess how much of the observed contrast follows specimen origin. The workflow can then extend order by order using family coverage and primer-site availability to identify which comparisons are supported.
