# Primer Atlas release QA · 19 November 2026

The candidate starts from checkpoint `38d527d0feeb`. The checks below describe
the independent release QA worktree before the repair packages were combined.

## Combined local preview

Run the integrated app with a named local full-state COI release to test family
scores and coverage against the same retained records. Place the checked release
under `data/releases/COI/20261119-coi-family-inventory-qa/`, then run from the
integrated checkout.

```sh
ATLAS_PREVIEW_COI_RELEASE=20261119-coi-family-inventory-qa Rscript scripts/run_app.R
```

The optional setting reads only the named local manifest. The app requires its
identity and full reference evidence to validate before startup. Its status
identifies the pinned preview and its published pointers stay separate. The
family fit and family inventory identify their own taxonomy provenance.

The combined CI matrix passed 66 R scripts and 136 Python tests. The
regenerated manifest contains 2,398 files (55.8 MiB), including both
Evidence adapters. A local Chromium run at 390 px placed the first COI
assay at 432 px and exercised keyboard selection and stage changes.

Leray 313 → Diptera → Culicidae produced 342 both-site-scorable records
out of 344 and a median PrimerMiner penalty of 39.44 in both Fit and
its CSV. The family inventory is dated separately because current NCBI
assignments and historical scoring taxonomy can differ. The same order
showed 143 families with zero retained assignments in the inventory.

The default fungal Evidence view exported two chosen accessions, in
order, for ITS1 + ITS2 on snapshot `v3-c6fa87f256e1`. The FASTA slice
matched the selected alignment columns 7989–9573, and all ten file
checksums passed. The PDF and SVG label alignment columns and reference
bp separately. Custom COI scoring against the growing panel can still
be slow. The bundled orientation
prompt and explicit reverse-complement acceptance passed in Chromium.

## Deployable bundle

The regenerated Connect manifest lists 2,392 tracked files and 58,441,950
bytes (55.7 MiB). Every file matched its manifest checksum. Regeneration
produced byte-identical output from a clean checkout and again after adding
an ignored MAFFT build log. The previous manifest included 23 local MAFFT
logs. The generator now takes its paths from Git, and the regression check
compares both the complete path list and every checksum. In a scratch
checkout the gate rejected a modified `app.R` and passed once its source
bytes were restored.

All 62 R scripts in the CI matrix passed from a clean checkout without
the ignored reference panels or source caches. The matrix includes the
guided COI test and a checkout-only fixture for the expanded-alignment
boundary. The other updates align assertions with the Plant ITS registry
and starter template and with the empty COI map. The separate
BeePrime publication replay passed against the original locally archived
study inputs. Re-scoring covered all 67,352 centroids and the rebuilt
Hymenoptera scores, bee family/subfamily/genus summaries and empirical table
matched the five tracked files byte-for-byte. [Regression commands and source requirements](../CONTRIBUTING.md)

Python regression discovery includes a byte-for-byte replay of the five
Plant ITS starter files from the frozen XML. The builder now fixes the
gzip header across Python versions, keeping the frozen archive, derived
table and manifest bytes stable. All 127 Python tests passed with Python
3.9 and 3.11. The individual replay also passed with Python 3.13.

## Clean application smoke

Shiny ran at `127.0.0.1:18791` from a temporary copy of only the files
listed in the manifest, with the local R libraries supplied separately.
Chromium exercised guided comparison, BirT, custom COI, Plant ITS, the
PR2 18S route, fungal version switching and downloads. Checks against the
full Shiny server exercised navigation and download callbacks using the
same isolated files.

| Route | Verified result |
| --- | --- |
| Guided COI | Default map drew 20 assays. BF2 + BR2 and ANML populated Compare on `NC_001322.1` with inclusive/internal lengths of 461/421 and 229/181 bp. The server and guide checks exercised evidence, citations and the ZIP. |
| Custom COI | The orientation prompt kept the entered reverse oligo in place. Applying the proposed reverse complement explicitly added the pair and mapped 195 bp including primers and 149 bp between sites. |
| Bird 12S | The route contained six assays. BirT mapped to 310 bp including primers and 268 bp between sites on the `NC_001323.1` coordinate example. The evidence ZIP contained the BirT assay, both oligos and citations. |
| Plant ITS | The 1,100 bp `X52320.1` slice from `plant-starter-v1` showed the ITS regions. The recommended pair drew at 345/303 bp. The evidence ZIP, results and primer CSVs, HTML table, SVG and FASTA were generated from the selected template. |
| PR2 18S | The About the Atlas route opened a visible map on the PR2-primer 2.1.1 coordinate example `FU970071` with four mapped defaults and all 123 documented combinations in the browser. |
| Fungal history | All three pinned manifests and snapshots loaded by checksum. V1 contains one template (`FN812768.2`), while V2 and V3 contain 21 each. V1 and V3 library CSVs contained one and 21 rows with the corresponding snapshot IDs. |
| Catalog | Metadata CSV and BibTeX downloads contained 126 rows and 189 citations. |

## Reference context

| Context | COI | Fungal ITS |
| --- | --- | --- |
| Bundled | Release `2026-08-14`. Coordinates use `NC_001322.1`. The legacy centroid preview has 1,431 templates. | Bundled marker release `2026-08-14` uses `FN812768.2`. The pinned sequence history contains `v1-9e958f105c46`, `v2-2b629f0f2fe8` and `v3-c6fa87f256e1`. |
| Hosted, read on 19 November | Release `36864394345-COI` supplies scores for 11,116 references. Custom placement uses the separate 1,431-template preview because this release has no frozen full alignments or growing-reference state. | Release `41308963598-ITS_FUNGAL` supplies geometry and primer-source tables. The app uses the pinned sequence history because the hosted release carries no sequence snapshots. |
| Hosted transport unavailable | The reader marks the bundled release as stale and uses its 1,431-template preview. | The reader marks the pinned history as stale and reports “Hosted release unavailable.” |

The default Python urllib client received HTTP 403 with Cloudflare error
1010. Curl with the same user agent reproduced the result. Curl's own user
agent, a browser user agent and the app's httr2 client reached both public
pointers. Anonymous download verified the COI overview, geometry and growth
QA artifacts and both fungal summary artifacts against their manifest byte
counts and SHA-256 hashes. The table comes from the clean checkout so the
ignored local full COI panel cannot affect the result.

A local HTTP 403 fixture verified the app's refresh output. It reported
that the latest pointer could not be read and retained the current COI
reference. The fungal history stayed available with the bundled IDs.
Exact full-reference COI aligned FASTA downloads require a verified
full-state cohort.

## Scheduled COI build

The 1 November release ran against `main` at `648dd55f` on Ubuntu 26.04.1
with MAFFT 7.525 and VSEARCH 2.30.4. All 23 alignment attempts reported
MAFFT failure. The builder still exited successfully and the following
scoring step rejected the Acari FASTA because it found no record header.
COI promotion steps were skipped. The fungal job succeeded. The archived
COI QA artifact contains the bundled pointer and no MAFFT stderr, so the
initial MAFFT failure remains undiagnosed. [Scheduled run](https://github.com/sven9r/primer-atlas/actions/runs/41308963598) · [COI job](https://github.com/sven9r/primer-atlas/actions/runs/41308963598/job/124855146769) · [Tracking issue](https://github.com/sven9r/primer-atlas/issues/26)

A clean one-group replay used one frozen Acari template and a MAFFT shim
that reported a version, wrote to stderr and exited 42 during alignment.
The main builder returned success, left a zero-byte final FASTA and passed
it to the scorer, which reproduced the no-header error. The candidate
builder returned a failure, kept stderr and exit status in the group log
and left no final FASTA. The native MAFFT run completed alignment and
scoring with two alignment records over 1,536 columns and an input identity
sidecar. The clean-worker retention test failed at MAFFT on Ubuntu 26.04.1
before the branch toolchain pin. It passed on Ubuntu 24.04.5 with MAFFT
7.505 and VSEARCH 2.27.0. [Before the toolchain pin](https://github.com/sven9r/primer-atlas/actions/runs/41244403551/job/124664718749) · [Pinned-runner reference tests](https://github.com/sven9r/primer-atlas/actions/runs/41279613619/job/124768658796)

## Integration and hosting

- Regenerate the manifest after combining the repair packages. Rerun the
  R matrix, Python discovery and checksum gate. Smoke the combined bundle
  with both bundled and hosted settings. Recheck the Guide and map
  selections, COI family evidence and denominators, fungal history and raw
  coordinates, and alignment or publication downloads on the same selected
  reference.
- The public Connect endpoint returned the existing 2026.10.02 Shiny
  app. Both Pages files in this candidate now link directly to that
  endpoint. The public Pages copy updates through its workflow for
  `main`. [Public Atlas](https://01a0cdbb-4448-22b4-500c-b5329e3b1904.share.connect.posit.cloud/) · [Documentation workflow](https://github.com/sven9r/primer-atlas/actions/workflows/pages.yml)
- PR #22, at public head `9a312c8` when checked, was open and blocked on a
  required approving review. Its existing checks passed for that head.
  A reviewed merge and Connect publication remain external release steps.
  [PR #22](https://github.com/sven9r/primer-atlas/pull/22)
- The immutable full-state stage manifest for `38151290190-1-COI` was
  readable and lists 13,150 retained records across 22 groups. A fresh
  hosted COI run still needs to restore that stage and pass the monthly
  build and read-back gates. [Staging and activation details](../DEPLOYMENT.md)
