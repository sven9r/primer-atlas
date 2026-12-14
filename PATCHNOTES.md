# Primer Atlas patchnotes

This is the human-readable change record. Entries are newest first and use the
same `id` as their counterparts in `patchnotes.json`. A patchnote distinguishes
repository changes from external deployment actions so that prepared code is
not mistaken for a completed release.

## 2026-12-14 — Map downloads and dated coverage views

**ID** `2026-12-14-map-downloads-coverage`

**Status** Application bundle. Data release pointers remain unchanged.

- Export the current map and comparison as editable SVG, CSV or printable
  HTML. Export the heatmap, mixer and fungal atlas from their graphics.
- Distinguish the saved session report, incomplete reference records and
  reported experimental outcomes. Preserve both BeePrime source totals.
- Include a dated specimen map, aquatic inventory and family review using
  verified public metadata. The [guide](docs/coverage-and-exports.md)
  documents coverage, provenance and limitations.

## 2026-12-14 — Combined local preview

**ID** `2026-12-14-combined-local-preview`

**Status** Local preview.

- Bring together the map, COI mismatch heatmap, temperature search, regional
  lineage comparisons, pilot and standalone fungal alignment downloads.
- Open the PR2 catalog from the 18S shortcut. Restore the fungal Detailed map
  and show the SVG and HTML table export directly below the combination in
  Evidence. Identify when COI alignment downloads are unavailable.
- Separate the fixed regional pilot from live filters, verify its summaries
  and guard empty reference tables and downloads.
- Add the [offline coverage report](scripts/report_coi_coverage.py) and
  retain MAFFT logs with monthly QA evidence.

## 2026-11-20 — Madagascar regional primer pilot

**ID** `2026-11-20-madagascar-regional-pilot`

**Status** Local preview.

Compare three COI assays across four matched Lepidoptera families from Madagascar and Finland. The Primer pilot tab reports binding-site availability and compares mismatch scores on specimens scorable for every assay. [Pilot methods](docs/madagascar-coi-primer-pilot.md)

## 2026-11-04 — Primer comparison and fit in one workspace

**ID:** `2026-11-04-inline-primer-comparison`

**Status:** Local preview.

- Restore the published COI map as the default for that marker. Compare all
  selected assays on one ruler with both length measurements, citation links
  and click-to-pin details.
- Put the chart above the catalog and metrics. Keep length, sort and pair
  selection beside the map on desktop and under Filters in narrow views.
- Guide the same investigation through Overview, Compare and Evidence. Carry
  selected COI assays or fungal primer combinations into the next stage.
- Show selected products on a shared reference ruler in Compare, with product
  length and bases between primer sites beside each pair.
- Fold out measurements and linked sources beside both main maps and in
  Compare. Label BR5 with its published B and ArR5 oligos.
- Select or reverse-complement an oligo on the annotated map, then compare up
  to 25 combinations in one table. Open the detailed fungal map when needed.
- Distinguish raw coordinate-template length from counts across the evaluation
  cohort. Filter by length, including the 452–500 bp Illumina band, and retain
  every requested combination in the evidence package.
- Show fit and source records for the selected pair in Evidence. Put the
  published reference panels in the top-level Taxonomic fit tab, with their
  methods, versions and denominators.
- Default fungal rDNA to a bounded ITS window, use the existing corrected ITS2
  orientation, and offer a 25-combination example that spans all three
  platform length tiers on the default coordinate template.

## 2026-10-31 — Shared marker exploration and taxonomic fit

**ID:** `2026-10-31-shared-explorer-animal-fit`

**Status:** Implemented and verified locally; public release awaits the required
review, merge and deployment.

- Open directly on the primer map as the first navigation tab. Put the welcome
  page under More → About the Atlas, and place reference/search settings below
  the overview in a closed panel. Keep combinations and fit after the map.
- Avoid building hidden fungal candidate maps during the initial view. Rank
  fungal reference templates from validated summaries while preserving the same
  site checks, counts and selected reference; build detailed rows on demand.
- Guard initial browser width measurement until Shiny is ready and correct
  detail-handoff handler signatures so fresh map loads have no startup errors.
- Keep empty template and catalog states valid during organism/marker
  transitions so a group change cannot close the session before its marker
  loads, and custom candidates remain usable for markers without a catalog.
- Standardize the product name as Primer Atlas across app, citation, landing
  page, README, contributor notice and global bibliography download. Marker
  names and scientific sequence identities retain their original scope.
- Pin scientific test and monthly-release workers to Ubuntu 24.04, matching
  the previously validated MAFFT/VSEARCH environment. The rolling latest image
  moved to Ubuntu 26.04 and the unchanged retention fixture failed at MAFFT.
  Alignment failures now retain the executable, version, status and stderr.
- Check map control identities and ordering from parsed R declarations, so
  source spacing does not cause a false layout regression. Run the complete
  regression suite in parallel groups while retaining the required `test` gate.

- Put organism and marker selection above a shared individual-primer overview,
  Mix & match builder, detailed amplicon map and taxonomic fit page. Fish can
  select 12S, COI, 18S and 28S; animal groups expose complementary 18S/28S.
- Combine up to five forward and five reverse catalog/custom components;
  retain every requested combination, explicit reverse-complement candidates,
  raw coordinates, substitution/3′ evidence, length filters and source scope.
- Add 32 source-backed animal primer components and 24 accession-versioned
  animal/fish starter templates. Preserve partial/predicted flags and separately
  freeze NCBI taxonomy for these records and the existing COI coordinate reference.
- Group the actual selected template results by hierarchy with exact,
  substitution, partial, ambiguous and missing states, exact denominators,
  accession drill-down and optional user-labelled taxonomy metadata.
- Preserve full COI scores, broad UNITE evidence, frozen fungal versions and
  advanced alignments. Separate new source-bounded fungal SSU/LSU intervals
  from the whole rDNA reference and withhold unsupported historical anchors.
- Export cited standalone SVG, a formatted HTML paper table, a checksummed
  evidence ZIP, full result/primer/taxonomy CSV and exact template FASTA. Narrow maps retain the full coordinate range and both ends.

The new panels are mapping examples, not representative coverage surveys or
new monthly animal-marker releases. The public deployment sequence and
scientific scope are recorded in
[the implementation record](docs/2026-10-31-explorer-and-deployment.md).

## 2026-10-11 — Fungal combinations, platforms, and versions

- Follow-up: connect the combination list and comparison selection to the actual
  frozen fungal alignment, with shared alignment coordinates, per-template
  product spans, nucleotide inspection, and an export of raw and aligned sites.

**ID:** `2026-10-11-fungal-combinations-versions`

**Status:** Implemented and tested locally. Immutable R2 staging succeeded;
public app deployment awaits protected-main review and merge.

- Replace the eight-pair fungal view with 20 starter examples, a searchable full
  candidate list, pairing matrix, and comparison of up to five combinations.
- Use distinct Illumina, PacBio, and Nanopore colors, editable project ceilings,
  per-template length eligibility, and ranges crossing tiers. Class and phylum
  filters recalculate the actual reference denominator.
- Preserve the original V1 and add a 21-template NCBI panel in V2. Freeze the
  catalog, raw sequences, full alignment, taxonomy, sites, products, source
  responses, and code provenance together, with SHA-256 checksums.
- Restore full retained panel and version history on clean workers; publish
  immutable releases only after anonymous public read-back checks.
- Refresh the app and project landing page with neutral surfaces, compact
  workspace titles, clearer controls, and responsive layouts.
- Withhold fuzzy or repeated gene-feature boundaries. Nine individual landmarks
  remain trustworthy; all templates have unresolved full gene architecture.
  Exact primer-site products remain candidate evidence, not PCR validation.

Staging run `38138046767` published release `38138046767-1-ITS_FUNGAL`,
including V1, V2, and fresh-worker V3 (`v3-024e37f16b66`). All 60 artifacts
passed anonymous public SHA-256 read-back checks. The app loader independently
read and verified all three hosted snapshots. V3 retains the same 21 sequences
and 884 pairs while freezing the runner's refreshed source/alignment provenance.
The existing public latest pointer remains `36864394345-ITS_FUNGAL`.
[PR #22](https://github.com/sven9r/primer-atlas/pull/22) contains the app changes.

## 2026-10-02 — BeePrime publication or expanded alignment

**ID:** `2026-10-02-beeprime-alignment-choice`

**Status:** Implemented and tested locally; not yet published.

- Add a shared BeePrime selector for the original publication alignment or a
  growing bee-only alignment. The choice changes scores, denominators,
  lineage/region summaries, and sequence downloads.
- Retain the exact 590 publication accessions. New rows enter the expanded
  panel only when their NCBI lineage is within Anthophila; general primers
  continue to use their own broad reference.
- Publish checksummed scores, alignment, added-sequence FASTA, geography, and
  taxonomy-audit artifacts in the release manifest. Preserve the previous
  expanded panel between releases and stop on missing or corrupt state.
- Local build used 299 Hymenoptera records, identified 30 bees, and produced a
  620-record/801-column panel. Release validation and the choice-routing test
  passed. Public deployment and cross-month clean-runner retention remain
  outstanding.

## 2026-10-02 — Growing references and family evaluation clarified

**ID:** `2026-10-02-growing-family-reference-contract`

**Status:** Required scope recorded locally; pipeline and app implementation
remain incomplete. No new app publication is claimed by this entry.

- Make monthly retained-sequence growth and family evaluation across every
  supported order the next required scientific milestone.
- Retain and extend the bee panel for BeePrime only; general arthropod
  primers use their broad arthropod reference.
- Require a separate aquatic arthropod option with matching primer use,
  ecology-supported reference membership and freshwater/marine refinement.
- Require regional comparisons from the same accession-level scores within
  order/family, with missing taxonomy/geography and scorable denominators.
- Record the audited gaps: missing retained FASTA restoration, stale alignment
  reuse, missing full-panel family taxonomy, study-restricted family views,
  and geography acquisition tied to the fixed study panel.
- Add `docs/growing-reference-contract.md` with explicit completion gates and
  move this work from optional expansion into P0 in PROJECT_STATUS.md.

## 2026-10-02 — Primer Atlas version 2026.10.02

**ID:** `2026-10-02-primer-atlas-version`

**Status:** Published and verified on Posit from main commit `648dd55`.

- Prepare the persistent marker selectors, source-backed organism/diet records,
  grouped publications, and metadata download from the September local work.
- Fix empty-filter recovery and preserve manual deselections when sorting.
- Retain PR2 reported amplicon lengths and all study-specific dietary records
  in the 126-pair, 46-column CSV.
- Add the map-details test to CI and verify new catalog file checksums in the
  Connect bundle. Research pilot outputs are excluded from that bundle.
- Update the remaining scientific backlog and correct the old COI-blocked
  status: October monthly run 36864394345 passed both marker promotions.
- PR #20 and merged-main CI passed all 16 tests and the bundle gate. Public
  marker returns, dietary filters, empty-filter recovery, and the actual
  126-row/46-column download were verified after Posit publication.

Current verification and publication details:
[`docs/2026-10-02-release.md`](docs/2026-10-02-release.md).

## 2026-09-24 — Primer map selection and evidence metadata

**ID:** `2026-09-24-primer-map-use-tags`

**Status:** Local work completed and uncommitted; no deployment.

- Kept primer controls mounted across marker switches and checked the
  Fungi-to-Arthropods return in the local app.
- Added source-backed organism and dietary-use records. The Arthropods view
  selects 20 scoped COI pairs; Dietary metabarcoding narrows it to four
  published-use pairs.
- Added a growing mapped-pair metadata CSV download, grouped public evidence
  sources, and removed the laboratory intake sheet from the public source list.
- Corrected the Jusino et al. 2019 DOI and distinguished published dietary use
  from a tested variant, an exploratory hybrid, and blood-meal barcoding.

## 2026-09-23 — Local range, sequence, and navigation work

**ID:** `2026-09-23-local-research-navigation`

**Status:** Local work completed and uncommitted; no release or deployment.

- Added 11 study regions, four source records, an evidence schema, and range
  decision rules. The taxon-region evidence table has zero reviewed rows.
- Recorded a bounded BOLD Crambidae feasibility snapshot: 805 unique records
  (283 Hawaiʻi, 522 Madagascar), with 220 and 517 preliminary sequence-QC
  passes. The regional COI scheduled automation is paused and did not run;
  local audit files exist independently of that job.
- Completed a local 48-accession fungal ITS scoring pilot across eight phyla.
  ITS3 is scorable in 48 records; ITS4 and four documented ITS2 pairs in four
  records each. Accession-level outputs are Git ignored.
- Added a local Start here navigation prototype and verified its routes and
  existing COI/ITS views. Review of reference-fit wording is still needed.

The exact files, counts, scientific limits, overlap, and next actions are in
[`docs/2026-09-23-day-end-status.md`](docs/2026-09-23-day-end-status.md).

## 2026-09-23 — Connect Cloud readxl dependency repair

**ID:** `2026-09-23-connect-readxl-runtime-repair`

**Status:** Published and verified at
https://01a0cdbb-4448-22b4-500c-b5329e3b1904.share.connect.posit.cloud/.

- The next Connect Cloud build reached `readxl` but could not install it because
  its `cellranger` dependency was absent from the app manifest.
- `readxl` is used only by monthly data-build scripts. The Connect manifest
  generator now removes it from the Shiny runtime while the release workflow
  continues to use the project lockfile.
- The bundle regression check now requires the app's runtime packages and
  rejects build-only `readxl` and `PrimerMiner` dependencies.
- After merge `42165ea`, the public Shiny app loaded without signing in. The
  COI map populated with documented primer combinations, and the public URL
  returned the `Primer Atlas` page title.
- Interactive scoring of a new custom COI pair still requires `PrimerMiner`
  and is unavailable in this cloud deployment; the documented primer map and
  precomputed evidence load.

## 2026-09-23 — Connect Cloud runtime dependency separation

**ID:** `2026-09-23-connect-runtime-dependency-separation`

**Status:** Superseded by the `readxl` runtime repair above. This intermediate
manifest still failed to publish.

- The source-coordinate repair did not resolve Connect Cloud's refusal to
  install `PrimerMiner` from GitHub.
- `PrimerMiner` is not needed to start or browse the Atlas: its published
  evidence is precomputed. It is now excluded from the cloud runtime manifest,
  along with its build-only source folder.
- The monthly build workflow installs the vendored package explicitly before
  operations that require custom-primer scoring or new data generation.
- The regenerated Connect manifest has 88 standard dependencies, 111 files,
  and a 11.5 MB bundle; it no longer contains `PrimerMiner`.

## 2026-09-23 — Connect Cloud deployment manifest repair

**ID:** `2026-09-23-connect-manifest-primerminer`

**Status:** Superseded by the runtime dependency repairs above. This
intermediate manifest did not publish.

- Diagnosed the Connect Cloud dependency failure: its generated `manifest.json`
  named the vendored `PrimerMiner` package but omitted the GitHub repository
  URL, commit, and `vendor/PrimerMiner` subdirectory required to download it.
- Updated the manifest generator to preserve those source coordinates, then
  regenerated `manifest.json` (165 deployable files; 13 MB).
- Confirmed the app starts locally after the manifest repair.

## 2026-09-15 — COI retry dependency repair

**ID:** `2026-09-15-coi-xml2-retry`

**Status:** ITS_FUNGAL is promoted and public. COI completed its reference
build, then stopped before release validation because its final taxonomy import
requires `xml2`, which was not installed on the clean GitHub runner.

- [Run 35005218773](https://github.com/sven9r/primer-atlas/actions/runs/35005218773)
  proved the R2 configuration and publication path: ITS_FUNGAL built, passed
  its hard gates, and atomically promoted its public `latest.json` pointer.
- COI completed the expanded reference, alignment, geography, and scoring
  stages, then failed only at `scripts/fetch_gurten2026_bee_taxonomy.R` with
  `there is no package called 'xml2'`.
- `scripts/install_primerminer.R` now installs `xml2` explicitly with the
  other marker-build dependencies. The affected taxonomy script was executed
  locally against its cached inputs successfully.
- The workflow now also removes CR/LF characters before its early COI R2 state
  read, so the append-only ledger can be recovered correctly on the retry.

COI has not been promoted; its previous public pointer remains unchanged. The
next controlled retry must pass COI validation and public-artifact checks before
the first production release is declared complete.

## 2026-09-15 — First live R2 release attempt

**ID:** `2026-09-15-r2-credential-normalization`

**Status:** Live configuration reached the R2 publisher; promotion is still
pending a retry with line-ending-safe credential handling.

- Created the public `primer-atlas` Cloudflare R2 bucket and configured its
  public base URL as the GitHub `ATLAS_DATA_BASE_URL` variable.
- Configured the four required GitHub Actions secret names and dispatched
  [monthly release run 35003502393](https://github.com/sven9r/primer-atlas/actions/runs/35003502393).
- Both matrix jobs passed the release-configuration preflight. ITS_FUNGAL also
  built and passed its hard release gates, proving that the repository and R2
  configuration are connected.
- R2 publication failed before any pointer promotion because a browser-copied
  S3 access key included a line ending, making AWS Signature V4 generate an
  invalid HTTP Authorization header.
- `scripts/publish_r2.sh` now strips CR/LF characters from the R2 account,
  bucket, access-key, and secret-key inputs before invoking the S3 client. This
  makes GitHub-secret copy/paste line endings harmless on the next controlled
  retry.

No marker release is claimed as promoted until the retried jobs pass and both
public `latest.json` pointers resolve.

## 2026-09-14 — Collaboration foundation

**ID:** `2026-09-14-collaboration-foundation`

**Status:** Integrated and active; collaborator invitations await GitHub
usernames.

- Expanded `CONTRIBUTING.md` with local setup, contribution workflow, complete
  test commands, scientific evidence requirements, and review expectations.
- Added a code of conduct, default review ownership, and a pull-request evidence
  checklist.
- Added structured bug and reference-panel proposal forms alongside the existing
  primer-proposal form.
- Added an issue-form router directing early scientific ideas to GitHub
  Discussions.
- Added contributor entry points to the README and corrected stale project-status
  language now that the ITS navigator is on `main`.

The files were merged through
[pull request 4](https://github.com/sven9r/primer-atlas/pull/4). GitHub
Discussions, a public description, the Pages homepage, eight scientific topics,
and nine workflow labels are active. `main` now requires an up-to-date green
`test` check, a pull request, one approval, code-owner review, and resolved
conversations; force-push and deletion are disabled. Administrator enforcement
remains off until a second trusted maintainer exists, avoiding an owner lockout.

The test workflow now runs branch work through the pull-request event and direct
`main` updates through the push event. This removes the duplicate full-suite
runs previously triggered by every branch push plus its pull request.

## 2026-09-14 — Recovery branch separated, pushed, and verified

**ID:** `2026-09-14-recovery-branch-verified`

**Status:** Integrated and verified on `main`; external R2 configuration and a
successful marker release remain outstanding.

The previous working-tree changes were separated into two reviewable commits on
`codex/release-recovery`:

- `c77b648` — primer-first ITS navigator and its regression coverage.
- `6901b36` — monthly-release recovery, dependency lock, deployment guidance,
  project status, and patchnotes.

The branch was pushed to GitHub. The resulting
[Test atlas run 34912008403](https://github.com/sven9r/primer-atlas/actions/runs/34912008403)
restored the project environment on a clean Ubuntu runner and passed the full
regression suite and deployable-bundle-size gate in 4 minutes 58 seconds. This
provides remote confirmation that the updated `renv.lock`, including `readxl`
1.5.0, is usable by CI.

[Pull request 3](https://github.com/sven9r/primer-atlas/pull/3) was then merged
into `main` as `764f83d`. The post-merge
[Test atlas run 34912852240](https://github.com/sven9r/primer-atlas/actions/runs/34912852240)
again restored the clean environment and passed the full regression and bundle
checks in 4 minutes 45 seconds.

No monthly marker release was dispatched because GitHub still has none of the
four required R2 secrets or the `ATLAS_DATA_BASE_URL` variable. Running it in
that state would intentionally fail the new preflight and open more failure
issues without testing publication.

## 2026-09-01 — First monthly-release incident and recovery preparation

**ID:** `2026-09-01-monthly-release-recovery`

**Status:** Partially resolved; repository fixes are prepared, external R2
configuration and a successful rerun remain outstanding.

The first scheduled **Monthly marker release** run
([run 33502385055](https://github.com/sven9r/primer-atlas/actions/runs/33502385055))
failed in both matrix jobs for independent reasons:

- **COI:** the build reached `scripts/fetch_gurten2026_bee_taxonomy.R` and
  stopped because `readxl` was used by the build scripts but absent from
  `renv.lock`. A globally installed local copy had masked the incomplete
  project environment.
- **ITS_FUNGAL:** the marker artifacts built and passed the release gates, but
  R2 publication stopped because `R2_ACCOUNT_ID` was empty. Repository
  inspection confirmed that none of the four required Actions secrets or the
  `ATLAS_DATA_BASE_URL` repository variable had been configured.

No marker was promoted to R2. The workflow retained its safety property: it did
not update a `latest.json` pointer after either failure. QA artifacts were
uploaded, and the workflow opened
[issue 1](https://github.com/sven9r/primer-atlas/issues/1) for ITS_FUNGAL and
[issue 2](https://github.com/sven9r/primer-atlas/issues/2) for COI.

### Repository changes prepared

- Recorded `readxl` 1.5.0 in `renv.lock` so clean CI environments install the
  dependency used by the expanded COI reference build.
- Added an early workflow preflight that reports missing release-configuration
  names before installing tools or building marker references.
- Expanded `DEPLOYMENT.md` with configuration checks, a controlled manual rerun,
  and post-release acceptance criteria.
- Added this human-readable patchnote, the synchronized `patchnotes.json`, and
  `PROJECT_STATUS.md`.

### Still required outside the repository

1. Create or select the Cloudflare R2 bucket and its public read URL.
2. Add GitHub Actions secrets `R2_ACCOUNT_ID`, `R2_BUCKET`,
   `R2_ACCESS_KEY_ID`, and `R2_SECRET_ACCESS_KEY`.
3. Add repository variable `ATLAS_DATA_BASE_URL`.
4. Commit and push the recovery changes, manually run the monthly workflow, and
   verify both public `latest.json` pointers and application loading.
5. Close issues 1 and 2 only after that end-to-end verification succeeds.

### Verification completed locally

- Confirmed that both expanded-reference scripts declare `readxl`.
- Confirmed that `renv.lock` now contains `readxl` 1.5.0.
- Parsed `patchnotes.json` and the monthly workflow successfully.
- Ran the complete regression loop from `.github/workflows/test.yml`; all 15
  test scripts passed in the current working tree.
- Ran `git diff --check` successfully.
- Confirmed that the human and machine patchnotes describe the same incident
  and remaining external actions.

This patchnote does not claim that R2 has been configured, that the workflow has
been rerun, or that a production marker release has completed.
