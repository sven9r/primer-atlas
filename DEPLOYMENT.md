# Deployment

## Posit Connect Cloud

The December bundle contains separate November specimen metadata and family
aggregates under `data/pinned/COI/`. Keep `ATLAS_PREVIEW_COI_RELEASE` unset
on the hosted service. Publishing the app requires no change to the R2
pointer. Verify the current comparison downloads, the dated specimen map
and the Madagascar spider family filter after publication. The hosted
marker release can have different membership and alignment availability.

Connect this public GitHub repository in Connect Cloud and deploy `app.R` from
`main`. In the [Connect Cloud runtime](https://docs.posit.co/connect-cloud/user/platform/system.html#default-environment-variables)
(`R_CONFIG_ACTIVE=connect_cloud`), the app reads the [public COI pointer](https://pub-f0382349aff94e77a952e7d562ded123.r2.dev/releases/COI/latest.json)
by default. A configured `ATLAS_MANIFEST_BASE_URL` still takes precedence.
Use a URL ending in `/releases` for an alternative source, or set it to an
empty string to keep the bundle offline. Local launches without that variable
use the bundled reference. The COI default leaves the fungal data source alone.
Runtime writes are caches only and may disappear when a worker stops.
The app checks this hosted pointer when a session opens, every ten minutes,
and through **Check for COI updates**. It verifies a complete candidate before
swapping that session's reference; a failed check preserves the current cohort.
After a new deployment, open **Sources & methods → Reference updates and
application status** and compare the reported version with the public pointer.
Use **Check for COI updates** and check the timestamp. A heatmap CSV should
report the same version in every row. Count each group once per pair when
checking the denominator. The older hosted overview has preview alignments
only. The separate November metadata inventory does not supply these scores.
The Connect bundle includes the unchanged pinned PrimerMiner evaluator and
tables, so custom COI scoring does not require the installed build-only package.

From the repository root, regenerate and verify the Connect manifest after
changing deployed files. Add new deployment files to Git before generating it.

```bash
Rscript scripts/write_connect_manifest.R
Rscript tests/test_bundle_size.R
```

The check compares the tracked deployment file list and every file checksum.

## Cloudflare R2

Create a bucket and public custom-domain or `r2.dev` read URL. Add GitHub secrets
`R2_ACCOUNT_ID`, `R2_BUCKET`, `R2_ACCESS_KEY_ID`, and `R2_SECRET_ACCESS_KEY`, plus
repository variable `ATLAS_DATA_BASE_URL`. The monthly workflow uploads a staged
immutable release and replaces the small marker `latest.json` only after gates
pass.

Confirm that the five names exist without printing their values:

```bash
gh secret list --app actions
gh variable list
```

After configuration, start a controlled release and follow it to completion:

```bash
gh workflow run monthly-release.yml -f marker=all -f promote=false
gh run watch
```

Do not close a release-failure issue until both marker jobs pass, their
`latest.json` pointers resolve from the public base URL, and the application can
load the promoted manifests. The workflow has an early configuration gate so a
missing secret or variable is reported before the reference builds consume
runner time.

The schedule runs both markers on the first day of each month at 06:00 UTC.
Manual dispatch defaults to ITS_FUNGAL; select `COI` or `all` explicitly when
testing the growing COI panel. Each marker's publisher is serialized. COI
promotion also checks the currently hosted latest panel for exact retained
sequence/header hashes and scientific source archives before replacing its
pointer. A failed or stale current-pointer read prevents promotion.

The legacy public COI release lacks recoverable full raw state. Its first
activation must therefore start from an explicitly verified full-state staging
release, after the app implementation is reviewed and merged. Use
`coi_previous_release_id` to select that immutable release and `promote=true`
to build, validate, host and activate its next append-only version. Ordinary
scheduled runs then restore the complete state selected by `latest.json`.
The latest verified full-state stage on October 11 is
`38151290190-1-COI`: 13,150 retained / 12,267 verified records, minimum 105
per group. Two consecutive cloud builds and a same-session clean-bundle app
refresh passed. After the required approving review and merge, the controlled
first activation can use:

```bash
gh workflow run monthly-release.yml --ref main -f marker=COI -f promote=true -f coi_previous_release_id=38151290190-1-COI
```

This builds a further append-only version and changes public latest only after
all gates and anonymous artifact checks pass. Until activation, manual/latest
checks in the staged local preview retain its valid cohort because the older
public pointer has no complete growing-reference state.
See the dated [COI validation record](docs/2026-10-11-coi-growth.md) for actual
staging release identities and proof limits. The temporary frozen seed is only
for controlled recovery tests; it is not the recurring storage backend.

## GitHub Pages

Set Pages source to GitHub Actions. The documentation workflow publishes `docs/`.
The Launch Atlas links on `docs/index.html` and `docs/status.html` point to the
existing [Posit Connect Cloud service](https://01a0cdbb-4448-22b4-500c-b5329e3b1904.share.connect.posit.cloud/).
