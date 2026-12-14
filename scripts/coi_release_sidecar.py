"""Package or independently reproduce the geography of a staged COI release."""
import argparse
import json
import tempfile
from pathlib import Path

from build_coi_reference_geography import build, sha256


def sidecar(path, version, base, stage=False):
    release = json.loads(path.read_bytes())
    directory = Path("data/releases/COI") / version
    if path.parent != directory or release["release_version"] != version:
        raise ValueError("Wrong COI release directory or version")
    artifacts = release["artifacts"]
    state = release["coi_retained_state"]
    for key, entry in state["artifacts"].items():
        if artifacts["coi_state_" + key] != entry:
            raise ValueError(f"Retained artifact differs from public descriptor: {key}")
    if not release.get("coi_family_inventory_required") or (
        release["coi_family_inventory"]["panel_run_manifest_sha256"]
        != state["artifacts"]["panel_run_manifest"]["sha256"]
    ):
        raise ValueError("Family inventory does not match the retained panel")
    prefix = f"{base.rstrip('/')}/releases/COI/{version}/"
    for key, entry in artifacts.items():
        local = Path(entry["local_path"])
        relative = local.relative_to(directory)
        if ".." in relative.parts or entry["url"] != prefix + relative.as_posix():
            raise ValueError(f"Artifact outside current release: {key}")

    folder = directory / "coi_geography"
    if stage:
        folder.mkdir(exist_ok=False)
    with tempfile.TemporaryDirectory() as scratch:
        output = folder if stage else Path(scratch)
        proof = build(Path.cwd(), version, manifest_path=path, output=output)
        for key, filename in (("coi_geography_manifest", "manifest.json"),
                              ("coi_geography", "geography.csv.gz")):
            target = folder / filename
            data = (output / filename).read_bytes()
            entry = dict(local_path=str(target), url=prefix + "coi_geography/" + filename,
                         bytes=len(data), sha256=sha256(data))
            if key == "coi_geography":
                entry["rows"] = proof["geography"]["rows"]
            if stage:
                artifacts[key] = entry
            elif artifacts.get(key) != entry or target.read_bytes() != data:
                raise ValueError(f"COI sidecar differs from retained inputs: {filename}")
    if stage:
        path.write_text(json.dumps(release, indent=2, allow_nan=False) + "\n")
    print(f"COI geography {version}: {proof['geography']['rows']} rows, "
          f"{proof['source_archive_count']} source archives")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=["stage", "verify"])
    parser.add_argument("manifest", type=Path)
    parser.add_argument("version")
    parser.add_argument("base")
    args = parser.parse_args()
    sidecar(args.manifest, args.version, args.base, args.action == "stage")
