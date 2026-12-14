"""Check the exact local upload set and anonymously read back immutable objects."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import subprocess
from urllib.parse import urlsplit


def fetch(url):
    return subprocess.check_output(["curl", "-fsS", "--retry", "3", "--retry-delay",
                                    "2", "--max-time", "120", url])


def check(mode):
    marker, version = os.environ["MARKER_ID"], os.environ["RELEASE_ID"]
    base = os.environ["ATLAS_DATA_BASE_URL"].rstrip("/")
    parsed = urlsplit(base)
    if (parsed.scheme != "https" or not parsed.hostname or parsed.username is not None
            or parsed.query or parsed.fragment):
        raise ValueError("Release needs an anonymous public HTTPS base")
    directory = Path("data/releases") / marker / version
    prefix = f"{base}/releases/{marker}/{version}/"
    path = directory / "manifest.json"
    data = path.read_bytes()
    manifest = json.loads(data)
    if (manifest["marker_id"], manifest["release_version"]) != (marker, version):
        raise ValueError("Manifest identity differs from requested release")
    if mode == "public" and fetch(prefix + "manifest.json") != data:
        raise ValueError("Public immutable manifest checksum differs")
    expected = {path}
    if not manifest["artifacts"]:
        raise ValueError("Empty immutable release")
    for name, entry in manifest["artifacts"].items():
        local = Path(entry["local_path"])
        relative = local.relative_to(directory)
        if ".." in relative.parts or entry["url"] != prefix + relative.as_posix():
            raise ValueError(f"Artifact outside immutable release: {name}")
        expected.add(local)
        payload = fetch(entry["url"]) if mode == "public" else local.read_bytes()
        if len(payload) != entry["bytes"] or hashlib.sha256(payload).hexdigest() != entry["sha256"]:
            raise ValueError(f"{mode} artifact size or checksum differs: {name}")
    if mode == "local":
        for candidate in directory.rglob("*"):
            if candidate.is_symlink() or (candidate.is_file() and candidate not in expected):
                raise ValueError(f"Unexpected release file: {candidate}")
    print(f"{mode} release checked {version}, {len(expected) - 1} files")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=["local", "public"])
    check(parser.parse_args().mode)
