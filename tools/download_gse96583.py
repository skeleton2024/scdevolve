"""Download and verify the frozen public GSE96583 inputs with the standard library."""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import tarfile
import urllib.request
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
TASK_PATH = ROOT / "configs" / "task_gse96583_cd14_ifnb.json"


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def verify(path: Path, record: dict[str, object]) -> bool:
    return (
        path.is_file()
        and path.stat().st_size == record["bytes"]
        and sha256(path) == record["sha256"]
    )


def download(record: dict[str, object]) -> Path:
    path = ROOT / str(record["path"])
    if verify(path, record):
        print(f"verified existing: {path.relative_to(ROOT)}")
        return path
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_name(f"{path.name}.part")
    request = urllib.request.Request(
        str(record["source_url"]),
        headers={"User-Agent": "scDEvolve/0.1 reproducible-data-fetch"},
    )
    print(f"downloading: {record['source_url']}")
    with urllib.request.urlopen(request, timeout=120) as response, temporary.open("wb") as output:
        while block := response.read(1024 * 1024):
            output.write(block)
    if not verify(temporary, record):
        raise RuntimeError(f"downloaded bytes or SHA-256 do not match: {path.name}")
    os.replace(temporary, path)
    print(f"verified download: {path.relative_to(ROOT)}")
    return path


def extract_member(archive: Path, record: dict[str, object]) -> Path:
    path = ROOT / str(record["path"])
    if verify(path, record):
        print(f"verified existing: {path.relative_to(ROOT)}")
        return path
    member_name = str(record["source_url"]).split("#", maxsplit=1)[1]
    if Path(member_name).name != member_name:
        raise RuntimeError(f"unsafe archive member name: {member_name}")
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_name(f"{path.name}.part")
    with tarfile.open(archive, mode="r:") as handle:
        member = handle.getmember(member_name)
        source = handle.extractfile(member)
        if source is None:
            raise RuntimeError(f"archive member is not a regular file: {member_name}")
        with source, temporary.open("wb") as output:
            while block := source.read(1024 * 1024):
                output.write(block)
    if not verify(temporary, record):
        raise RuntimeError(f"extracted bytes or SHA-256 do not match: {member_name}")
    os.replace(temporary, path)
    print(f"verified extraction: {path.relative_to(ROOT)}")
    return path


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--verify-only",
        action="store_true",
        help="verify local inputs without downloading or extracting",
    )
    args = parser.parse_args()
    task = json.loads(TASK_PATH.read_text(encoding="utf-8"))
    records = [task["dataset"], *task["companion_datasets"]]
    if args.verify_only:
        failed = [str(item["path"]) for item in records if not verify(ROOT / item["path"], item)]
        if failed:
            raise SystemExit("missing or mismatched frozen inputs: " + ", ".join(failed))
        print(f"verified {len(records)} frozen input files")
        return

    archive = download(task["dataset"])
    for record in task["companion_datasets"]:
        if "#" in str(record["source_url"]):
            extract_member(archive, record)
        else:
            download(record)
    print(f"ready: {len(records)} frozen input files")


if __name__ == "__main__":
    main()
