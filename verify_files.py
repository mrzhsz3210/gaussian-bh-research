"""Verify the signed manifest with the Python standard library, without running the payload."""
import hashlib
from pathlib import Path
import re

ROOT = Path(__file__).resolve().parent


def check(folder):
    prefix = folder.resolve()
    paths = set()
    for line in (prefix / "SHA256SUMS.txt").read_text(encoding="utf8").splitlines():
        match = re.fullmatch(r"([0-9a-f]{64})  (.+)", line)
        if not match:
            raise ValueError("Malformed manifest entry")
        expected, name = match.groups()
        path = (prefix / name).resolve()
        if prefix not in path.parents or path in paths or not path.is_file():
            raise ValueError("Unsafe, absent or duplicated entry: " + name)
        if hashlib.sha256(path.read_bytes()).hexdigest() != expected:
            raise ValueError("SHA-256 mismatch: " + name)
        paths.add(path)
    if not paths:
        raise ValueError("Empty manifest")
    print("PASS", folder.name, len(paths), "listed files")
    return paths


if __name__ == "__main__":
    main = check(ROOT)
    for collection in ("research", "review"):
        sub = ROOT / collection
        if (sub / "SHA256SUMS.txt") not in main or not check(sub).issubset(main):
            raise ValueError(collection)
    print("File contents checked. Verify the RFC 3161 responses separately as described in record/README.md.")
