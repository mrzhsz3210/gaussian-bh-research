"""Verify the signed manifest with the Python standard library, without running the payload."""
import argparse
import hashlib
import subprocess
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


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--openssl", default="openssl")
    parser.add_argument("--cafile", type=Path, help="trusted CA bundle for optional RFC 3161 checks")
    args = parser.parse_args()
    files = check(ROOT)
    for collection in ("research", "review", "supplement", "advances", "bounds", "pairs", "certificates", "continuation"):
        sub = ROOT / collection
        if (sub / "SHA256SUMS.txt") not in files or not check(sub).issubset(files):
            raise ValueError(collection)
    records = [
        ("record/input-commitments.json", "record/input-commitments"),
        ("record/v1.0.0/SHA256SUMS.txt", "record/v1.0.0/public-files"),
        ("record/supplement-input.json", "record/supplement-input"),
        ("record/v1.1.0/SHA256SUMS.txt", "record/v1.1.0/public-files"),
        ("record/v1.2.0/SHA256SUMS.txt", "record/v1.2.0/public-files"),
        ("record/v1.3.0/SHA256SUMS.txt", "record/v1.3.0/public-files"),
        ("record/dawn-input.json", "record/dawn-input"),
        ("record/v1.4.0/SHA256SUMS.txt", "record/v1.4.0/public-files"),
        ("SHA256SUMS.txt", "record/public-files"),
    ]
    if args.cafile:
        for data, key in records:
            issuer = "sectigo" if key == "record/public-files" else "digicert"
            token = ROOT / (key + "." + issuer + ".tsr")
            for flag, name in [("-data", data), ("-queryfile", key+".tsq")]:
                subprocess.run([args.openssl, "ts", "-verify", flag, str(ROOT / name),
                                "-in", str(token), "-CAfile", str(args.cafile)], check=True)
        print("PASS nine RFC 3161 responses, each checked against the data and query.")
    else:
        print("File hashes checked. Add --cafile and use OpenSSL to verify timestamp signatures.")
    print("Unlisted local files and the underlying mathematics are outside this check.")


if __name__ == "__main__":
    main()
