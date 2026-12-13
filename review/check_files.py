"""Read the packaged SHA-256 list and check the files with the standard library."""

from hashlib import sha256
from pathlib import Path

here = Path(__file__).resolve().parent


def check():
    seen = set()
    for row in (here / "SHA256SUMS.txt").read_text(encoding="utf8").splitlines():
        digest, relative = row.split("  ", 1)
        p = (here / relative).resolve()
        if here not in p.parents or p in seen or not p.is_file():
            raise ValueError(relative)
        if sha256(p.read_bytes()).hexdigest() != digest:
            raise ValueError("SHA-256 mismatch in " + relative)
        seen.add(p)
    if not seen:
        raise ValueError("empty list")
    print("PASS", len(seen), "files checked. The list excludes the checksum file itself.")


if __name__ == "__main__":
    check()
