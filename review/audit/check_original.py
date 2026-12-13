"""Read-only integrity check for the reviewed archive. Does not unpack or run input."""

import hashlib
import sys
from pathlib import Path
from zipfile import ZipFile

EXPECTED = "4d53b4b45930a1da64c6a3d7255931e2d09f58fc070a64ea07cc74180bf2f8b9"


def digest(b):
    return hashlib.sha256(b).hexdigest()


def run(path):
    if digest(Path(path).read_bytes()) != EXPECTED:
        raise ValueError(
            "This is not the reviewed archive. Check its version before comparing the logs."
        )
    with ZipFile(path) as z:
        assert_set = set()
        for line in z.read("BH4/SHA256SUMS.txt").decode("utf-8-sig").splitlines():
            h, f = line.split(maxsplit=1)
            member = "BH4/" + f
            if member in assert_set or digest(z.read(member)) != h:
                raise ValueError(f)
            assert_set.add(member)
        if len(z.namelist()) != 54 or set(z.namelist()) != assert_set | {"BH4/SHA256SUMS.txt"}:
            raise ValueError("manifest")
        print("PASS ZIP SHA-256", EXPECTED)
        print("PASS", len(assert_set), "digests checked, plus the manifest.")
        print("Attached v1 PDF", digest(z.read("BH4/sources/2611.19589.pdf")))


if __name__ == "__main__":
    run(sys.argv[1])
