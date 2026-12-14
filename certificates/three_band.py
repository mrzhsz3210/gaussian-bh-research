"""Use the earlier three-null proof with the wider two endpoints."""
from fractions import Fraction
from pathlib import Path
import sys

if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Keep assertions enabled")
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"bounds"))
    import check_six_three as check

    check.A = Fraction(49879, 6000000)
    check.B = Fraction(50134, 6000000)
    print("Six tests with three true nulls. Left h", check.A, "right h", check.B)
    check.main()
