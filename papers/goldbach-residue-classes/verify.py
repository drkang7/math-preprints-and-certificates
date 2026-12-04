"""Verify the two reflected matrix certificates and the least Goldbach bounds."""
from fractions import Fraction
from pathlib import Path
import sys
import re

sys.path.insert(0, str(Path(__file__).resolve().parent / "certificates"))
from spectral_certificate import run
from independent_audit import algebra, discrete
from reflection_bound import verify as centered_spectrum
from reflection_independent import verify as affine_spectrum
from density_audit import run as density
from reflection_audit import run as reflection
from effective_bound import finite_check, constants
from second_bound import finite as second_finite, numeric as second_constants
from third_bound import finite as third_finite, arithmetic as third_constants


def main():
    if not __debug__:
        raise SystemExit("Use Python without -O to enable all assertions.")
    base = Path(__file__).resolve().parent
    path = base / "certificates" / "reflected-matrix.json"
    certified = centered_spectrum(path)
    assert affine_spectrum(path) == certified
    macros = (base / "matrix-numbers.tex").read_text(encoding="utf-8")
    match = re.search(r"\\MatrixCap\}\{\\tfrac\{(\d+)\}\{(\d+)\}\}", macros)
    assert match and Fraction(int(match[1]), int(match[2])) == certified
    reflection()
    density()
    finite_classes, finite_ratio, case = finite_check()
    assert finite_classes == 1515 and Fraction(finite_ratio) == Fraction(27, 8)
    assert tuple(case) == (6, 0, 12)
    assert Fraction(constants()) > Fraction(9, 10)
    classes2, ratio2, case2 = second_finite()
    assert classes2 == 24505 and Fraction(ratio2) == Fraction(675, 338)
    assert tuple(case2) == (6, 0, 12)
    assert Fraction(second_constants()) > Fraction(24, 25)
    third = third_finite()
    assert third["small_q_ge_7_checked_classes"] == 392945
    assert [tuple(a) for a in third["global_order"]] == [(3,0),(4,2),(4,0),(3,1),(6,0)]
    assert Fraction(third_constants()["positive_rational_margin"]) > 0
    bound = run()
    assert bound == Fraction(37481337, 25000000) < Fraction(3, 2)
    count = discrete()
    assert count == 2205
    independent = algebra()
    assert independent < Fraction(3, 2)
    print(f"Independent finite group comparisons: {count}.")
    print(f"Second integral enclosure: {independent}.")
    print("PASS. The two matrix certificates, the global maximum, the finite group")
    print("checks, the density identities and both rational integral enclosures passed.")


if __name__ == "__main__":
    main()

