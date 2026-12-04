"""Reproduce the exact certificates for Sign changes and sharp mean-square exponents."""
from fractions import Fraction
from pathlib import Path
import runpy
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent / "certificates"))
from check_identities import check
from fourth_transfer import check as check_transfer
from observation_certificate import check as check_observations
from zero_certificate import RAD, T, zero_check


def main():
    if not __debug__:
        raise SystemExit("Run the verifier without -O to enable the certificate assertions.")
    check()
    check_transfer()
    for filename in ("polynomial_transfer.py", "quadratic_arcs.py", "quadratic_rank.py", "higher_moments.py"):
        runpy.run_path(str(Path(__file__).resolve().parent/"certificates"/filename), run_name="__main__")
    check_observations()
    zero_check()
    assert Fraction(29, 6)**2 + (T + RAD)**2 < 225
    assert Fraction(1, 2) < Fraction(5, 7)**2
    bound = Fraction(1, 2) / (Fraction(283, 20)*15*Fraction(12, 7)*Fraction(4, 5))
    assert bound > Fraction(1, 600)
    assert 2*Fraction(29, 16)*bound > Fraction(1, 170)
    print("The certified signed mean limsup exceeds 1/600 for each sign.")
    print("The corresponding pointwise limsup exceeds 1/170 for each sign.")
    print("PASS. All exact checks completed.")


if __name__ == "__main__":
    main()

