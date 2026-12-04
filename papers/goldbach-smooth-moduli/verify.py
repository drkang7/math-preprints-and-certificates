"""Replay all four arithmetic certificates for the smooth divisor bands."""
from pathlib import Path
import runpy
import sys

def main():
    if not __debug__:
        raise SystemExit("Run Python without -O to enable all assertions.")
    certificates = Path(__file__).resolve().parent / "certificates"
    for name in ("calibration.py","distribution.py","buchstab_cells.py","buchstab_right.py"):
        print("Running", name, flush=True)
        runpy.run_path(str(certificates / name), run_name="__main__")
    print("PASS. Endpoint conventions, exact log signs and independent response intervals.")

if __name__ == "__main__":
    main()
