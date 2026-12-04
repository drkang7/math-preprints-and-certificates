#!/usr/bin/env python3
"""Replay the finite proofs using only the Python standard library."""
import sys
from checks import fibers, funsearch, geometry, independent_templates, line_equations, multiple_anchors, radius, reflections, shears
from checks import free_labels, shifted_templates, trimmed_sections


def main():
    if not __debug__:
        raise SystemExit("Run with assertions enabled, using python verify.py.")
    if sys.version_info < (3, 10):
        raise SystemExit("Python 3.10 or newer is required.")
    geometry.main()
    radius.main()
    multiple_anchors.main()
    reflections.main()
    line_equations.main()
    funsearch.main()
    independent_templates.main()
    shifted_templates.main()
    free_labels.main()
    trimmed_sections.main()
    context = fibers.main()
    shears.main(context)
    print("All exact cap-rigidity checks passed.", flush=True)


if __name__ == "__main__":
    main()
