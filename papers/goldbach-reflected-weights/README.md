# Reflected prime weights in a Goldbach divisor sum

[main.pdf](main.pdf) contains the seven-page English manuscript. It proves a sharp subquadratic versus quadratic moment threshold for a class of reflection-odd perturbations. The proposed pointwise bound for the ordinary weight \(\log p\) remains open.

Run the exact finite examples and independent arithmetic attacks with Python 3 from any directory.

    python -B path/to/pointwise-next/verify.py

The program uses only the standard library. It checks the literal divisor sums at three specified inputs, exact cancellations with one perturbed argument, 3,675 small signed perturbations and the odd-character identity in 36 cyclic examples. The analytic arguments for all even integers are in pointwise.tex and gauges.tex. The complete run is recorded in verification.txt. The quantifiers and independent proof checks are in audits/cold.md, and the language review is in audits/tone-before.md and audits/tone-after.md.

To rebuild the AMS paper using a populated Tectonic cache, run

    tectonic --only-cached --keep-logs main.tex
