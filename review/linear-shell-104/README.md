# Where does the first null-energy zero occur?

**Cite version 1.1** — Aspitia, N. (2026). *Where does the first null-energy zero occur?* [Zenodo, DOI 10.5281/zenodo.25419889](https://doi.org/10.5281/zenodo.25419889). The deposit contains the revised PDF with its AI disclosure, the verification script and the counterexample data. The PDF below is the earlier review draft.

Nayla Aspitia · Beyond Spacetime · 19 December 2026 · AI-assisted review draft

[Read the three-page research note (PDF)](Beyond_Spacetime_Review.pdf)

As the shift amplitude increases, where does the minimum normalized null-energy contraction first reach zero across a spherical shell? A comparison at a single radius can give a different answer from the whole-shell calculation.

The note gives a sufficient condition for an equatorial first zero in a linearized model, a weighted bound, and a positive density with a central dip that reverses the ordering. The result assumes spatial stresses are second order. It does not establish a finite-field theorem or a physically supported shell.

## Reproduce the arithmetic

Run `python3 verify.py` in a clean directory with Python 3. The standard-library script checks the rational bounds and writes `counterexample.csv` with 10,001 samples. The grid illustrates the counterexample. The analytic argument is on page 3.

## Review requested

Please check the stress assumption at the smoothed boundaries, the weighted comparison on page 2, and any earlier results on these two radial maxima. [Discuss the project](https://discuss.huggingface.co/t/193509).

This draft has not been peer reviewed. The earlier numerical checks in the discussion concern a different calculation.
