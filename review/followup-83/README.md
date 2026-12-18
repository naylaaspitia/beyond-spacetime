# Beyond Spacetime · Follow-up to the RC1 data check
Nayla Aspitia · 18 December 2026 · Exploratory numerical results, AI-assisted

Thanks to [nootxlm](https://discuss.huggingface.co/t/193509/8) for checking the saved data and suggesting a comparison of the margin with the observed spread. This supplement keeps [RC1](https://github.com/naylaaspitia/beyond-spacetime/tree/main/review/v0.5-rc1) intact.

## How far is the interval from zero?

For a nonzero range [L,H], report max(0,L,−H)/(H−L) alongside the sign rule. Across the 40 weighted variants in RC1 the lowest ratio is 14.3454. Rows 3639 and 3643 are mirror positions of one case. Both have L ≈ 3.5706 × 10⁻¹⁰ and H ≈ 3.8195 × 10⁻¹⁰ m⁻². At ε = 5 × 10⁻¹⁰ m⁻² both are unresolved despite positive values throughout. The ratio is descriptive and does not bound common bias.

## Three checks

1. At f = 0.82, β = 0.019693647528762247, r = 12.125 m and angular offset 0.025 rad from the equator, the original binary sampling produced both signs over 11 resolutions. The weighted scheme stayed positive. Radial calculations used 60 decimal digits, with a 35-digit check at four resolutions. Geometry and minimization remained double precision.
2. We integrated the pressure with exact shell boundaries, represented four box smoothings by continuous convolution and derived the potential derivatives from the radial equations. The reference margin at that location was +3.729 × 10⁻¹⁰ m⁻². Moving 0.001 rad toward the equator gave −1.963 × 10⁻⁹ m⁻². Across the 3910 saved rows, 188 reference values fell outside the initial 14-run ranges. All lay inside the expanded 40-run ranges. This is an internal comparison with shared geometry and minimization.
3. We added 9750 positions per endpoint and 4096 scrambled Sobol positions per lower endpoint. No negative margins appeared in 55,384 additional lower-endpoint evaluations. All four upper endpoints retained negative witnesses (1370 of 39,000 evaluations in total). These are parameter-position combinations, with adaptive sampling and symmetry. No global minimum or continuum bound is certified.

## Reproduce

Download the ZIP in this folder and extract it. From Review83 run python check.py with Python 3.12, numpy 2.3.5, scipy 1.17.0 and pandas 2.2.3. Expected output is in check.txt. The ratio is calculated from S82/limites40.csv. To reconstruct those limits, extract the original RC1 Revision77 folder alongside S82 and run rangos.py inside S82. The 40 margins per row come from results.csv (12 nN_j columns), test65.csv (24), piece.csv (2) and pressure77.csv (2).

For full regeneration, use a fresh copy with OPENBLAS_NUM_THREADS=1. In each listed directory run the Python scripts in order.

- S81 — radial.py, vecinos.py, verificar.py. angular79.csv is an earlier comparison input. Only the radial calculation is regenerated here.
- S82 — continuo.py, rangos.py. muestra.csv and comparacion.csv are fixed inputs.
- S83 — barrido.py, control.py, verificar.py. contraste.csv is the archived S82 reference. Grid file indices follow resumen.csv, alternating lower and upper endpoints. Sobol indices follow increasing mass factor.

The model, conventions, original code links and scope are documented in RC1. Licenses and attribution are included in each folder. An independent calculation of curvature and the null-direction minimum at the two angular offsets would be particularly useful.

[Supplementary archive](Beyond_Spacetime_followup_83.zip)

SHA-256 `1eae9ebae5aec0ffb9a000d3d62666535e6348b962e1d6182d345a8e95ed190f`
