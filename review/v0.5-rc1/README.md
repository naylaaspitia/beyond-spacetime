# Boundary sensitivity of sampled null energy margins in a regularized Fuchs shell
Nayla Aspitia · Beyond Spacetime · 16 December 2026 · v0.5 candidate for open technical review

**Question.** Do the four sampled sign brackets in the [v0.4 technical note](https://github.com/naylaaspitia/beyond-spacetime/blob/main/TECHNICAL_NOTE.md) survive changes in radial alignment, pressure integration, derivatives and the numerical decision threshold?

**Result.** All four survive the checks below. Individual classifications near zero depend on the numerical threshold. These exploratory calculations use a shared NumPy/SciPy implementation. AI assisted with code, analysis and writing. Independent replication and specialist review are outstanding.

## 1. Test proposed in the public discussion

Thanks to [nootxlm](https://discuss.huggingface.co/t/193509/4) for proposing a fixed-resolution translation. We followed up on the [initial sweep](https://discuss.huggingface.co/t/193509/5) by fixing the two integration endpoints at 10⁻⁶ and 30 m. For N = 32768, interior nodes move by jh/8 for j = 0,…,8 with h = 29.999999/(N−1) m. Displacements taper linearly over four intervals at either end. The trapezoidal and pressure integrations use the displaced coordinates. The uniform smoothing kernel is retained. Physical evaluation positions stay fixed.

The diagnostic subset comprises all 149 negative and 47 unresolved historical rows selected at N = 8192 → 16384. The table reports the median of the per-row maximum minus minimum across shifts. Mixed rows have both positive and negative raw margins.

| Treatment | Median range (m⁻²) | Mixed rows of 196 |
|---|---:|---:|
| Binary density and hard pressure cutoff | 4.244 × 10⁻⁹ | 5 |
| Weight inner pressure cutoff only | 4.391 × 10⁻⁹ | 5 |
| Weight density only | 1.474 × 10⁻¹⁰ | 0 |
| Weight both | 3.153 × 10⁻¹² | 0 |

Density weighting uses the fraction of radial cell length within [10,20] m. Pressure weighting changes the inner cutoff after integration. Density also enters the pressure equation. The roughly 1346-fold reduction measures sensitivity to translation. It cannot be interpreted as a continuum accuracy gain. The five mixed rows in the first two treatments share zero-based indices 82, 153, 159, 165 and 169.

## 2. Full sample and controls

We use the regularized geometry described in v0.4. Each row fixes mass factor f, shift β, radius r in metres and polar angle θ in radians. We minimize T(k,k) over tetrad vectors k = (1,n) with unit spatial n, using T = G/(8π) in geometric units. The 3910 rows cover ten parameter settings with 391 spatial samples each. They include symmetries and are not independent observations.

With both weights, we compare N = 16384, 32768 and 65536 at offsets 0, ¼, ½ and ¾ of a cell. Three derivative paths use splines of the normalized potentials, remove the constant in A before differentiation, or interpolate the radial equations for A′ and B′ and differentiate them once. At the finest resolution the median offset ranges are respectively 6.319 × 10⁻¹², 1.479 × 10⁻¹³ and 1.185 × 10⁻¹³ m⁻². The first path showed increasing sensitivity at the last refinement. The constant test suggests a finite-precision contribution.

**New cross-check.** At zero offset we compared the grid pressure scheme with DOP853 integration from r = 20 to 10 m with p(20) = 0, unsmoothed mass M(r³−1000)/7000 and two-point Gauss averaging over occupied cell fractions. We repeated this comparison with derivatives from the profile equations.

| N | Maximum absolute pressure-path difference in NEC margin, potential splines | Same difference, profile derivatives |
|---|---:|---:|
| 32768 | 6.091 × 10⁻¹² m⁻² | 2.195 × 10⁻¹³ m⁻² |
| 65536 | 2.317 × 10⁻¹¹ m⁻² | 1.018 × 10⁻¹³ m⁻² |

The discrepancy decreases with this derivative change. Both pressure paths share smoothing, geometric reconstruction and minimization. Neither serves as an exact reference.

## 3. Sensitivity of the classifications

For consecutive margins a,b the sign is accepted if both signs match, |a| > ε and |b| > max(ε,2|b−a|). We require unanimity over 24 comparisons (three derivative paths × four offsets × two refinements) and two additional pressure-path comparisons. This is a numerical heuristic. The extra thresholds are exploratory stress tests.

| ε (m⁻²) | Positive | Negative | Unresolved | Upper negative counts by increasing f |
|---|---:|---:|---:|---|
| 10⁻¹⁰ | 3732 | 178 | 0 | 33 / 42 / 28 / 28 |
| 5 × 10⁻¹⁰ | 3730 | 178 | 2 | 33 / 42 / 28 / 28 |
| 10⁻⁹ | 3728 | 178 | 4 | 33 / 42 / 28 / 28 |
| 10⁻⁸ | 3710 | 161 | 39 | 25 / 35 / 26 / 28 |

Every lower endpoint retained 391 positive labels at every threshold. At the original floor, all previously classified signs were preserved and the 47 unresolved cases split into 18 positive and 29 negative under the modified scheme. The original results remain unchanged.

| f | Lower β | Upper β |
|---|---:|---:|
| 0.22 | 0.005674089275457522 | 0.005684980041821164 |
| 0.42 | 0.010565941818872444 | 0.010626899175519785 |
| 0.62 | 0.015284747740159362 | 0.015304243591868749 |
| 0.82 | 0.01964353646634809 | 0.019693647528762247 |

Two additional settings at f = 0.62 enter the full counts only. These finite-sample sign brackets do not certify a first or unique crossing, convergence in the continuum, exterior behavior, physical feasibility or any extra dimension. The surrogate benchmark was not rerun. The original WarpAX package was not executed.

## 4. Reproduction

Use Python and packages in environment.txt, with assertions enabled. From the extracted directory check the archive before regeneration. The fast check reads saved margins.

    sha256sum -c SHA256SUMS
    python check77.py

For a full rerun in a fresh copy, use the commands below. Outputs are overwritten. Historical inputs are points196.csv (S62, including translated sweeps) and datos60.csv (S60, with historical labels and grids). Their earlier production is outside this workflow. Scripts modify included Python function source in memory using inspect and exec. Review the scripts before execution and retain source formatting.

    export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
    python control.py
    python audit64.py
    python piece.py
    python verify64.py
    python test65.py
    python summary.py
    python pressure77.py
    python check77.py

margins.csv records the four endpoint-fixed treatments. full64.csv and results.csv include nN_j for resolution N and shift j/8. test65.csv contains offset and equation derivative variants. piece.csv and pressure77.csv contain the two pressure checks. check77.log records the expected summary. Five regenerated files matched the earlier local copies byte for byte in this environment (margins, full64, piece, results and test65). Other numerical environments can affect near-zero values.

## Questions for reviewers

1. Does the density/pressure comparison adequately separate radial sampling from pressure integration effects?
2. Can an independent implementation reproduce the five mixed rows and the two near-zero cases at r = 12.125 m?
3. Which continuous reference or error estimator would you trust for the regularized profiles?

Model context: [Fuchs et al.](https://arxiv.org/abs/2405.02709), [Le, WarpAX](https://arxiv.org/abs/2602.18023), [upstream code](https://github.com/anindex/warpax/tree/v1.6.1). See input/LICENSE, input/DATA_LICENSE.md and input/THIRD_PARTY_NOTICE for attribution and scope.

[Download the reproduction package](Beyond_Spacetime_v05_RC1.zip)

SHA-256 `23a067a1ffbf804339fce9a1a8900dcebfa64bd0743e6ee984e8bf94f5d32663`
