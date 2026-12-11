# Cross-checking a reduced tensor surrogate for local null-energy-condition crossings in a regularized Fuchs shell

**Beyond Spacetime — open computational learning project**  
Nayla Aspitia · Independent researcher · Córdoba, Argentina  
ORCID: https://orcid.org/0009-0003-5212-1154  
11 December 2026 · English technical review note, adapted from Spanish manuscript v0.4

**Status:** Exploratory, AI-assisted work in progress. Not peer-reviewed; not a journal submission or an externally validated scientific result. The project lead is learning the relevant physics and cannot independently verify all of the derivations yet. Critical feedback and reproduction are invited. No claim of novelty, a physical propulsion device, a new law, or a proof of energy-condition compliance is made.

## Abstract
We examine a quadratic-in-shift stress-energy tensor surrogate, interpolated in nominal mass, for a regularized Fuchs shell. Four held-out mass factors yield local sign changes within exploratory ±2% prediction windows at a fixed equatorial point. Spatial refinement shows that the sampled minimum crosses at smaller shifts. A separate NumPy/SciPy implementation of the same discretization reproduces 42 historical WarpAX scalar NEC margins, with maximum absolute difference 1.714e-13 m⁻². At 4096 radial nodes, the maximum relative local root error of the tensor surrogate is 0.04203%, versus 0.07514% for direct PCHIP interpolation of roots. Three of four cases favor the tensor surrogate, but the direct interpolator is much faster at query time. At 16384 radial nodes, four sampled spatial crossing intervals pass a heuristic sign-stability check; one falls outside its local prediction window and another overlaps only partially. The findings concern numerical agreement and approximation limits in one prescribed construction, not physical feasibility or continuum certification.

## 1. Scope and prior work
Fuchs et al. (2024) proposed a positive-mass shell combined with a shift distribution and identified momentum flux as a limiting factor [1]. Observer-robust energy-condition diagnostics and matrix inequality methods are discussed by Le [2]. Procaccia [3, preprint] reports a critical shift near 0.0304 and an equatorial limiting region around 12.4 m for a different numerical reconstruction with a 100000-point radial table and different pressure treatment. Those thresholds are not directly comparable with ours. Related independent explorations exist [5,6]. We do not claim priority for the directional diagnostic, equatorial region or flux dominance. We examine a specific reduced surrogate and its numerical performance. Related boundary concerns are discussed by Le [4].

## 2. Method
### 2.1 Geometry and numerical convention
WarpAX v1.6.1 `fuchs_default` [8] with R1=10 m, R2=20 m, Rb=1 m, moving-average kernel and nominal Schwarzschild parameter 6.668692 f m. The code shows that Rb is a compatibility argument, not a control of the regularized sigmoid. Here f is a nominal mass parameter, not an independently measured ADM mass; β is the prescribed shift parameter, not a measured physical speed. Geometric units G=c=1; metric signature (−,+,+,+). N denotes radial profile resolution, distinct from spatial sample count. The stress tensor is inferred from a prescribed metric, not a demonstrated material source.

### 2.2 Null energy condition (NEC)
In an orthonormal Eulerian tetrad E, H=EᵀTE, η=diag(−1,1,1,1), k=(1,n), ||n||₂=1. The NEC requires T(k,k)≥0 for every null direction. Define F(n)=H00+2H0i n_i+Hij n_i n_j and m(H)=min F over the unit sphere. A negative value in one direction is a witness for the evaluated tensor. In exact arithmetic, 2λ_min(H+λη)≤m(H), since kᵀηk=0 and ||k||²=2. The historical implementation optimizes this lower bound on λ∈[−4,4] after normalization; explicit directions and numerical refinement give an upper bound. Floating-point bounds are not certified interval arithmetic. Classify as positive if the lower bound exceeds τ=1e-10 m⁻², negative if the upper bound is less than −τ, otherwise unresolved. For successive resolutions, demand matching signs and a fine margin exceeding max(τ, 2Δ), with Δ the maximum change in the bounds. This is a heuristic, not a rigorous error estimate.

### 2.3 Surrogate and prediction protocol
With b0=0.01, set H0(f)=H(f,0), L(f)=[H(f,b0)−H(f,−b0)]/(2b0), Q(f)=[H(f,b0)+H(f,−b0)−2H(f,0)]/(2b0²). The approximation is Hhat=H0+βL+β²Q. These are finite differences, not exact derivatives; the parity separation is algebraically exact at fixed β, but quadratic truncation is not. Interpolate components with PCHIP [7]. Calibration masses: f=0.10,0.30,0.50,0.70,1.00; held-out interior masses: f=0.22,0.42,0.62,0.82. Historical predictions use Brent roots of the midpoint of lower and upper bounds, not exact minima. The prediction JSON was frozen within the notebook and checked against its SHA-256 before evaluating the held-out cases. This is not external preregistration. Under continuity, opposite signs bracket at least one crossing, not necessarily the first or unique crossing.

For the same tetrad convention, |m(H)−m(Hhat)|≤2||H−Hhat||₂ by the Rayleigh inequality on k. The available interval checks do not establish a certified tensor error in the continuum.

### 2.4 Separate implementation
The alternative NumPy/SciPy code reproduces the WarpAX discretization without importing WarpAX or JAX. Upstream files `fuchs_construction.py` and `_tov_scan.py` at v1.6.1 were consulted; exact blob identifiers are in `entorno_s46.json`. The radial grid runs from 1e-6 to 30 m. Nominal density is 3M/[4π(R2³−R1³)] in the shell, M=6.668692 f/2 m. Integrate m′=4πr²ρ by trapezoids and p′=−(ρ+p)(m+4πr³p)/[r(r−2m)] inward by RK4 with zero boundary pressure, midpoint averages and a nonnegative pressure floor. Set p=0 inside R1 prior to smoothing. Four moving-average passes with fractional edge weights and reflection padding use physical spans √12×0.6 m and √12×0.6/1.72 m. Recompute mass, b=−½log(1−2m/r), a′=(m+4πr³p)/[r(r−2m)] and a(30)=½log(1−2m(30)/30). Interpolate a,b with not-a-knot cubic splines.

In stationary Cartesian coordinates, r=||x||, g00=−exp(2a), g01=g10=−βS(r), g02=g03=0, γij=δij+[exp(2b)−1]xi xj/r². For 10<r<20, S= sigmoid[10(1/(r−20)+1/(r−10))]; use the smooth endpoint extensions. Derivatives follow from radial chain/product rules and spline derivatives. Compute Christoffel symbols, Ricci tensor and T=(Ric−gR/2)/(8π) with NumPy contractions. The separate minimizer diagonalizes the spatial block P of H and solves the secular equation for (P+μI)n=−b, ||n||=1, P+μI positive semidefinite, handling the singular case. These conditions imply F(v)−F(n)=(v−n)ᵀ(P+μI)(v−n)≥0 for any unit v. The new implementation covers the nominal shell only; it does not reconstruct external/internal joining regions.

Axial symmetry about x and stationarity justify examining one meridional section, not treating its finite samples as continuous coverage.

### 2.5 Benchmark and mesh
Both interpolation methods use the same five calibration masses and four held-out cases, and the same numerical minimizer for direct reference roots at r=12 m, θ=π/2, N=4096. The scalar baseline interpolates the five roots directly. Repeated timing uses precalculated profiles; it excludes profile generation and JAX compilation. Retrospective, not blind. The spatial check uses 391 points in the original union grid, 10 parameter configurations and N=4096,8192,16384 (11730 evaluations). The separate code uses a fine margin exceeding max(1e-10,2|m_fine−m_coarse|), matching signs and a coarse margin above tolerance. No formal discretization bound is inferred.

## 3. Results
### 3.1 A failed simple proportionality hypothesis
A common proportionality f_c=K|β| with K in [40.625,43.75] was inferred from three preliminary brackets at β=0.005,0.01,0.02. At β=0.0075 and 0.015 both endpoints of predicted mass intervals were positive, and observed brackets [0.28125,0.287109375] and [0.5859375,0.59765625] were outside the predicted intervals. The associated K ranges [37.5,38.28125] and [39.0625,39.84375] are disjoint. A common K is incompatible with these selected crossings; uniqueness and other crossings are not ruled out.

### 3.2 Parity and pressure terms
The tested minimum is symmetric under reversal of β at the examined positions. The odd momentum-flux term dominates the decrease, while even pressure corrections can change the sign near a crossing. At f=0.591796875, β=0.015, N=8192, the contraction at the mobile-case null direction without the even correction is +8.4153e-7 m⁻², versus −2.8157e-7 with it. The even correction is −1.1231e-6. This is a frame-dependent algebraic decomposition, not an intervention. The ADM lapse α²=exp(2a)+β²S²γxx (inverse spatial metric component) illustrates why a linear mixed metric component does not make the full tetrad tensor exactly quadratic.

### 3.3 Local benchmark
| f | Direct root (N=4096) | Tensor surrogate | Scalar PCHIP | Tensor error (%) | Scalar error (%) |
|---|---:|---:|---:|---:|---:|
| .22 | .005805968911 | .005808408743 | .005808215088 | +.04202283 | +.03868738 |
| .42 | .010836800220 | .010836863430 | .010837527350 | +.00058327 | +.00670981 |
| .62 | .015597795080 | .015596681380 | .015603909430 | −.00714012 | +.03920012 |
| .82 | .020049783250 | .020044424970 | .020034719470 | −.02672486 | −.07513187 |

Maximum absolute relative errors: 0.04202283% versus 0.07513187% (44.07% reduction for the tensor approach in these four cases). Mean absolute errors: 0.01911777% versus 0.03993229% (52.12% reduction). Three cases favor the tensor surrogate. The reference-root changes at N=8192 are about −0.04148% to −0.04546%, comparable to the surrogate error; this limits the interpretation. The historical PCHIP-versus-linear comparison reduced the maximum observed difference of upper NEC bounds by 61.21%, not the exact minimum error.

Retrospective separation of errors: quadratic truncation at the same held-out mass gives relative root errors +0.003232%, −0.000935%, −0.008533%, −0.020186%; the additional interpolation shifts are +0.038791%, +0.001518%, +0.001392%, −0.006539%. These sum to the signed tensor errors, not a rigorous uncertainty budget.

Median calibration time with precalculated profiles: scalar 17.342 ms, tensor 7.610 ms; four-root query: scalar 0.003310 ms, tensor 2.012867 ms. The direct scalar method is much faster for threshold queries. No universal computational speedup is demonstrated.

### 3.4 Spatial transfer
| f | Original local prediction | Refined crossing bracket (N=8192/16384) | Relation to original ±2% window |
|---|---:|---|---|
| .22 | .005808409 | [.005674089,.005684980] | outside |
| .42 | .010836863 | [.010565942,.010626899] | partial overlap |
| .62 | .015596681 | [.015284748,.015304244] | inside |
| .82 | .020044425 | [.019643536,.019693648] | inside |

All four fine lower endpoints have 391 positive stable samples. Upper endpoints have 28,33,23,23 negative stable witnesses respectively. Fine minima (lower,upper), m⁻²: (1.953306e-8,−2.756309e-8); (2.036592e-7,−7.014182e-8); (2.346489e-8,−6.785814e-8); (1.527527e-7,−9.363249e-8). The sampled minima lie near r=12.1625–12.175 m and θ=π/2. The .62 bracket was unresolved at N=4096/8192 (21 unresolved lower-endpoint samples), but the higher resolution passes the stated heuristic; the earlier result is preserved. These are finite-grid crossing brackets, not a certified first crossing, statistical confidence intervals or continuum guarantees. No exterior guarantee is established.

### 3.5 Cross-checks
A prior audit tested the historical minimizer on 300 symmetric synthetic matrices (240 random,60 structured, seed 20261211). No incompatibilities were found at normalized tolerance 1e-8; residuals of order floating-point rounding preclude exact certificates. The second curvature chain was checked against Minkowski, Schwarzschild and de Sitter FLRW, with maximum T discrepancies of 8.283e-14,1.880e-13,9.731e-14 m⁻² using a 0.01 m five-point finite-difference step. On a shell test point, independent derivative routes agree closely but rounding worsens at small steps. A numerical axial rotation control shows maximum differences of 7.98e-17 for g, 1.29e-20 m⁻² for T and 3.81e-21 m⁻² for the minimum.

The 42 available historical scalar margins (16 calibration/control,20 held-out,6 spatial extrema) agree with the second implementation within 1.714e-13 m⁻², below the 1e-10 tolerance. All four historical predictions agree within 3e-11 in β. Historical full tensor matrices were not recovered; component-by-component agreement has **not** been established. Both implementations share the construction and discretization.

## 4. Limitations and review questions
Four test masses, within the calibration range, are insufficient for generalization. The reference itself changes with discretization; spatial sampling misses points; sign stability is heuristic; no rigorously bounded continuum error, conservation property of the surrogate, dynamical stability, other energy conditions, material realizability or physical propulsion is established. The outer shell joining/smoothing problem is not resolved. Earlier exterior residuals shrank with refinement but are not certified to be artifacts. The original historical transitive environment is incomplete. The benchmark is retrospective, not external blind validation. Prior work limits any novelty claim. A separate implementation and AI-assisted audit are not independent human review.

**Requested criticism:** Are the metric derivatives and tetrad conventions correct? Does the secular minimizer handle singular/near-singular cases correctly? Is the scalar cross-check meaningful given shared discretization? Are there earlier surrogate benchmarks we missed? Would a component-level comparison or a controlled rerun against WarpAX be a better next test? Please distinguish computational bugs from physics/model limitations.

## 5. Reproducibility, contributions and disclosure
See README for the preserved notebooks, source code, generated numerical outputs, environment and commands. The notebook-level prediction hash is retained. Original private Drive references and unnecessary notebook metadata are not included in this public-review preparation. No data are claimed to be experimentally measured. The project lead initiated the investigation, supplied questions, ran notebooks and guided its scope; final scientific understanding and contributions need human review. ChatGPT (OpenAI) was used extensively for literature synthesis, hypotheses, mathematical methods, code generation, analysis, internal audit and writing/translation; it is not an author. Human scientific approval is not yet complete. The source code attribution and license are given in LICENSE and THIRD_PARTY_NOTICE; own text/data are offered under CC BY 4.0 to the extent rights exist. This technical note is an English adaptation, not a line-by-line translation of the Spanish manuscript.

## References
1. Fuchs et al. (2024), *Constant velocity physical warp drive solution*, Classical and Quantum Gravity 41, 095013. https://doi.org/10.1088/1361-6382/ad26aa
2. Le, A. T. (2026), *Observer-robust energy condition verification for warp drive spacetimes*, arXiv:2602.18023v6. https://arxiv.org/html/2602.18023v6
3. Procaccia, F. (2026), *Convex Projections and Dual Certificates for Energy-Condition Violations in Warp-Metric Stress Tensors*, SSRN 7677298 (preprint, peer review not verified). https://ssrn.com/abstract=7677298
4. Le, A. T. (2026), *On the boundary cost of source-consistent warp shells*, arXiv:2605.25417v1 (historical version). https://arxiv.org/html/2605.25417v1
5. Sheppard, B., Fuchs Shell — Classical Matter-Shell Realization (independent web exploration; peer review not verified). https://alcubierre.briansheppard.com/fuchs-shell.html
6. cnog2023, Warp-shell-check, Findings §9 (independent repository; peer review not verified). https://github.com/cnog2023/warp-shell-check/wiki/Findings
7. Fritsch, F. N. and Butland, J. (1984), *A method for constructing local monotone piecewise cubic interpolants*, SIAM J. Sci. Stat. Comput. 5(2), 300–304. https://doi.org/10.1137/0905021
8. WarpAX v1.6.1, https://pypi.org/project/warpax/1.6.1/ ; https://github.com/anindex/warpax/blob/v1.6.1/src/warpax/metrics/fuchs_construction.py ; https://github.com/anindex/warpax/blob/v1.6.1/src/warpax/metrics/_tov_scan.py
