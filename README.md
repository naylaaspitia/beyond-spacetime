# Beyond Spacetime

**Working paper · 22 December 2026 · [Zenodo DOI 10.5281/zenodo.25527246](https://doi.org/10.5281/zenodo.25527246)**  
[Geometry and polarization ambiguity in a triangular gravitational-wave channel](review/triangular-channels-v1/)  
[Paper](review/triangular-channels-v1/Beyond_Spacetime_Null_Channels_v1.pdf) · [Resumen en español](review/triangular-channels-v1/Beyond_Spacetime_Resumen_165_169.pdf) · [Download code, data and PDFs](https://raw.githubusercontent.com/naylaaspitia/beyond-spacetime/main/review/triangular-channels-v1/Beyond_Spacetime_Triangular_Channels_v1.zip) · [Report a replication or correction in issue #2](https://github.com/naylaaspitia/beyond-spacetime/issues/2)

Can two different polarization mixtures produce the same low-frequency power when the triangle changes shape? This separate, AI-assisted study tests one channel using synthetic signals. Independent verification is welcome. No detection is claimed.

**Working paper · 19 December 2026** — [Where does the first null-energy zero occur? (Zenodo, v1.1)](https://doi.org/10.5281/zenodo.25419889) · [Verification code and discussion](review/linear-shell-104/). AI-assisted, not peer reviewed.

### General relativity · Computational physics · Null energy condition (NEC) · Fuchs shell · Warp metrics

**Can an AI-assisted computational learning project produce reproducible results that survive expert criticism?**

An exploratory numerical study of null-energy-condition (NEC) crossings in a regularized Fuchs shell. Project lead: Nayla Aspitia, independent researcher, Córdoba, Argentina ([ORCID](https://orcid.org/0009-0003-5212-1154)).

> Work in progress — not peer-reviewed, not externally validated, not a demonstration of a physically realizable warp drive. The project lead is learning general relativity; extensive AI assistance and incomplete human verification are explicitly disclosed.

## Open review · v0.5 RC1

[Boundary sensitivity addendum](review/v0.5-rc1/README.md) · [Download code and data](review/v0.5-rc1/Beyond_Spacetime_v05_RC1.zip)

Can an independent implementation reproduce the five sign changes and the two near-zero margins at r = 12.125 m? Please share your numerical tolerances and findings in [issue #1](https://github.com/naylaaspitia/beyond-spacetime/issues/1). The original v0.4 note and datasets remain available below.

## Read and reproduce

- [English technical review note](TECHNICAL_NOTE.md) — methods, results, limitations and references.
- [Complete reproducibility package](Beyond_Spacetime_open_review_v01.zip) — 33 files, including source code, seven historical notebooks, raw numerical outputs, benchmark CSV, figures, environment and license notices.
- SHA-256 of ZIP: `66ea637f16478c48345cefb90a304989615d2ff52660a0aa504728c24c335fcb`.

Extract the ZIP and follow its README. With Python 3.13, install `requirements_s46.txt`, verify `SHA256SUMS.txt`, and run `warpax_validacion_independiente_s46.py` from the extracted directory. The historical notebooks require WarpAX 1.6.1 and JAX 0.12.1. Keep the saved results separately before regenerating outputs.

## Results worth checking

| Numerical comparison | Result |
| --- | --- |
| Historical scalar NEC margins reproduced | 42; max discrepancy 1.714e-13 m⁻² |
| Maximum local root error, tensor surrogate | 0.04203% |
| Maximum local root error, direct scalar PCHIP | 0.07514% |
| Final spatial check | 11,730 evaluations across 391 points, 10 parameter sets and three radial resolutions |

The tensor approximation was more accurate in three of four retrospective held-out local cases. Direct scalar interpolation was much faster at query time. Spatial crossings were below the central local predictions; two of four were not fully contained in the initial windows. Radial discretization sensitivity was comparable to the prediction error. These observations concern one prescribed geometry and discretization, not proof of physical feasibility or a novel law.

## Open technical review

Please use [Issues](https://github.com/naylaaspitia/beyond-spacetime/issues) to report mathematical mistakes, reproduction failures, missing prior art, or alternative benchmarks. Please specify parameters, resolution, versions and observed versus expected behavior. A negative result or evidence of redundancy is welcome. No endorsement is sought.

## Rights and disclosure

Project-specific code is MIT to the extent rights are held; own text and numerical data are CC BY 4.0 where applicable. The ZIP includes the original WarpAX MIT copyright and permission notice and other rights information. This is not an official WarpAX or university project. ChatGPT assisted extensively with mathematical formulation, code, numerical analysis, auditing and writing. Human verification remains incomplete. No personal social accounts or private correspondence are included.

## Interactive data explorer

[Static lab source](lab/index.html) — [download the standalone HTML](https://raw.githubusercontent.com/naylaaspitia/beyond-spacetime/main/lab/index.html) and open the saved file in a browser. Explore the 11,730 archived numerical minima in 10 parameter configurations and three radial resolutions; compare the four local benchmark cases and export selected points as CSV. No new simulation is run. [Space configuration and setup](lab/README.md). [Open the interactive lab on Hugging Face](https://huggingface.co/spaces/BeyondSpacetime/beyond-spacetime-lab). The static Space was launched on 11 December 2026; the project lead confirmed the interface loads and displays the archived results.

## How to contribute a technical check

Start with [the four review questions](https://github.com/naylaaspitia/beyond-spacetime/issues/1). A useful contribution can be as small as one reproducible discrepancy, a correction to an equation, a reference to existing work, or one independently checked tensor component. Include software versions and numerical tolerances where relevant. The English note and archive are the reference materials; the interactive explorer displays saved data only.
