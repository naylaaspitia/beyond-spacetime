# Geometry and polarization ambiguity in a triangular gravitational-wave channel

[Nayla Aspitia](https://orcid.org/0009-0003-5212-1154) · Córdoba, Argentina · 21 December 2026 · Beyond Spacetime · Public draft 1

[Read the paper](Beyond_Spacetime_Null_Channels_v1.pdf) · [Resumen en español](Beyond_Spacetime_Resumen_165_169.pdf) · [Code](reproduce/) · [Key numerical results](reproduce/results/mixture_precision.csv) · [Prior work](PRIOR_ART.md)

## Can changing a triangle reveal which waves produced a signal?

Consider three stationary nodes exchanging six laser links. The paper constructs two different mixtures of gravitational-wave polarizations that predict the same leading low-frequency power in one specified channel, for every fixed nondegenerate triangle. In a three-shape example the full link responses break this ambiguity, but the two predictions differ by only 0.90 to 3.38 parts per million at the chosen dimensionless frequency of 0.01.

The model assumes an isotropic sky, mutually incoherent components and a known instrumental contribution. Other channels or cross-correlations can supply additional information. All signals are simulated. The work provides no observational evidence for extra polarizations or extra dimensions.

**Open review.** Can a separate calculation reproduce the first nonzero determinant coefficient in Eq. (11) on page 10? Please report discrepancies or equivalent earlier results in [GitHub Issues](https://github.com/naylaaspitia/beyond-spacetime/issues). The [review questions](REVIEW_REQUEST.txt) specify the normalization.

ChatGPT generated the proposed derivations, code, figures and manuscript under the direction of Nayla Aspitia. Independent human verification and peer review are pending.

## Guía de lectura

Empezá por **Beyond_Spacetime_Resumen_165_169.pdf**. En el artículo técnico, la página 10 presenta el resultado central y la página 12 compara las cifras de dos señales hipotéticas. La página 9 explica un segundo resultado sobre el ángulo de un triángulo. El texto para solicitar una revisión está en REVIEW_REQUEST.txt. Los antecedentes y sus diferencias con esta propuesta figuran en PRIOR_ART.md.

En una etapa anterior analizamos mediciones en puntos aislados. Este artículo independiente estudia la luz durante su recorrido entre tres estaciones fijas. La pregunta común es qué información sobre la causa de una señal puede recuperarse a partir de un conjunto de lecturas. La nueva prueba tiene sus propias hipótesis. No necesita los archivos anteriores.

| Etapa | Pregunta | Resultado propuesto |
|---|---|---|
| 165 | ¿Cuándo se cancela la respuesta a cualquier onda tensorial? | Una regla basada en los extremos de los enlaces. Cada línea y cada sentido cuentan por separado. |
| 166 | ¿Cómo cambia la mínima potencia residual con la forma? | Una expresión en función de los ángulos para cada forma fija a baja frecuencia. |
| 167 | ¿Por qué falló la aproximación en un caso casi recto? | Si la altura y la frecuencia disminuyen juntas, cambia la combinación preferida. El resultado depende del ruido supuesto. |
| 168 | ¿Cuánto se parecen dos patrones hipotéticos? | En la combinación elegida su solapamiento promedio se anula, en el límite, a unos 99,84° en un triángulo isósceles con cielo uniforme. |
| 169 | ¿Alcanza con cambiar la forma para distinguir mezclas? | En la primera aproximación, dos mezclas dan la misma potencia para cualquier forma fija. La corrección siguiente permite separarlas en un ejemplo ideal, con diferencias diminutas. |

Para cada figura se conserva la forma al pasar al límite de baja frecuencia, excepto cuando se indica expresamente el límite conjunto. La afirmación sobre mezclas se restringe a la potencia de un canal por figura, a igual frecuencia, con cielo uniforme, componentes sin correlación mutua y ruido instrumental conocido. El resultado no descarta otras formas de medir. Tampoco acredita la existencia de nuevas polarizaciones ni de dimensiones adicionales.

ChatGPT generó los cálculos, las demostraciones propuestas, el código y la redacción bajo la dirección de Nayla Aspitia. Las pruebas numéricas del paquete proceden del mismo proyecto. Falta revisión humana independiente. No se utilizaron datos de detectores ni se hizo un envío editorial.

## Reproduction

Use a writable copy. The numerical run overwrites the generated CSV tables, log and three vector figures. It does not download observations or use account credentials. Python 3.12.16 and the pinned versions in reproduce/requirements.txt were used. Install dependencies in a fresh environment, then run from the archive root.

```sh
python -m venv .venv
. .venv/bin/activate
python -m pip install -r reproduce/requirements.txt
python reproduce/run.py
```

Keep Python assertions enabled. A successful run prints “Table checks passed” and “All calculations complete”. Look in reproduce/results/run_log.txt for the diagnostics and exact fractions. Tiny differences are possible between numerical libraries, especially near almost rank-deficient configurations. The script limits BLAS to one thread. The original archive contains the reference tables. Use the symbolic results and high-precision calculations for delicate cancellations.

The manuscript source uses pdfLaTeX with Latin Modern, AMS packages, booktabs, geometry, graphicx, xcolor, hyperref and fancyhdr. The three vector PDFs ship with the source. To compile twice from the root, use the following commands.

```sh
pdflatex -interaction=nonstopmode -halt-on-error main.tex
pdflatex -interaction=nonstopmode -halt-on-error main.tex
```

The output is main.pdf. The supplied article PDF has a descriptive filename. The optional Spanish page can be regenerated with ReportLab 4.4.10 by running python brief_es.py from the root. DEJAVU_DIR can point to any directory containing DejaVuSans.ttf, DejaVuSans-Bold.ttf and DejaVuSerif.ttf. The default is /usr/share/fonts/truetype/dejavu. Prose and reference values in main.tex and the Spanish text are static and must be rechecked after changing the model.

## Computation map

| Script under reproduce/ | Main checks and files under reproduce/results/ |
|---|---|
| geometry.py | Sinc transfer, laser-free null-space optimization, normalized circulation. sweep.csv has 8 shapes and 11 frequencies. curve.csv adds 325 evaluations. random_triangles.csv holds all 160 seeded trials, including sample 95. |
| network.py | network.csv has 38 networks at 4 wavenumbers. Direct quadrature along the light path and a rotation plus grid comparison are recorded in the log. |
| algebra.py | Symbolic isotropic moments, planar cubic identities and low-order joint expansion. |
| transition.py | transition.csv contains 55 parity versus full optimization comparisons. transition_plot.csv supplies Figure 2. |
| precise.py | An endpoint implementation using 60 digits and calibrated Michelson combinations. precise.csv reports two angular grids. |
| covariance.py | noise_metric.csv covers five positive metrics, five ratios and three frequencies. |
| scalars.py | Scalar moments, determinant and stable sinc differences. scalar_checks.csv, scalar_angles.csv and scalar_random.csv include a deliberately changed angular weight. |
| mixture.py | Symbolic next-order contrast for a family of isosceles shapes. mixtures.csv has direct double-precision powers and condition numbers. |
| mixture_precision.py | Endpoint calculation of all four responses with 60 digits. See mixture_precision.csv for both grids, three frequencies, three shapes, gaps and error intervals. |
| figures.py | Creates geometry.pdf, branches.pdf and scalars.pdf next to main.tex. |

## Quick numerical targets

- With three sides of product one, 2016 times the minimum tensor power divided by x to the sixth approaches 1 for an equilateral triangle and 16/15 for any right triangle. This is an asymptotic statement at fixed shape.
- For the near-line family the limiting crossing is h/t = 0.10480232465913673 under the unit link norm. The angle in the next item is a separate calculation.
- The scalar uniform-sky overlap vanishes at an isosceles apex angle tending to 99.8355218679 degrees. At x = 0.01 the exact-link calculation gives 99.83510557 degrees for uniform sky and 96.45170412 for the altered weight.
- The scaled determinant divided by x squared tends to 0.00705973045508957. In mixture_precision.csv the largest relative gap of the two modeled powers at x = 0.01 is 3.384786895 parts per million. The largest symmetric fractional error half-width needed for the three pairs to overlap is 1.692390583 parts per million.
- Tensor power sums both polarizations. The scalar templates are I minus nn-transpose and nn-transpose. Matrix rows include 6720 divided by x to the sixth. The small-parameter expansion for the mixtures is for a prescribed circulation. Using the exact minimum tensor channel at every frequency would require a separate derivation.

## Review priority

Check the link calibration and the tensor and scalar normalization first. Then recompute the contrast and the first nonzero determinant coefficient in Section 9 using a separate implementation. The limiting angle and the near-straight transition are independent checks. No claim about a practical mission, a measurable background, or priority follows from the numerical agreement alone.
