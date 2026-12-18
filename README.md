# Shape Modes of Critical Bubbles near a Spinodal
## Computational Code and Numerical Data · 1.0.0

Tomohiro Inagaki and Yuko Murakami, Hiroshima University

This release accompanies *Shape Modes of Critical Bubbles near a Spinodal:
Vanishing First-Order Shift of the Scaled Eigenvalue and First-Order Deformation
of the Eigenfunction*. It includes the radial solvers, symbolic checks, numerical
tables and plotting scripts for Tables 1–3 and Figures 1–5.

The calculations compare the response of a positive radial eigenvalue to that
of the normalized eigenfunction. In the quartic model the linear eigenvalue
shift cancels at a continuously extended radial dimension near 3.16352.
In three dimensions the small residual slope and the equality of eigenvalue
ratios at two finite couplings are distinct results.

[Reproduce the results](#environment-and-verification) · [File guide](#file-guide) · [Version history](CHANGELOG.md) · [Citation](#citation-and-reuse)

### Start with Figure 5

[![Relative changes in five scaled observables and radial density pairs with matching eigenvalue ratios in three dimensions](computation/spatial/view.png)](computation/spatial/fig5_spatial.pdf)

Select the figure for the [vector PDF](computation/spatial/fig5_spatial.pdf). In panel (c) the two bubbles have equal
eigenvalue ratios and equal decay lengths in bulk correlation-length units.
The second moment of the normalized radial density increases by 5.86%.
Panel (d) compares the scaled spinodal limit with the return point.

| Panel | Initial q | Matched q | Change in M2 | Density columns y, P1, P2 |
|---|---:|---:|---:|---|
| 5(c) | 0.05 | 0.18103751 | +5.86% | [Density data](computation/spatial/match0.csv) |
| 5(d) | 0 | 0.21860623 | +9.92% | [Density data](computation/spatial/match1.csv) |

The density already contains the radial measure. Integrate y² P(y) over y
without an additional Jacobian. M2 is the mean-square radius in scaled
coordinates. The two data files have no header. In [matches.csv](computation/spatial/matches.csv),
ratio is mu_plus/2 and length is xi_loc/xi_f. The two moment columns M1
and M2 refer to the first and second members of each pair.

### Environment and verification

Extract the archive. Start in the directory containing this README. Use a POSIX shell and Python 3.12. The reference environment is
recorded in versions.txt. A virtual environment is recommended.

```sh
python3.12 -m venv .venv
. .venv/bin/activate
python -m pip install -r requirements.txt
export MPLBACKEND=Agg
export OPENBLAS_NUM_THREADS=1
cd computation
python verify_results.py
```

Stay in `computation/` for all further Python and shell commands below.
The quick check reads the supplied outputs, tests the quartic cancellation,
compares the three-dimensional grid with independent collocation at 44 points,
checks the radius response and integrates all four plotted radial densities.
See verification.txt for reference output. The test tolerances allow for
roundoff and are not rigorous error bounds. Keep Python assertions enabled.

To regenerate just the five figures from the supplied data, run

```sh
python figures.py
(cd spatial && python plot.py)
```

To repeat the calculations, run the following in a working copy. Generated
tables, logs and plots are overwritten. No external data are downloaded.

```sh
sh reproduce.sh
python verify_results.py
```

From the repository root, for checksums of the original computation files, run 'sha256sum -c SHA256SUMS' before
regeneration. On macOS use 'shasum -a 256 -c SHA256SUMS'. Recreated PDF
timestamps and last numerical digits may differ across systems.

On GitHub, the **Verify results** workflow checks reference files and redraws
the figures on pushes and pull requests. Choose **Actions → Verify results →
Run workflow** to repeat the full solver pipeline.

### File guide

Paths below are relative to [computation/](computation/).

| Topic | Scripts | Key outputs |
|---|---|---|
| Cubic saddle and spectrum | profiles.py, spectrum.py | profile1.csv through profile5.csv, profiles.txt, spectrum.csv |
| Exact endpoint and derivative | exact.py, slope.py | exact.txt, slope.txt |
| Direct and induced responses | spinodal_response.py, collocation.py, radial.py | spinodal_response.csv, collocation.txt, radial.csv |
| Mixed interactions | mixed.py | mixed.csv |
| Finite couplings in three dimensions | finite3.py, grid.py, roots.py, control.py, stats.py | check3.csv, grid3.csv, roots.txt, control.txt, stats.txt |
| Figures 1–4 | figures.py | figures/*.pdf |
| Spatial profiles and matching | spatial/spatial.py, spatial/match.py, spatial/pair.py, spatial/plot.py | spatial/*.csv, spatial/fig5_spatial.pdf |

See [RESULTS.md](computation/RESULTS.md) and [spatial/README.txt](computation/spatial/README.txt) for conventions and the mapping to
the manuscript. Model coefficients (a,b,c) in finite3.py are A (1,0,0),
B (1,0.35,1), C (1,-0.35,1) and D (0,0,1). The noninteger dimension
continues the radial equation and measure. Results concern the static
fluctuation problem. No nonlinear radiation calculation is included.

### Citation and reuse

Cite both authors, the title in [CITATION.cff](CITATION.cff), version 1.0.0, Zenodo and the
version DOI displayed on the record. Cite the accompanying article when
discussing its physical conclusions.

Python and shell scripts use the MIT License. Data, figures and documentation
use CC BY 4.0. See LICENSE.txt for scope and LICENSES/ for the terms.

ChatGPT (GPT-6.3 Astra, OpenAI) assisted with analytical derivations,
code generation and execution, numerical comparisons, plotting and writing.
