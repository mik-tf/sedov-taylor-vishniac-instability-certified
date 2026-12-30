# Certified complex Vishniac overstability of the three-dimensional Sedov-Taylor blast wave

Michaël Perreault (ORCID 0009-0003-0017-7658), Independent researcher

Version 1.0.1, 2026-12-30.

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25798690.svg)](https://doi.org/10.5281/zenodo.25798690)

A computer-assisted proof of the existence, local uniqueness, and strict exponential growth (in logarithmic time) of a complex Vishniac overstability eigenvalue of the three-dimensional spherical Sedov-Taylor blast wave at adiabatic index `gamma = 11/10` and spherical harmonic degree `ell = 40`, anchored by exact `gamma = 5/3` symmetry modes.

## Main results

- **Background and Rankine-Hugoniot jump algebra (Theorem 1.1(1)):** Strong-shock Rankine-Hugoniot flux laws proved symbolically in Lean 4, combined with analytic global radial invertibility and continuum Euler identities for the Sedov-Taylor similarity profiles at `gamma = 5/3` and `gamma = 11/10` (checked in C99 interval arithmetic `< 3.7e-12` and 60-digit `mpmath` `< 8e-60`).
- **Exact `gamma = 5/3` symmetry benchmarks (Theorem 1.1(2)):** Radial time-shift invariance (`ell = 0, s = -1`) matches the linearized shock vector within `2.2e-8`; dipolar spatial-translation invariance (`ell = 1, s = -2/5`) encloses `0 in D(-2/5)` within `2.10e-10` with central-tail contraction rate `alpha_tail > 3.575`.
- **Complex Vishniac overstability at `gamma = 11/10, ell = 40` (Theorem 1.1(3)):** Across `R_0 = [0.486, 0.488] x [3.2116, 3.2136]` (`16 x 16` tiles), uniform Frobenius gap `> 65` and central-tail contraction on `(0, 0.02]` establish analyticity of `D_sigma(s)`; 32-segment boundary integration certifies `W_iv.re in [0.9753, 1.0280] subset (0.5, 1.5)` (`W = 1`), and Krawczyk contraction traps the unique simple eigenvalue `s_* in [0.48700130, 0.48700148] + i [3.21260773, 3.21260792]` (`Re(s_*) > 0.487 > 0`).

## Contents

- `sedov-taylor-vishniac-instability-certified.pdf` and `paper.md`: the research paper.
- `intro/`: a plain-language companion introduction (`intro.md`, `intro.pdf`) and figure (`intro/figures/fig1_blast_overstability.pdf`).
- `figures/`: the manuscript figures and `figures/make_figures.py`.
- `code/`: standalone zero-`libm` C99 interval certifier (`code/cert_sedov_vishniac.c`, `code/sedov_interval.h`), 60-digit `mpmath` cross-check (`code/mpmath_crosscheck.py`), and full verification script (`code/replay.sh`).
- `lean/`: standalone zero-`sorry` Lean 4.36.0 kernel (`lean/SedovVishniac/`, `lean/AxiomsCheck.lean`, `18` declarations).
- `results/`: certified C99, parity/purity, sabotage, `mpmath`, Lean, and boundary-scan outputs plus `results/SHA256SUMS`.
- `PROVENANCE.md`: timeline, model-family provenance, and authorship record.

## Verification

On x86-64 Linux with `gcc`, `objdump`, `nm`, Python 3 (`mpmath`), and Lean 4.36.0 (`lake`, `leanchecker`):

```bash
bash code/replay.sh
```

## Licenses

The manuscripts and figures are under CC BY 4.0 (`LICENSE-paper.md`). The code and Lean formalization are under the MIT license (`LICENSE`).
