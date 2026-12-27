# Riesz means of the two-dimensional infinite-mass Dirac operator on massive disks, cylinders, and annuli

Michaël Perreault (ORCID 0009-0003-0017-7658), Independent researcher

Version 1.1, 2026-12-26.

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25641765.svg)](https://doi.org/10.5281/zenodo.25641765)

Universal quadratic and relativistic energy Berezin-Li-Yau inequalities for the massive two-dimensional infinite-mass Dirac operator on the unit disk, contrasted with the topological breakdown of Berezin-type inequalities on flat cylinders and smooth bounded planar annuli.

## Main results

- **Strict gap and mass monotonicity (Proposition 1):** On any smooth bounded planar domain, `E_1(m) > m` and `m -> k_j(m)^2 = E_j(m)^2 - m^2` is nondecreasing for every `j >= 1` (strictly increasing on the unit disk and on every flat cylinder).
- **Universal massive disk inequalities and crossover (Theorem 1):** On the unit disk `B_1`, `R_1^sq(mu; m) < mu^2 / 8` and `R_gamma^en(Lambda; m) < W_gamma^en(Lambda; m)` hold for every `m >= 0` and `gamma >= 1`, with massive two-term law `R_1^mom(k; m) = k^3 / 12 - (1/12 + m/2) k + O_m(k^{2/3})` and persistent Polya counting failure at every finite `m >= 0`.
- **Flat-cylinder breakdown, aspect-ratio dichotomy, and mass restoration (Theorem 2):** At `m = 0`, `R_gamma - W_gamma = Omega_+-(k^{1/2})` for `gamma in [0, 3/2)` on every cylinder `C_{L,W}`, while higher orders obey a sharp Epstein-zeta dichotomy at `alpha_* = 2 r_* in [1.705030, 1.705044]`, and any `m > 0` restores `R_1^mom < W_1^mom` at large `k`.
- **Planar annulus breakdown (Theorem 3):** On concentric annuli `A_rho = {rho < |x| < 1}`, quadratic-form comparison proves `R_1^sq > W_1^sq` for `rho in (0.9152, 1)` (limiting ratio `2 sqrt(3) / pi`) and `R_1 > W_1` for `rho in (0.9778, 1)` (limiting ratio `1.02519`), and a zero-libm C99 interval certificate establishes strict violations across `rho in {0.10, 0.30, 0.50, 0.70, 0.85}`.

## Contents

- `graphene-2d-mit-bag-dirac.pdf` and `paper.md`: the research manuscript.
- `intro/`: a plain-language companion introduction and figure.
- `figures/`: the manuscript figures and `make_figures.py`.
- `code/`: strict binary64 C99 interval certifier (`cert_graphene_mitbag.c`), `verify_c99.sh`, 40-digit `crosscheck.py`, `run_all.sh`, `SHA256SUMS`, and `code/out/` records.
- `lean/`: standalone Lean 4.36.0 formalization (`lean/GrapheneDirac/Core.lean`, 11 theorems, zero `sorry`, standard axioms only).
- `results/`: residual-risk audit receipt (`residual_risk_audit_2026-12-25.txt`).
- `PROVENANCE.md`: timeline and authorship record.

## Verification

On x86-64 Linux with `gcc`, `objdump`, Python 3 (`mpmath`), and Lean 4.36.0 (`lake`):

```bash
bash code/run_all.sh
(cd code && sha256sum -c SHA256SUMS)
```

`code/verify_c99.sh` builds `code/cert_graphene_mitbag.c` at `-O2` and `-O0` with `-std=c99 -fno-fast-math -ffp-contract=off -frounding-math -mno-fma -fno-builtin`, audits both binaries for zero FMA, hardware square root, x87, and `libm`, and verifies byte-for-byte identity between `-O0` and `-O2`. The paired control and sabotage modes pass when invoked with arguments `10` (control) and `1..4` (sabotage).

## Cite as

Michaël Perreault, *Riesz means of the two-dimensional infinite-mass Dirac operator on massive disks, cylinders, and annuli*, version 1.1, https://github.com/mik-tf/graphene-2d-mit-bag-dirac (DOI: [10.5281/zenodo.25641765](https://doi.org/10.5281/zenodo.25641765)).

## Licenses

The manuscripts and figures are licensed under CC BY 4.0 (`LICENSE-paper.md`). The code is licensed under the MIT License (`LICENSE`).
