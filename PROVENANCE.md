# Provenance

This file records how the paper was made. Certificates, cross-checks, and Lean formalization can be repeated from `code/` and `lean/`.

## Timeline

| Date | Step |
|---|---|
| 2026-12-25 | Analytic proofs for massive domain monotonicity, unit disk convexity lift, two-term phase-shift law, flat-cylinder Poisson/Chowla-Selberg dichotomy, cylinder mass restoration, and thin-annulus comparison |
| 2026-12-25 | Zero-libm binary64 C99 interval certificate `code/cert_graphene_mitbag.c`, built and run at `-O2` and `-O0` with byte-identical output and zero FMA, hardware square root, x87, or libm |
| 2026-12-25 | Independent 40-digit `mpmath` cross-check `code/crosscheck.py` verifying disk bounds, Chowla-Selberg critical aspect ratio, and exact Bessel-Wronskian annulus violations |
| 2026-12-25 | Standalone Lean 4.36.0 formalization `lean/GrapheneDirac/Core.lean` (11 algebraic, convexity, trigonometric, and rational comparison lemmas; zero `sorry`, standard axioms only, `lake env leanchecker GrapheneDirac` exit 0) |
| 2026-12-25 | Paper (`paper.md`), figures (`figures/`), and plain-language companion introduction (`intro/`), version 1.0 |
| 2026-12-25 | Independent AI referee round 1 (Grok) on commit `3203a9af`: 0 fatal, 0 major, 7 minor items |
| 2026-12-25 | Revision clearing all seven round 1 minor items, tightening companion scope, and fixing figure/render layout; independent AI referee round 2 (Gemini Hydrogen) and writing review on commit `b6089118`: 0 fatal, 0 major, 0 minor, ACCEPT |
| 2026-12-25 | Residual-risk audit: outward-rounded decimal/hex print formatting (`fmt_lo`/`fmt_hi`), paired control plus 4 surgical sabotage modes in `code/cert_graphene_mitbag.c`, Lemma 2(a) outward bound, and 1,384-point adversarial boundary scan recorded in `results/residual_risk_audit_2026-12-25.txt` |
| 2026-12-25 | Independent cross-family AI referee round 3 (Claude Sonnet) and writing review on commit `be07f9a7`: 0 fatal, 0 major, 0 minor, ACCEPT |
| 2026-12-26 | Version 1.1 repair (local private branch `v1.1-cosine-and-cylinder-fix`): upgrade `iv_sincos_d` to degree-19/18 Taylor polynomials (remainder $< 2 \times 10^{-20} \ll 2^{-53}$), fix disk uniform margin scope on $(0, r_1^-]$ vs $[r_1^-, 700]$, widen all compound steps in `cert_graphene_mitbag.c`, fix negative `cell_hi` division by upper square, include `floor(k)+0.5 < k` mode, enclose decimal inputs and quadrature widths/midpoints, stop `run_all.sh` from rewriting `SHA256SUMS` or reusing stale `lean_audit.txt`, fix cylinder heat-trace factor of 2 in Eq. (27) (`Tr_+` vs `Tr`), supply improper-integral remark at $m=0$ in (12), uniform paired-root Taylor/sum-to-integral error bounds in (16), symbol remainder bounds in Lemma 4, localized fractional-derivative estimate in Theorem 2(b), and charge-conjugation channel pairing in Theorem 3(a); verified via `-O0 == -O2` replay + UBSan on `mpserver7-homelab` |

## Not done

No human referee has examined the proof. The 1,384-point boundary scan is a floating-point check, not a proof. The Lean 4 formalization covers 11 supporting algebraic, convexity, and rational comparison identities rather than the spectral or Bessel-analytic theorems themselves.

## Authorship

The author is Michaël Perreault. The use of AI is stated in the paper.
