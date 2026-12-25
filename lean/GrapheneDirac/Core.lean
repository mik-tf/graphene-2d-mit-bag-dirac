/-!
# Algebraic, Convexity, and Spectral Identities for the 2D Infinite-Mass Dirac Operator

Standalone Lean 4.36.0 formalization (zero Mathlib, zero sorry, zero custom axioms).
Covers the algebraic core of Theorems 1, 2, and 3:
  1. Relativistic energy Legendre transform and eigenvalue-sum lower bounds (Theorem 1c).
  2. Quadratic-to-energy convexity and Li-Yau sum reduction (Theorem 1b, 1c).
  3. Exact trigonometric phase-shift addition identity and massive Weyl crossover (Theorem 1d).
  4. Disk turning-zone rational bounds used in the R_2 lower bound (Theorem 1b).
  5. Annulus centrifugal potential upper bound and single-band Berezin violation 2*sqrt(3)/pi > 1 (Theorem 3a).
  6. Pointwise Karlin single-sign-change inequality for the heat-kernel dichotomy (Theorem 2c).
-/

open Lean.Grind

universe u

set_option linter.unusedSectionVars false

namespace GrapheneDirac

variable {K : Type u} [Field K] [LE K] [LT K] [Std.LawfulOrderLT K] [Std.IsLinearOrder K]
  [OrderedRing K]

private theorem le_total_k (a b : K) : a ≤ b ∨ b ≤ a := Std.le_total

private theorem lt_or_ge_k (a b : K) : a < b ∨ b ≤ a := by
  rcases le_total_k b a with h | h
  · exact Or.inr h
  · rcases Classical.em (b ≤ a) with h2 | h2
    · exact Or.inr h2
    · exact Or.inl (by grind)

private theorem sq_nonneg_k (x : K) : 0 ≤ x ^ 2 := by
  rcases le_total_k 0 x with h | h
  · have := OrderedRing.mul_nonneg h h; grind
  · have h' : 0 ≤ -x := by grind
    have := OrderedRing.mul_nonneg h' h'; grind

private theorem sq_pos_k {x : K} (hx : 0 < x) : 0 < x ^ 2 := by
  have := OrderedRing.mul_pos hx hx; grind

private theorem cube_pos_k {x : K} (hx : 0 < x) : 0 < x ^ 3 := by
  have h1 := OrderedRing.mul_pos (sq_pos_k hx) hx
  have h2 : x ^ 3 = x ^ 2 * x := by grind
  rw [h2]; exact h1

private theorem pow4_pos_k {x : K} (hx : 0 < x) : 0 < x ^ 4 := by
  have h1 := OrderedRing.mul_pos (sq_pos_k hx) (sq_pos_k hx)
  have h2 : x ^ 4 = x ^ 2 * x ^ 2 := by grind
  rw [h2]; exact h1

private theorem inv_pos_k {a : K} (ha : 0 < a) : 0 < a⁻¹ := by
  rcases lt_or_ge_k 0 a⁻¹ with hlt | hge
  · exact hlt
  · exfalso
    have h1 : 0 ≤ -a⁻¹ := by grind
    have h2 := OrderedRing.mul_nonneg (Std.le_of_lt ha) h1
    have h3 : a * a⁻¹ = 1 := by grind
    grind

private theorem div_pos_k {a b : K} (ha : 0 < a) (hb : 0 < b) : 0 < a / b := by
  have hi := inv_pos_k hb
  have hp := OrderedRing.mul_pos ha hi
  grind

private theorem div_nonneg_k {a b : K} (ha : 0 ≤ a) (hb : 0 < b) : 0 ≤ a / b := by
  have hi := inv_pos_k hb
  have hp := OrderedRing.mul_nonneg ha (Std.le_of_lt hi)
  grind

private theorem lt_of_sq_lt_sq {a b : K} (ha : 0 < a) (hb : 0 < b) (h : a ^ 2 < b ^ 2) : a < b := by
  rcases lt_or_ge_k a b with hlt | hge
  · exact hlt
  · exfalso
    have h1 : 0 ≤ a - b := by grind
    have h2 : 0 < a + b := by grind
    have h3 := OrderedRing.mul_nonneg h1 (Std.le_of_lt h2)
    have h4 : (a - b) * (a + b) = a ^ 2 - b ^ 2 := by grind
    grind

private theorem eq_of_sq_eq_sq {a b : K} (ha : 0 < a) (hb : 0 < b) (h : a ^ 2 = b ^ 2) : a = b := by
  rcases lt_or_ge_k a b with h1 | h1
  · exfalso
    have := OrderedRing.mul_pos (show 0 < b - a by grind) (show 0 < b + a by grind)
    have : (b - a) * (b + a) = b ^ 2 - a ^ 2 := by grind
    grind
  · rcases lt_or_ge_k b a with h2 | h2
    · exfalso
      have := OrderedRing.mul_pos (show 0 < a - b by grind) (show 0 < a + b by grind)
      have : (a - b) * (a + b) = a ^ 2 - b ^ 2 := by grind
      grind
    · exact Std.le_antisymm h2 h1

/-- 1a. Exact Legendre transform identity for the 2D relativistic energy Weyl term:
    when `Lam^2 - m^2 = 4 * n`, `n * Lam - (Lam - m)^2 * (Lam + 2 * m) / 12 = (Lam^3 - m^3) / 6`. -/
theorem weyl_en_legendre_identity (n Lam m : K) (h : Lam ^ 2 - m ^ 2 = 4 * n) :
    n * Lam - (Lam - m) ^ 2 * (Lam + 2 * m) / 12 = (Lam ^ 3 - m ^ 3) / 6 := by
  grind

/-- 1b. Relativistic eigenvalue-sum bound from the order-1 energy Riesz mean:
    if `n * Lam - S < (Lam - m)^2 * (Lam + 2*m) / 12` at `Lam^2 - m^2 = 4 * n`,
    then `(Lam^3 - m^3) / 6 < S`. -/
theorem energy_sum_from_riesz (n Lam m S : K) (h : Lam ^ 2 - m ^ 2 = 4 * n)
    (hR : n * Lam - S < (Lam - m) ^ 2 * (Lam + 2 * m) / 12) :
    (Lam ^ 3 - m ^ 3) / 6 < S := by
  have id := weyl_en_legendre_identity n Lam m h
  grind

/-- 1c. Relativistic-to-non-relativistic interpolation comparison:
    for `m > 0`, `n > 0`, `Lam > m` with `Lam^2 = 4 * n + m^2`,
    `n * m < (Lam^3 - m^3) / 6 < n * m + n^2 / m`. -/
theorem legendre_nonrel_bracket (n Lam m : K) (hn : 0 < n) (hm : 0 < m)
    (hLam : m < Lam) (hsq : Lam ^ 2 = 4 * n + m ^ 2) :
    n * m < (Lam ^ 3 - m ^ 3) / 6 ∧ (Lam ^ 3 - m ^ 3) / 6 < n * m + n ^ 2 / m := by
  have hLpos : 0 < Lam := by grind
  have hdiff : 0 < Lam - m := by grind
  have h1 : n * m < (Lam ^ 3 - m ^ 3) / 6 := by
    have hpos : 0 < (Lam - m) ^ 2 * (2 * Lam + m) :=
      OrderedRing.mul_pos (sq_pos_k hdiff) (by grind)
    have hgap : (Lam ^ 3 - m ^ 3) / 6 - n * m = ((Lam - m) ^ 2 * (2 * Lam + m)) / 12 := by
      have : 4 * n = Lam ^ 2 - m ^ 2 := by grind
      grind
    have hdiv := div_pos_k hpos (by grind : (0 : K) < 12)
    grind
  have h2 : (Lam ^ 3 - m ^ 3) / 6 < n * m + n ^ 2 / m := by
    have hApos : 0 < m * Lam ^ 3 := OrderedRing.mul_pos hm (cube_pos_k hLpos)
    have hBpos : 0 < m ^ 4 + 6 * n * m ^ 2 + 6 * n ^ 2 := by
      have p1 := pow4_pos_k hm
      have p2 := OrderedRing.mul_pos hn (sq_pos_k hm)
      have p3 := sq_pos_k hn
      grind
    have hBA : (m * Lam ^ 3) ^ 2 < (m ^ 4 + 6 * n * m ^ 2 + 6 * n ^ 2) ^ 2 := by
      have hL6 : Lam ^ 6 = (4 * n + m ^ 2) ^ 3 := by
        calc Lam ^ 6 = (Lam ^ 2) ^ 3 := by grind
        _ = (4 * n + m ^ 2) ^ 3 := by rw [hsq]
      have hdiff_sq : (m ^ 4 + 6 * n * m ^ 2 + 6 * n ^ 2) ^ 2 - (m * Lam ^ 3) ^ 2 =
          8 * n ^ 3 * m ^ 2 + 36 * n ^ 4 := by
        have hsq' : (m * Lam ^ 3) ^ 2 = m ^ 2 * Lam ^ 6 := by grind
        rw [hsq', hL6]; grind
      have p1 : 0 < n ^ 3 * m ^ 2 := OrderedRing.mul_pos (cube_pos_k hn) (sq_pos_k hm)
      have p2 : 0 < n ^ 4 := pow4_pos_k hn
      grind
    have hlt : m * Lam ^ 3 < m ^ 4 + 6 * n * m ^ 2 + 6 * n ^ 2 :=
      lt_of_sq_lt_sq hApos hBpos hBA
    have hnum : 0 < (m ^ 4 + 6 * n * m ^ 2 + 6 * n ^ 2) - m * Lam ^ 3 := by grind
    have h6m : 0 < 6 * m := by grind
    have hdiv := div_pos_k hnum h6m
    have hgap : (n * m + n ^ 2 / m) - (Lam ^ 3 - m ^ 3) / 6 =
        ((m ^ 4 + 6 * n * m ^ 2 + 6 * n ^ 2) - m * Lam ^ 3) / (6 * m) := by
      have hmne : m ≠ 0 := by grind
      have h6mne : 6 * m ≠ 0 := by grind
      have hmul : ((n * m + n ^ 2 / m) - (Lam ^ 3 - m ^ 3) / 6) * (6 * m) =
          (m ^ 4 + 6 * n * m ^ 2 + 6 * n ^ 2) - m * Lam ^ 3 := by grind
      calc (n * m + n ^ 2 / m) - (Lam ^ 3 - m ^ 3) / 6
          = ((n * m + n ^ 2 / m) - (Lam ^ 3 - m ^ 3) / 6) * (6 * m) / (6 * m) := by grind
        _ = ((m ^ 4 + 6 * n * m ^ 2 + 6 * n ^ 2) - m * Lam ^ 3) / (6 * m) := by rw [hmul]
    grind
  exact ⟨h1, h2⟩

/-- 2a. Quadratic Li-Yau sum bound from `R_1^sq(mu) < mu^2 / 8` at `mu = 4 * n`. -/
theorem quadratic_sum_from_riesz (n S : K) (hR : n * (4 * n) - S < (4 * n) ^ 2 / 8) :
    2 * n ^ 2 < S := by
  grind

/-- 2b. Strict convexity of `u -> -sqrt(u + m^2)`: secant slope strictly bracketed
    between the endpoint derivatives `1/(2*E2)` and `1/(2*E1)`. -/
theorem energy_secant_bracket (u1 u2 m E1 E2 : K)
    (hu : u1 < u2) (hE1 : 0 < E1) (hE2 : 0 < E2)
    (hsq1 : E1 ^ 2 = u1 + m ^ 2) (hsq2 : E2 ^ 2 = u2 + m ^ 2) :
    1 / (2 * E2) < (E2 - E1) / (u2 - u1) ∧ (E2 - E1) / (u2 - u1) < 1 / (2 * E1) := by
  have hE12 : E1 < E2 := lt_of_sq_lt_sq hE1 hE2 (by grind)
  have hu_diff : u2 - u1 = (E2 - E1) * (E2 + E1) := by grind
  have hEsum_pos : 0 < E2 + E1 := by grind
  have hsec : (E2 - E1) / (u2 - u1) = 1 / (E2 + E1) := by
    rw [hu_diff]
    have hne1 : E2 - E1 ≠ 0 := by grind
    have hne2 : E2 + E1 ≠ 0 := by grind
    grind
  rw [hsec]
  have hleft : 1 / (2 * E2) < 1 / (E2 + E1) := by
    have hgap : 1 / (E2 + E1) - 1 / (2 * E2) = (E2 - E1) / ((2 * E2) * (E2 + E1)) := by
      have hne1 : E2 ≠ 0 := by grind
      have hne2 : E2 + E1 ≠ 0 := by grind
      grind
    have hdiv := div_pos_k (show 0 < E2 - E1 by grind) (OrderedRing.mul_pos (by grind : 0 < 2 * E2) hEsum_pos)
    grind
  have hright : 1 / (E2 + E1) < 1 / (2 * E1) := by
    have hgap : 1 / (2 * E1) - 1 / (E2 + E1) = (E2 - E1) / ((2 * E1) * (E2 + E1)) := by
      have hne1 : E1 ≠ 0 := by grind
      have hne2 : E2 + E1 ≠ 0 := by grind
      grind
    have hdiv := div_pos_k (show 0 < E2 - E1 by grind) (OrderedRing.mul_pos (by grind : 0 < 2 * E1) hEsum_pos)
    grind
  exact ⟨hleft, hright⟩

/-- 3a. Exact trigonometric phase-shift addition identity (Theorem 1d):
    with `D^2 = x^2 - kap^2`, `a^2 = (x + kap)/(x - kap)`, and `2*t/(1 - t^2) = m / x`,
    `tan(phi_1 + phi_2) = (a*t + t/a) / (1 - t^2) = m / D`. -/
theorem phase_shift_addition_identity (x kap m D a t : K)
    (hx : 0 < x) (hD : 0 < D) (ha : 0 < a)
    (hD2 : D ^ 2 = x ^ 2 - kap ^ 2)
    (ha2 : a ^ 2 = (x + kap) / (x - kap))
    (hkm : kap < x)
    (ht1 : 1 - t ^ 2 ≠ 0)
    (h2t : 2 * t / (1 - t ^ 2) = m / x) :
    (a * t + t / a) / (1 - t ^ 2) = m / D := by
  have hxmk : 0 < x - kap := by grind
  have hxpk : 0 < x + kap := by
    have ha2p := sq_pos_k ha
    have hp := OrderedRing.mul_pos ha2p hxmk
    have heq : a ^ 2 * (x - kap) = x + kap := by
      have : x - kap ≠ 0 := by grind
      rw [ha2]
      grind
    grind
  have hsum_pos : 0 < a + a⁻¹ := by have := inv_pos_k ha; grind
  have h2xD_pos : 0 < 2 * x / D := div_pos_k (by grind) hD
  have hsq_eq : (a + a⁻¹) ^ 2 = (2 * x / D) ^ 2 := by
    have h1 : (a + a⁻¹) ^ 2 = a ^ 2 + 2 + (a ^ 2)⁻¹ := by
      have hane : a ≠ 0 := by grind
      grind
    rw [h1, ha2]
    have hne1 : x - kap ≠ 0 := by grind
    have hne2 : x + kap ≠ 0 := by grind
    have hne3 : D ≠ 0 := by grind
    have hinv : ((x + kap) / (x - kap))⁻¹ = (x - kap) / (x + kap) := by grind
    rw [hinv]
    have hD2' : (x - kap) * (x + kap) = D ^ 2 := by grind
    grind
  have h_a_sum : a + a⁻¹ = 2 * x / D := eq_of_sq_eq_sq hsum_pos h2xD_pos hsq_eq
  have hrewrite : (a * t + t / a) / (1 - t ^ 2) = (a + a⁻¹) * (t / (1 - t ^ 2)) := by
    have hane : a ≠ 0 := by grind
    grind
  rw [hrewrite, h_a_sum]
  have hne_x : x ≠ 0 := by grind
  have hne_D : D ≠ 0 := by grind
  grind

/-- 3b. Massive Weyl crossover bounds:
    for `x > 0`, `m > 0`, `E > 0` with `E^2 = x^2 + m^2`,
    `0 < (m + x - E)/2 < min(m/2, x/2)` and `m/2 - m^2/(4*x) < (m + x - E)/2`. -/
theorem massive_weyl_crossover_bounds (x m E : K)
    (hx : 0 < x) (hm : 0 < m) (hE : 0 < E) (hsq : E ^ 2 = x ^ 2 + m ^ 2) :
    0 < (m + x - E) / 2 ∧
    (m + x - E) / 2 < m / 2 ∧
    (m + x - E) / 2 < x / 2 ∧
    m / 2 - m ^ 2 / (4 * x) < (m + x - E) / 2 := by
  have hE_lt : E < m + x := by
    have hmx : 0 < m + x := by grind
    have h2 : 0 < 2 * m * x := OrderedRing.mul_pos (by grind : 0 < 2 * m) hx
    exact lt_of_sq_lt_sq hE hmx (by grind)
  have hx_lt_E : x < E := lt_of_sq_lt_sq hx hE (by have := sq_pos_k hm; grind)
  have hm_lt_E : m < E := lt_of_sq_lt_sq hm hE (by have := sq_pos_k hx; grind)
  have h4 : m / 2 - m ^ 2 / (4 * x) < (m + x - E) / 2 := by
    have hfrac : 0 < m ^ 2 / (2 * x) := div_pos_k (sq_pos_k hm) (by grind)
    have hrhs_pos : 0 < x + m ^ 2 / (2 * x) := by grind
    have hsq_gap : (x + m ^ 2 / (2 * x)) ^ 2 - E ^ 2 = m ^ 4 / (4 * x ^ 2) := by
      have hne : x ≠ 0 := by grind
      rw [hsq]; grind
    have hm4 : 0 < m ^ 4 := pow4_pos_k hm
    have h4x2 : 0 < 4 * x ^ 2 := OrderedRing.mul_pos (by grind : (0 : K) < 4) (sq_pos_k hx)
    have hpos := div_pos_k hm4 h4x2
    have hE_lt2 : E < x + m ^ 2 / (2 * x) := lt_of_sq_lt_sq hE hrhs_pos (by grind)
    have hne : x ≠ 0 := by grind
    have hnum : 0 < x + m ^ 2 / (2 * x) - E := by grind
    have hdiv := div_pos_k hnum (by grind : (0 : K) < 2)
    have hgap : (m + x - E) / 2 - (m / 2 - m ^ 2 / (4 * x)) = (x + m ^ 2 / (2 * x) - E) / 2 := by
      have h2x : 2 * x ≠ 0 := by grind
      have h4x : 4 * x ≠ 0 := by grind
      have hmul : ((m + x - E) / 2 - (m / 2 - m ^ 2 / (4 * x))) * (4 * x) =
          ((x + m ^ 2 / (2 * x) - E) / 2) * (4 * x) := by grind
      calc (m + x - E) / 2 - (m / 2 - m ^ 2 / (4 * x))
          = (((m + x - E) / 2 - (m / 2 - m ^ 2 / (4 * x))) * (4 * x)) / (4 * x) := by grind
        _ = (((x + m ^ 2 / (2 * x) - E) / 2) * (4 * x)) / (4 * x) := by rw [hmul]
        _ = (x + m ^ 2 / (2 * x) - E) / 2 := by grind
    grind
  exact ⟨by grind, by grind, by grind, h4⟩

/-- 4. Disk turning-zone rational bounds used in the monotone `R_2` lower bound (Theorem 1b):
    for `d > 0`, `kap = d^3`, `t0 = kap + d`,
    `t0^2 / (t0^2 - kap^2) < d^2 / 2 + 1` and `kap * t0 / (t0^2 - kap^2) < d^2 / 2 + 1/2`. -/
theorem disk_turning_zone_bounds (d kap t0 : K) (hd : 0 < d) (hkap : kap = d ^ 3) (ht0 : t0 = kap + d) :
    t0 ^ 2 / (t0 ^ 2 - kap ^ 2) < d ^ 2 / 2 + 1 ∧
    kap * t0 / (t0 ^ 2 - kap ^ 2) < d ^ 2 / 2 + 1 / 2 := by
  have hd2 : 0 < d ^ 2 := sq_pos_k hd
  have hd4 : 0 < d ^ 4 := pow4_pos_k hd
  have hden_eq : t0 ^ 2 - kap ^ 2 = 2 * d ^ 4 + d ^ 2 := by rw [ht0, hkap]; grind
  have hden_pos : 0 < t0 ^ 2 - kap ^ 2 := by rw [hden_eq]; grind
  have hne : t0 ^ 2 - kap ^ 2 ≠ 0 := by grind
  have h1 : t0 ^ 2 / (t0 ^ 2 - kap ^ 2) < d ^ 2 / 2 + 1 := by
    have hgap : (d ^ 2 / 2 + 1) - t0 ^ 2 / (t0 ^ 2 - kap ^ 2) = (d ^ 4 / 2) / (t0 ^ 2 - kap ^ 2) := by
      have : (d ^ 2 / 2 + 1) * (t0 ^ 2 - kap ^ 2) - t0 ^ 2 = d ^ 4 / 2 := by
        rw [hden_eq, ht0, hkap]; grind
      grind
    have hdiv := div_pos_k (by grind : 0 < d ^ 4 / 2) hden_pos
    grind
  have h2 : kap * t0 / (t0 ^ 2 - kap ^ 2) < d ^ 2 / 2 + 1 / 2 := by
    have hgap : (d ^ 2 / 2 + 1 / 2) - kap * t0 / (t0 ^ 2 - kap ^ 2) =
        (d ^ 4 / 2 + d ^ 2 / 2) / (t0 ^ 2 - kap ^ 2) := by
      have : (d ^ 2 / 2 + 1 / 2) * (t0 ^ 2 - kap ^ 2) - kap * t0 = d ^ 4 / 2 + d ^ 2 / 2 := by
        rw [hden_eq, ht0, hkap]; grind
      grind
    have hdiv := div_pos_k (by grind : 0 < d ^ 4 / 2 + d ^ 2 / 2) hden_pos
    grind
  exact ⟨h1, h2⟩

/-- 5a. Annulus centrifugal potential upper bound (Theorem 3a):
    for any `kap`, `abk >= |kap|`, and `0 < rho <= r`,
    `(kap^2 +- kap) / r^2 <= (abk + 1/2)^2 / rho^2`. -/
theorem annulus_centrifugal_upper (kap abk rho r : K)
    (hk1 : kap ≤ abk) (hk2 : -kap ≤ abk) (hrho : 0 < rho) (hr : rho ≤ r) :
    (kap ^ 2 + kap) / r ^ 2 ≤ (abk + 1 / 2) ^ 2 / rho ^ 2 ∧
    (kap ^ 2 - kap) / r ^ 2 ≤ (abk + 1 / 2) ^ 2 / rho ^ 2 := by
  have habk : 0 ≤ abk := by grind
  have hkap_sq : kap ^ 2 ≤ abk ^ 2 := by
    have p := OrderedRing.mul_nonneg (show 0 ≤ abk - kap by grind) (show 0 ≤ abk + kap by grind)
    grind
  have hnum_pos : 0 ≤ (abk + 1 / 2) ^ 2 := sq_nonneg_k (abk + 1 / 2)
  have h1 : kap ^ 2 + kap ≤ (abk + 1 / 2) ^ 2 := by grind
  have h2 : kap ^ 2 - kap ≤ (abk + 1 / 2) ^ 2 := by grind
  have hr_pos : 0 < r := by grind
  have hrho2 : 0 < rho ^ 2 := sq_pos_k hrho
  have hr2 : 0 < r ^ 2 := sq_pos_k hr_pos
  have hrr : rho ^ 2 ≤ r ^ 2 := by
    have p := OrderedRing.mul_nonneg (show 0 ≤ r - rho by grind) (show 0 ≤ r + rho by grind)
    grind
  have hstep : ∀ num : K, num ≤ (abk + 1 / 2) ^ 2 → num / r ^ 2 ≤ (abk + 1 / 2) ^ 2 / rho ^ 2 := by
    intro num hnum
    have p1 := OrderedRing.mul_nonneg hnum_pos (show 0 ≤ r ^ 2 - rho ^ 2 by grind)
    have p2 := OrderedRing.mul_nonneg (show 0 ≤ (abk + 1 / 2) ^ 2 - num by grind) (Std.le_of_lt hrho2)
    have hnum_nn : 0 ≤ (abk + 1 / 2) ^ 2 * r ^ 2 - num * rho ^ 2 := by grind
    have hgap : (abk + 1 / 2) ^ 2 / rho ^ 2 - num / r ^ 2 =
        ((abk + 1 / 2) ^ 2 * r ^ 2 - num * rho ^ 2) / (r ^ 2 * rho ^ 2) := by
      have hne1 : r ^ 2 ≠ 0 := by grind
      have hne2 : rho ^ 2 ≠ 0 := by grind
      grind
    have hdiv := div_nonneg_k hnum_nn (OrderedRing.mul_pos hr2 hrho2)
    grind
  exact ⟨hstep _ h1, hstep _ h2⟩

/-- 5b. Single-band quadratic Berezin violation constant: `2 * sqrt(3) / pi > 1`
    whenever `s^2 = 3`, `s > 0`, and `0 < pi < 355 / 113`. -/
theorem thin_annulus_single_band_exceeds_one (s pi : K)
    (hs : 0 < s) (hs2 : s ^ 2 = 3) (hpi0 : 0 < pi) (hpi : pi < 355 / 113) :
    1 < 2 * s / pi := by
  have h2s_gt : 355 / 113 < 2 * s := by
    have h355 : (0 : K) < 355 / 113 := div_pos_k (by grind) (by grind)
    have h2s : 0 < 2 * s := by grind
    have hsq : (355 / 113 : K) ^ 2 < (2 * s) ^ 2 := by
      have hgap : (2 * s) ^ 2 - (355 / 113 : K) ^ 2 = 27203 / 12769 := by
        have h4s : (2 * s) ^ 2 = 12 := by grind
        rw [h4s]; grind
      have hp := div_pos_k (by grind : (0 : K) < 27203) (by grind : (0 : K) < 12769)
      grind
    exact lt_of_sq_lt_sq h355 h2s hsq
  have hgap : 2 * s / pi - 1 = (2 * s - pi) / pi := by
    have hne : pi ≠ 0 := by grind
    grind
  have hdiv := div_pos_k (by grind : 0 < 2 * s - pi) hpi0
  grind

/-- 6. Pointwise Karlin single-sign-change inequality (Theorem 2c):
    if `g <= 0` when `w >= 1` and `g >= 0` when `w <= 1`, then `(w - 1) * g <= 0`. -/
theorem karlin_pointwise_nonpos (w g : K)
    (h1 : 1 ≤ w → g ≤ 0) (h2 : w ≤ 1 → 0 ≤ g) :
    (w - 1) * g ≤ 0 := by
  rcases le_total_k 1 w with hw | hw
  · have hg := h1 hw
    have := OrderedRing.mul_nonneg (show 0 ≤ w - 1 by grind) (show 0 ≤ -g by grind)
    grind
  · have hg := h2 hw
    have := OrderedRing.mul_nonneg (show 0 ≤ 1 - w by grind) hg
    grind

end GrapheneDirac
