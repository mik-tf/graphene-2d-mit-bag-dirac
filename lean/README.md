# GrapheneDirac Lean 4 Formalization

Standalone Lean 4.36.0 library (zero Mathlib, zero `sorry`, zero custom axioms)
formalizing 11 algebraic, convexity, trigonometric, and comparison theorems used in
*Riesz means of the two-dimensional infinite-mass Dirac operator on massive disks,
cylinders, and annuli*.

## Build and verify

```bash
lake build
lake env leanchecker GrapheneDirac
```

All 11 theorems depend exclusively on the three standard Lean axioms
`[propext, Classical.choice, Quot.sound]` (recorded in `../code/out/lean_audit.txt`).
