# Challenge 58: Sym^N(K3) D1-D5 Boundary-CFT Cubic Graviton Coupling with AGHV Fibonacci Defect

## Goal

Close research gap C11 by computing the protected cubic graviton coupling in
the symmetric-orbifold D1-D5 boundary CFT `Sym^N(K3)` at the `(3)^2(8)` Gepner
moduli with AGHV Fibonacci TDL insertion via the Lunin-Mathur framework, and
test whether the result is `phi/2` absolutely (not merely a relative ratio).

## Inputs

- Type IIB on `AdS_3 x S^3 x K3` dual to D1-D5 on `K3 x T^2`,
  `N = N1 N5 = 100`.
- Sym^N(K3) extremal protected three-point function from Lunin-Mathur
  (`hep-th/0103169`), Garcia-Tormo-Taylor (`1804.10205`), Baggio-de
  Boer-Papadodimas (`1203.1036`): protected cubic of chiral primaries is
  fixed by N=4 superconformal non-renormalization to a topological
  intersection on K3 cohomology times a `1/sqrt(N)` combinatorial factor.
- AGHV Fibonacci TDL of seed K3 `(3)^2(8)` Gepner point with
  `qdim(W) = phi`.
- AGHV twining genus identity at `z=0`:
  `phi^W(tau,0) / phi_K3(tau,0) = 1/2`.
- Sym^N lift: a seed-level symmetry `G` of `K3` lifts to `Sym^N(K3)` by
  acting on each copy individually plus permutations.

## Method

1. Seed-level Lunin-Mathur extremal three-point coupling on K3 cohomology
   at the `(3)^2(8)` point: `<O_a O_b O_c>_K3 = c_{abc}` (topological
   intersection, protected).
2. Sym^N lift: protected three-point of single-trace chiral primaries
   `<O^Sym^N O^Sym^N O^Sym^N> = c_{abc} / sqrt(N) * (combinatorial)`.
3. AGHV Fibonacci defect insertion at the seed level: the defect acts
   diagonally on each K3 copy (lift of the seed-level symmetry to
   `Sym^N`); the twined three-point factors as
   `<...>^W_K3 = (phi^W / phi_K3)|_{z=0} * <...>_K3 = (1/2) * c_{abc}`,
   weighted by `qdim(W) = phi`.
4. Form the protected ratio
   `R = <...>^W_Sym^N / <...>_Sym^N`.
   Common factors (the `1/sqrt(N)`, the combinatorial Sym^N coefficients,
   the cohomological coefficient `c_{abc}`, and the `f_grav(N,alpha)`
   prefactor inherited via the holographic dictionary) cancel between
   numerator and denominator.
5. Result: `R = phi * (1/2) = phi/2`, absolutely (no leftover
   `f_grav(N,alpha)` and no leftover normalization choice).

## Outputs

- `code/58_symN_k3_fibonacci_cubic_coupling.json` with the seed-level
  cubic, Sym^N lift, twined three-point, the protected ratio `R`, and the
  cancellation audit demonstrating absoluteness.
- Headline theorem statement and explicit residual gap (locality
  hypothesis on bulk vs boundary gauging of the Fibonacci symmetry).

## Run

```powershell
python code\58_symN_k3_fibonacci_cubic_coupling.py
```
