# Challenge 61: `Pi_338` Integer 24x24 Transition Matrix (Research Gap B4)

## Goal

Close gap B4: explicitly construct the integer transition matrix
`B in GL(24, Z)` intertwining the analytic `Pi_k` Frobenius basis (4D
transcendental block) plus 20 algebraic `E_8(-1)^2 + U^2` directions with the
canonical Mukai/Aspinwall-Morrison basis of `Gamma^{4,20} = U^4 + E_8(-1)^2`,
or precisely identify the residual obstruction.

## Method

1. Build the corrected integer Gepner block `T_Gepner_int` as the
   Galois-closed cyclotomic direct sum

   ```text
   T_Gepner_int = (Phi_5)^{x2} (+) Phi_10 (+) Phi_2 (+) I_{11}
   ```

   on `Z^{24}`, where the multiplicities of `Phi_5` (degree 4), `Phi_10`
   (degree 4), `Phi_2` (degree 1) match the C57 PF index multiset
   `{1/5: 2, 1/10: 1, 1/2: 1}`. Verify `T^10 = I` exactly and minimal order
   exactly `10`.

2. Construct the AM B-field shift as a 24x24 integer matrix acting as
   `exp(B)` on Mukai vectors, with `B` a minimal integer H^2 class. Sign
   convention chosen so that `exp(B)` preserves the `+1` U-pairing
   convention used in our `Gamma^{4,20}` Gram (reduces to standard Mukai by
   `s -> -s`).

3. For the 4D transcendental block, build `T_LCS_an` analytically in the
   `Pi_k` basis as the unipotent `(2 pi i)^{k-j}/(k-j)!` matrix, take
   `T_Gepner_an` as `diag(zeta_5, zeta_5, zeta_10, -1)` from C57 RK4
   eigenvalues, and `T_conifold_an = (T_LCS_an T_Gepner_an)^{-1}` from the
   loop relation.

4. Search for `B_4 in GL(4, Z)` intertwining `T_Gepner_an` with an integer
   4x4 block via characteristic-polynomial integrality test. Failing that,
   document the structural obstruction.

5. Block-diagonal assembly `B = B_4 (+) I_{20}`; if `B_4` not available, fall
   back to the AM B-field shift alone.

6. Verify `det(B) = +/- 1`, `B^T G B = G`, and integrality of
   `B^{-1} T_a B` for `a in {LCS, conifold, Gepner_an}`.

## Results

| Sub-step | Status |
|---|---|
| `Gamma^{4,20}` Gram constructed (C44) | yes |
| `T_Gepner_int` 24x24 Galois-closed integer block built | yes |
| `T_Gepner_int^{10} = I` (exact integer arithmetic) | yes |
| Minimal order = 10 verified | yes |
| AM B-field shift constructed (24x24 integer) | yes |
| AM B-field shift preserves Gram (max dev = 0) | yes |
| AM B-field shift has `det = +1` | yes |
| 4D analytic `T_Gepner_an` characteristic polynomial integer | **no** |
| `B_4 in GL(4, Z)` exists | **no** (Galois obstruction) |
| `B^{-1} T_a B` integer for `a in {LCS, conifold, Gepner_an}` | **no** |
| `Pi_338` certified | **no** |

## Key findings

1. **Galois-closure obstruction.** The 4D analytic Gepner spectrum
   `{zeta_5 (mult 2), zeta_10, -1}` is not closed under
   `Gal(Q(zeta_10) / Q)`. Its characteristic polynomial has irrational
   coefficients (numerically: leading coefficient sequence
   `[1, -0.427-2.49i, -2.85, -0.427+2.49i, 1]`), so no `B_4 in GL(4, Z)`
   can be conjugate to it. The 4D transcendental block alone CANNOT be
   integerized.

2. **Galois closure forces lattice action on H^2.** The Galois orbits of
   `zeta_5` (size 4) and `zeta_10` (size 4) must be carried by additional
   dimensions of the Mukai lattice, specifically by Z_10 sub-actions on the
   `E_8(-1)^2 + U^2` algebraic block. This contradicts the simplification
   "algebraic block = identity under T_Gepner". (T_LCS and T_conifold do
   remain trivially integer on the algebraic block: T_LCS is unipotent and
   T_conifold is rank-1 Picard-Lefschetz reflection, both preserving
   algebraic cycles pointwise.)

3. **Reduction of the residual gap.** C57 reduced the obstruction to
   "finite integer linear algebra + AM B-field shift". C61 confirms the
   B-field shift is buildable and integer-coherent, but EXPOSES that the
   missing source data is not the B-field convention; it is the explicit
   Z_10 lattice action of the (3)^2(8) Gepner symmetry on
   `E_8(-1)^2 + U^2`. This data lives in the FSW Gepner-fixed-point
   tables (hep-th/9912208 Section 4) which were not located in the C50
   specialist-source search.

## Verdict

```text
PI338_NOT_CERTIFIED_OBSTRUCTION_PRECISELY_IDENTIFIED
```

`Pi_338` is **not certified**. The C57 blocker downgrade is sharpened: the
finite linear-algebra step is genuine, but it requires the explicit Z_10
lattice action data on `E_8(-1)^2 + U^2` for the (3)^2(8) Gepner point that
is not in the imported AM / Klemm-Theisen / Doran-Morgan corpus.

## Required report (under 400 words)

(a) **Was B constructed integer-coherently?** No. The AM B-field shift on
    its own is a 24x24 integer unimodular Gram-preserving isometry, but
    it does not intertwine the analytic monodromies with the integer 24x24
    Gepner block. The 4x4 alignment `B_4` cannot be constructed because
    the 4D analytic Gepner spectrum is not Galois-closed.

(b) **Integer rank and Det(B).** Rank `24`, determinant `+1`. (The
    fall-back B is the AM B-field shift only.)

(c) **Verdict.** `Pi_338` is not certified. Residual obstruction precisely
    identified: Galois-closure incompatibility of the 4D analytic Pi_k
    spectrum with any integer 4x4 matrix. The fix requires an explicit
    Z_10 lattice action on `E_8(-1)^2 + U^2` from the FSW Gepner-fixed-
    point tables (hep-th/9912208 Section 4); the AM B-field shift formula
    is not the missing ingredient.

## Implication for the broader program

The C57 partial-positive on the Picard-Lefschetz rank gate stands. The
arithmetic statement "phi/2 in three independent observables" (C56, C58,
C59) is unaffected. The remaining obstruction to certifying the absolute
raw `f_grav(N, alpha)` Witten integral is now diagnosed at the precise
level of missing source data, not at the level of structural impossibility.

## Run

```powershell
python code\61_pi338_integer_transition_matrix.py
```

## Output

- `code/61_pi338_integer_transition_matrix.json`
