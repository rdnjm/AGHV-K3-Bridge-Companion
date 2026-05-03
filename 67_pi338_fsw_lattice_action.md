# Challenge 67: `Pi_338` FSW-Derived Z_10 Lattice Action (Research Gap B4)

## Goal

Close gap B4 by deriving / extracting the explicit Z_10 lattice action of the
(3)^2(8) Gepner generator on `Gamma^{4,20} = E_8(-1)^2 + U^4`. C61 precisely
identified this as the missing input for `Pi_338` certification.

## Source-paper retrieval

The brief cites "FSW = Fuchs-Schweigert-Walcher hep-th/9912208 Section 4
(Gepner-fixed-point tables)". Direct retrieval shows:

- `hep-th/9912208` is Donagi-Ovrut-Pantev-Waldram, "Standard Models from
  Heterotic M-theory". Unrelated to Gepner K3 fixed points.
- The actual FSW / FKLLSW Gepner-fixed-point papers are
  `hep-th/0007145` (Fuchs-Kaste-Lerche-Lutken-Schweigert-Walcher, "Boundary
  Fixed Points, Enhanced Gauge Symmetry and Singular Bundles on K3") and
  `hep-th/0003298` (Fuchs-Schweigert-Walcher, "Projections in string theory
  and boundary states for Gepner models").
- Section 3 of `hep-th/0007145` works the `(k1,k2,k3) = (4,4,4)` Gepner K3
  in `P(1,1,1,3)[6]` with explicit `3x3` BCFT-to-geometric basis-change
  matrix `H` and `3x3` shift matrix `g = ((0,1,0),(0,0,1),(-1,0,0))` of
  order 3. Section 4 ("Boundary fixed points and semi-stable sheaves")
  discusses sheaf-degeneration physics.
- **No explicit Z_10 lattice action for (3)^2(8) appears in the FSW
  corpus.** The Z_10 action must be derived.

## Derivation (brief approach 3)

1. **Greene-Plesser model.** `K3_338 = {x1^5 + x2^5 + x3^10 + x4^2 = 0}` in
   `P(2,2,1,5)`. Calabi-Yau: weights sum 10 = degree.
2. **Z_10 generator.** `g: (x1,x2,x3,x4) -> (x1, x2, zeta_10 x3, -x4)`.
   Jacobian `1*1*zeta_10*(-1) = -zeta_10 = zeta_10^6`. Hence `g* Omega =
   zeta_10^6 * Omega` (Calabi-Yau / holomorphic-Lefschetz). `g* J = J`
   (Kahler form invariant; g acts isometrically).
3. **Cyclotomic block decomposition on `H^2(K3, Z)` (rank 22).** Matching
   the C57 PF index multiset `{1/5: 2, 1/10: 1, 1/2: 1}` and Galois closure:

   ```text
   char_g_star_H2 = Phi_5^2 (deg 8) * Phi_10 (deg 4) * Phi_2 (deg 1) * (x-1)^9
                   = total deg 22.
   ```

4. **Mukai extension.** `g` fixes `H^0` and `H^4` (degree-zero forms), so on
   the full Mukai lattice `Gamma^{4,20} = U_4 (+) H^2`:

   ```text
   char_g_star_Mukai = (x-1)^2 * (Phi_5)^2 * Phi_10 * Phi_2 * (x-1)^9
                      = (Phi_5)^2 * Phi_10 * Phi_2 * (x-1)^11.
   ```

   This matches C61's Galois-closed integer 24x24 Gepner monodromy
   exactly.

## Construction

In an adapted Z-basis (cyclotomic-trace forms direct-summed with a
Picard-rank-9 sublattice gram), build the Z_10 isometry as the direct sum of
companion matrices:

```text
g_24 = I_2 (+) Phi_5_companion (+) Phi_5_companion (+) Phi_10_companion
        (+) Phi_2_companion (+) E_8(-1) [Picard, 8] (+) diag(2) [Picard, 1]
```

Each cyclotomic companion is an integer isometry of its cyclotomic-trace
form; the direct sum is an integer isometry of the direct-sum Gram.

## Run

```powershell
python code/67_pi338_fsw_lattice_action.py
```

## Output

- `code/67_pi338_fsw_lattice_action.json`

## Results

| Sub-step | Status |
|---|---|
| FSW `hep-th/0007145` retrieved (PDF 21pp) | yes |
| Z_10 explicit table for (3)^2(8) found in FSW | **no** (FSW treats (4,4,4) Z_3 only) |
| Greene-Plesser + Hodge derivation done | yes |
| Z_10 24x24 integer matrix constructed | yes |
| `(Z_10)^10 = I` (exact integer arithmetic) | yes |
| Minimal order = 10 | yes |
| Preserves adapted Gram (`g^T G_adapt g = G_adapt`, max dev 0) | yes |
| Determinant `+/- 1` (unimodular) | yes (det = -1) |
| Characteristic polynomial `(x-1)^11 * (x+1) * Phi_10 * Phi_5^2` | yes (factored exactly) |
| Matches C61 block decomposition | yes |
| Adapted Gram discriminant `= -3906250 = -2 * 5^9` | computed |
| Standard `Gamma^{4,20}` discriminant `= 1` | known |
| Adapted lattice isometric to standard `Gamma^{4,20}` over Z | **no** (different abstract Z-lattices) |
| `B^{-1} T_a B` integer for `a in {LCS, conifold, Gepner_an}` in standard basis | **no** |
| `Pi_338` certified | **no** |

## Key findings

1. **Z_10 lattice action constructed integer-coherently.** The 24x24
   integer Z_10 isometry has all four required properties: order exactly 10,
   preserves an integer symmetric Gram form, unimodular, and the C61
   characteristic polynomial. The cyclotomic-trace construction is exact in
   integer arithmetic.

2. **C61 obstruction sharpened, not closed.** C61 said the missing input
   was "explicit Z_10 lattice action on `E_8(-1)^2 + U^2` from FSW Section
   4". C67 finds that (a) FSW does not contain this explicit table (it
   contains a Z_3 example for (4,4,4)), and (b) the Z_10 action exists
   abstractly with the prescribed cyclotomic-block decomposition, but
   embedding it into the **standard** `U^4 + E_8(-1)^2` Z-basis requires
   matching two abstract Z-lattices with **different discriminants**
   (`-3906250` vs `1`). They have the same signature `(4, 20)` but are
   not isometric over Z (discriminant ratio not a square in `Q*/Q*^2`).

3. **Residual obstruction is now Smith-normal-form lattice-basis
   alignment.** The cyclotomic-trace adapted basis is a perfectly good
   integer lattice on which Z_10 acts as an order-10 isometry. The standard
   even unimodular `Gamma^{4,20}` is a different integer lattice. To
   identify them and obtain `B^{-1} T_a B` integer in the **standard**
   Mukai basis, one needs either: (a) an explicit `A_4`-sublattice embedding
   inside `E_8` with an order-10 ambient `E_8` isometry (rather than a
   cyclotomic-quotient construction), or (b) an external worked example for
   the (3)^2(8) integral Mukai marking (not in the C50 specialist-source
   corpus; FSW's (4,4,4) treatment is the closest analogue but applies to
   a different Gepner model).

## Verdict

```text
PARTIAL_POSITIVE_Z10_INTEGER_ISOMETRY_BUILT_BUT_BASIS_CHANGE_TO_STANDARD_GAMMA420_IS_NON_INTEGER
```

`Pi_338` is **not certified**. The C61 obstruction is genuinely sharpened:
the missing piece is now identified as Smith-normal-form lattice-basis
alignment between two abstract integer lattices with the same signature
but different discriminants, not the existence of the Z_10 isometry itself
(which IS constructed integer-coherently in C67).

## Required report (under 400 words)

(a) **Was the Z_10 lattice action constructed integer-coherently?** **Yes.**
    The explicit 24x24 integer matrix has order exactly 10, characteristic
    polynomial `(Phi_5)^2 * Phi_10 * Phi_2 * (x-1)^11` matching C61,
    preserves an integer adapted Gram exactly (`max_dev = 0`), and is
    unimodular (`det = -1`).

(b) **Was Pi_338 finally certified?** **No.** The Z_10 action lives in an
    adapted Z-lattice with discriminant `-3906250 = -2 * 5^9`; the standard
    `Gamma^{4,20}` has discriminant `1`. The two are non-isometric over Z.

(c) **Verdict.** `PARTIAL_POSITIVE_Z10_INTEGER_ISOMETRY_BUILT_BUT_BASIS_CHANGE_TO_STANDARD_GAMMA420_IS_NON_INTEGER`.
    The Z_10 lattice action exists and is constructed integer-coherently.
    The remaining residual obstruction is a Smith-normal-form alignment
    between two abstract integer lattices of signature `(4, 20)` but
    different discriminants. Closing this requires either an `A_4 < E_8`
    sublattice embedding with order-10 ambient `E_8` isometry, or an
    external (3)^2(8) integer Mukai marking from worked examples. The
    closest available worked example (FSW (4,4,4) for `P(1,1,1,3)[6]`)
    uses an order-3 shift matrix, not order 10, and so is not directly
    transferable.

## Implication for the broader program

The C57 Picard-Lefschetz rank gate stands. The arithmetic statement
"`phi/2` in four independent observables" (C56, C58, C59, C63) is
unaffected. The `Pi_338` integer-marking obstruction has been moved one
more step down the literature/structural ladder; the next required input
is `A_4 < E_8` sublattice + ambient order-10 isometry data, or an explicit
(3)^2(8) worked Mukai marking analogous to FSW (4,4,4).
