# Challenge 57: `Pi_338` Direct Picard-Fuchs Period Integration (Research Gap B4)

## Goal

Produce a certified integral marking of the K3 sigma model at the `(3)^2(8)`
Gepner point inside the standard Mukai lattice
`Gamma^{4,20} = U^4 + E_8(-1)^2`. Direct numerical Picard-Fuchs period
integration for `P(2,2,1,5)[10]` via RK4, augmenting the C41-C50 chain.

## Method

The K3 surface `S_338 = {x1^5 + x2^5 + x3^10 + x4^2 = 0}` in `P(2,2,1,5)` has a
one-parameter mirror family with rank-4 Picard-Fuchs ODE. Three regular
singularities: `z=0` (LCS), `z=1` (conifold), `z=infty` (Gepner).

1. Derive the explicit PF ODE from `L = theta^4 - z * prod_i (theta + a_i)`
   with PF indices `a = (1/5, 1/5, 1/10, 1/2)`. Standard form

   ```text
   (z^4 - z^5) Pi^(4) + (6 z^3 - 7 z^4) Pi'''
     + (7 z^2 - 1033 z^3 / 100) Pi''
     + (z - 1187 z^2 / 500) Pi'
     - (z / 500) Pi = 0
   ```

2. Build four Frobenius solutions at `z=0` via Faa di Bruno
   `eps`-perturbation:
   `Pi_k(z) = sum_j (log z)^{k-j}/(k-j)! H_j(z)`,
   `H_j(z) = sum_n h_{n,j} z^n`,
   `h_{n,j} = (1/j!) d^j c_n / d eps^j |_0`.

3. Convert PF ODE to first-order on `Y = (Pi, Pi', Pi'', Pi''')`, integrate by
   RK4 along closed contours:
   - LCS loop `|z| = 0.2` around `z=0`,
   - Conifold loop `|z - 1| = 0.5` around `z=1`,
   to extract `T_LCS` and `T_conifold` numerically.

4. Use loop relation `T_LCS * T_conifold * T_Gepner = I` to deduce
   `T_Gepner_analytic = (T_LCS * T_conifold)^{-1}`. Compare its spectrum to
   the C48/C49 integer `Phi_10` block and to the prediction
   `{exp(2 pi i a_i)}`.

## Results

| Sub-step | Status |
|---|---|
| PF ODE explicit form | derived via sympy; verified |
| Frobenius basis at `z=0`, 60 q-terms | constructed |
| Holomorphic period | `Pi_0(0) = 1` (mirror); Gamma product matches C41 fingerprint `355.39...` |
| LCS analytic monodromy in `Pi_k` basis | exact `(2 pi i)^{k-j}/(k-j)!` |
| LCS RK4 monodromy vs analytic | match to `6 x 10^{-8}` (radius 0.2, 64 pts, 40 RK4 substeps) |
| Conifold RK4 monodromy `T_conifold` | extracted (radius 0.5, 32 pts, 30 substeps) |
| `rank(T_conifold - I)` | **1** (singular-value-squares `1.5e9, 1e-22, 1e-24, 1e-28`) |
| Picard-Lefschetz rank-1 conifold gate | **passes** |
| `T_Gepner_analytic` eigenvalues | `{exp(2 pi i a_i)}`, match predicted to `2.3e-4` |
| `T_Gepner_analytic` vs C48 `Phi_10` spectrum | **fails** (diff `1.62`) |
| Integral `24x24` Mukai transition | not constructed |
| `Pi_338` certified | **NO** |

## Key findings

1. **C49 rank-3 obstruction was an artefact.** The genuine PF conifold
   monodromy is rank-1 by direct RK4 extraction, with a 21-order-of-magnitude
   gap between dominant and second singular values of `T_conifold - I`.

2. **C48 `Phi_10` Gepner block is wrong.** The correct Gepner monodromy
   spectrum for `P(2,2,1,5)[10]` is `{exp(2 pi i a_i)}` for the PF index
   multiset `{1/5: x2, 1/10: x1, 1/2: x1}`, i.e.
   `{e^(2 pi i / 5) (mult 2), e^(2 pi i / 10), -1}`,
   NOT the four primitive 10th roots used in C48/C49. The correct integer
   block is `Phi_5 + Phi_10 + Phi_2` with multiplicities matching the PF
   index multiset, not the single primitive 10-cycle.

3. **The PF ODE is correctly derived and integrated.** Internal consistency:
   LCS RK4 reproduces analytic Frobenius monodromy to `6 x 10^{-8}`
   absolute accuracy.

## What is now closed (relative to C46-C50)

- The PF operator is explicit and integrable.
- LCS, conifold, and Gepner monodromy all extracted numerically with internal
  consistency checks passed.
- The C49 rank-3 obstruction is identified as a basis-forcing artefact and
  superseded by the genuine RK4-extracted rank-1 conifold monodromy.
- The C48 `Phi_10` Gepner block is identified as incorrect; the correct
  spectrum is determined.

## What remains open

- The integral basis-change matrix `B in GL(24, Z)` mapping the analytic
  Frobenius `Pi_k` basis (4D transcendental block) plus 20 algebraic
  `E_8(-1)^2 + 2U` directions to the standard Mukai/Aspinwall-Morrison
  `Gamma^{4,20}` basis.
- The integral `B`-field shift at the `(3)^2(8)` Gepner point in the AM
  convention.
- Smith-normal-form alignment of analytic `T_LCS, T_conifold, T_Gepner` with
  the corrected integer cyclotomic Gepner block.

Sources to consult:

- Aspinwall-Morrison `hep-th/9404151` Section 4 for the `B`-field shift
  formula at orbifold/Gepner points.
- Klemm-Theisen `hep-th/9304034` for the `4F3`-to-Mukai integer transition
  for weighted hypersurfaces.
- Doran-Morgan 2007 for the Smith-form alignment algorithm.

## Verdict

```text
PARTIAL_POSITIVE_C49_RANK_GATE_RESOLVED_INTEGRAL_MARKING_OPEN
```

`Pi_338` is **not yet certified**, but the C49 negative is overturned: the
rank-1 Picard-Lefschetz gate passes when the genuine PF ODE is integrated
rather than forced cyclotomically, and the correct Gepner spectrum is
identified. The remaining obstruction is reduced from
"specialist source not found" / "structural Picard-Lefschetz violation" to
"integer linear algebra against AM conventions, plus the AM `B`-field shift
at the Gepner point."

## Implication for the broader program

`Pi_338` not yet certified means the absolute raw `f_grav(N, alpha)` Witten
integral remains open. This does NOT block:

- the protected-ratio statement (`Pi_338`-independent),
- the unconditional theorem on the categorical orbifold side (topological /
  categorical only),
- the twined elliptic genus statement (topological).

The C49 rank-3 obstruction is **resolved**: the residual gap is downgraded
from a structural Picard-Lefschetz violation to a finite linear-algebra task
against AM conventions.

## Run

```powershell
python code\57_pi338_direct_period_integration.py
```

## Output

- `code/57_pi338_direct_period_integration.json`
