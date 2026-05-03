# Challenge 62: IIB Orientifold of K3 (3)^2(8) and Fibonacci Gauging Attempt

## Goal

Close C60 "closure path 1": construct an explicit IIB orientifold of K3 at the
(3)^2(8) Gepner point whose physical graviton observable IS the A_diag-gauged
scalar `phi/2` by orientifold projection / brane-charge constraint. Closing
this would close Level 3 of the bridge upgrade for the ordinary K3 graviton
observable.

## Method

1. Identify candidate orientifold actions sigma on the (3)^2(8) Gepner K3
   from the Gepner phase-symmetry group `Z_5 x Z_5 x Z_10 x Z_2`. Three
   physically distinct Z_2 sigma's are tested:
     - `sigma_GP_x4`: spectator sign flip `x4 -> -x4`;
     - `sigma_perm`: level-(3) permutation `x1 <-> x2`;
     - `sigma_GP_x3`: level-(8) half-rotation `x3 -> -x3`.

2. Compute each sigma's action on the AGHV Fibonacci TDL `W` in Fibonacci
   MTC. Fibonacci has trivial outer automorphism group `Aut_br(Fib) = {1}`,
   so any geometric Z_2 that survives at the categorical level acts as the
   identity on `W`.

3. Compute the orientifold projection `(1 + sigma . Omega_ws . (-1)^F_L)/2`
   action on Fib-charged sectors. Check whether the M sector (Fib-charge
   tau, slot-5 marginals `w01..w14`) is projected out.

4. Check the RR tadpole / brane-charge cancellation condition: does the
   O5/D5 (or O3/O7) tadpole equation couple to the Fibonacci charge?

5. Compute the resulting slot-5 protected cubic graviton coupling in the
   orientifolded theory.

## Result

NEGATIVE. None of the three sigma candidates closes Level 3:

- All three sigmas COMMUTE with `W` in Fibonacci MTC.
- Orientifold projection commutes with Fib-charge operator and does NOT
  remove the M-sector marginals.
- RR tadpole condition is decoupled from Fib-charge (Fibonacci defect
  carries no RR charge).
- Slot-5 cubic in the orientifolded theory is the ordinary unit-normalized
  branch (~0.026), NOT `phi/2 ~ 0.809`.

## Structural Obstruction

AGHV Fibonacci 0-form symmetry is NON-INVERTIBLE (`qdim = phi`,
irrational). Geometric Z_2 orientifold actions are INVERTIBLE 0-form
symmetries. An invertible 0-form symmetry cannot implement a non-invertible
algebra-object condensation in `Z(Fib)`. The same categorical-rank mismatch
also obstructs:

- F-theory geometric monodromies (SL(2,Z) sub-groups, invertible);
- heterotic vector-bundle gaugings (E_8 x E_8 sub-Lie-groups, invertible).

## Verdict

```text
LEVEL_3_NOT_CLOSED_BY_IIB_ORIENTIFOLD
```

Path 1 of the C60 "external realization" closure paths closes negatively.
The orientifold of the ordinary K3 cannot replace the C56 internal
T_gauged construction. The remaining open closure path is to find a
string background whose internal CFT is T_gauged itself (not an
orientifold of the ordinary K3).

## Run

```powershell
python code\62_k3_orientifold_fibonacci_gauging.py
```

## Output

- `code/62_k3_orientifold_fibonacci_gauging.json`
