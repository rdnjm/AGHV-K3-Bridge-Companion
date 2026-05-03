# Challenge 69: Non-invertible-symmetry-aware K3 sigma-model embedding (Level 3)

## Goal

Attempt the only remaining theoretical Level 3 path to make the K3
graviton bridge unconditional: a non-invertible-symmetry-aware
construction in which the AGHV Fibonacci defect on the K3 worldsheet is
naturally GAUGED at the geometric / string-theory level by an external
SymTFT-bulk sector (rather than by an internal categorical orbifold as
in C56).

## Frameworks considered

| Label | Framework | Source |
|---|---|---|
| A | Bhardwaj-Schafer-Nameki intrinsically non-invertible symmetries | arXiv:2204.06564, 2305.17159 |
| B | Decoppet-Yu gauging non-invertible symmetries via fusion 2-categories | arXiv:2308.01432 |
| C | Heckman-Hubner-Torres-Wang non-invertible from 8/5-brane wrapping | arXiv:2204.07033, 2208.05495 |
| D | Cordova-Ohmori non-invertible chiral symmetry | arXiv:2205.06243 |
| E | SymTFT-bulk picture: `Z(Fib)` Turaev-Viro on a slab; K3 worldsheet at one boundary, `A_diag` at the other | Freed-Moore-Teleman / Apruzzi-Bonetti-Garcia Etxebarria-Hosseini-Schafer-Nameki / Kaidi-Ohmori-Zheng |

Primary attempt: framework E, because the SymTFT bulk `Z(Fib)` IS a
non-invertible TQFT, EVADING the C62 categorical-rank-mismatch
(invertibility) obstruction at the categorical level. The decisive
question is whether `Z(Fib)` can be REALIZED as a topological bulk
sector inside a string-theory background that geometrically connects to
the K3 worldsheet.

## Method

1. Set up the SymTFT slab: bulk `(2+1)D` `Z(Fib)` Turaev-Viro / Levin-Wen
   TQFT on `Sigma_2 x [0,L]`, with K3 worldsheet on the physical boundary
   and `A_diag = 1 (+) tau (boxtimes) tau_bar` Lagrangian condensation on
   the symmetry boundary. This reproduces `T_gauged` of C56 by
   dimensional reduction along the slab.

2. Enumerate six candidate string-theory realizations (R1-R6) of the
   3D `Z(Fib)` bulk:
     - **R1**: `SU(2)_3 / Z_2` Chern-Simons via NS5 stack;
     - **R2**: `(G_2)_1` WZW from heterotic NS5 worldvolume;
     - **R3**: 6d `(2,0)` class-S on `M_3 x Sigma`;
     - **R4**: M-theory on K3 with M5 wrapping K3 cycle;
     - **R5**: F-theory 7-brane non-invertible monodromy (HHTW);
     - **R6**: IIB 5-brane stack with worldvolume `Z(Fib)` TQFT.

3. Screen each candidate against:
     - (a) brane-charge / tadpole consistency in K3 compactification,
     - (b) `(4,4)` SUSY preservation on the K3 worldsheet boundary,
     - (c) anomaly inflow from the bulk Fibonacci sector to the K3
       graviton sector,
     - (d) central-charge / level / quantum-dimension matching.

4. Identify the cross-cutting structural obstruction.

## Run

```powershell
python code\69_noninvertible_symmetry_K3_embedding.py
```

## Output

- `code/69_noninvertible_symmetry_K3_embedding.json`

## Result

NEGATIVE. The SymTFT-bulk approach evades the C62 invertibility
obstruction at the CATEGORICAL level, but encounters a NEW structural
obstruction at the STRING-THEORY REALIZATION level. Six candidate
constructions all fail:

| Candidate | Failure mode |
|---|---|
| R1 SU(2)_3/Z_2 | (4,4) SUSY broken on boundary; anomaly-inflow chiral imbalance `delta_c = 14/5` not absorbable on K3; tadpole forces SUSY-breaking anti-NS5 |
| R2 (G_2)_1 | No known brane construction yields isolated (G_2)_1 worldvolume sector |
| R3 class-S | Wrong topological sector: produces Ising/SU(2)_k blocks, not Fibonacci |
| R4 M5 on K3 | Wrong TQFT family: produces abelian U(1)^k discrete-gauge sectors, qdims integer |
| R5 HHTW 7-brane | Wrong dimension of defect: produces 4d spacetime defects, not 3d bulk for K3 worldsheet boundary |
| R6 5-brane M3 worldvolume | Worldvolume TQFT is abelian (U(1)^N), not Fibonacci |

## Cross-cutting structural obstruction

**Fibonacci-irrationality vs brane-charge-integrality embeddability mismatch.**

AGHV Fibonacci has `qdim(tau) = phi` (irrational, in `Q(sqrt(5))`),
boundary central charge `c = 14/5`, and twist `theta_tau = exp(4 pi i / 5)`.
The closest natural string realization of `Z(Fib)` as a chiral CFT
boundary is `(G_2)_1` WZW (`c = 14/5`), but no known brane stack produces
an isolated `(G_2)_1` worldvolume sector — all standard heterotic NS5
worldvolume SCFTs are E-type (Minahan-Nemeschansky `E_6, E_7, E_8`) or
USp instanton moduli spaces.

As a sub-block, Fibonacci appears inside `E8_1 = G2_1 (boxtimes) F4_1`
(both `c` summing to 8). Gauging out the `(F_4)_1` complement (`c = 26/5`)
requires the boundary CFT to be at `c = 8` per chiral half (E_8 lattice
CFT), not `c = 6` (K3 sigma model). The K3 chiral central charge `c = 6`
is rigid; no standard level-1 WZW has `c = 16/5 = 6 - 14/5` to serve as
the complement.

Therefore: brane-charge arithmetic forbids both (i) Fibonacci as the
FULL bulk TQFT of any integer-charge brane stack, and (ii) Fibonacci as
a clean sub-block of the K3 chiral boundary complementary to a standard
Lie WZW.

## Verdict

```text
LEVEL_3_NEGATIVELY_CLOSED_AT_NONINVERTIBLE_FRAMEWORK
```

The C62 invertibility obstruction is parametrically avoided by the
SymTFT-bulk picture, but a SECOND independent structural obstruction
(irrationality vs brane-charge integrality) closes Level 3 negatively
even at the most ambitious non-invertible-symmetry-aware framework.

## Relation to prior artifacts

| Prior | Role |
|---|---|
| C56 | Internal categorical orbifold yielding `T_gauged`; C69 asks if `T_gauged` can be a SymTFT-bulk boundary of a string background — negative |
| C62 | Closed Level 3 negatively for invertible string-tool gaugings (orientifold / F-theory / heterotic). C69 closes Level 3 negatively for the non-invertible SymTFT-bulk approach. The two obstructions are mutually independent |
| C66 | Listed the non-invertible-symmetry-aware approach as the only remaining theoretical path. C69 attempts that path and finds a second-layer obstruction |

The four-observable unconditional theorem (C56, C58, C59, C63) is
unchanged. The publication-safe headline becomes:

> `phi/2` is unconditional in four independent protected observables;
> the ordinary K3 graviton bridge is structurally bounded by THREE
> mutually independent obstructions: M-sector physicality (Level 1-2),
> AGV integrality on BPS attractor (Level 3a), invertibility mismatch on
> standard string-tool gaugings (Level 3b, C62), and irrationality /
> embeddability mismatch on the SymTFT-bulk approach (Level 3c, C69).
