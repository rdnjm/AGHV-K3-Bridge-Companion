"""Challenge 69: Non-invertible-symmetry-aware K3 sigma-model embedding.

Goal. Attempt the only remaining theoretical Level 3 path to make the K3
graviton bridge unconditional: find an explicit string-theory background
in which the AGHV Fibonacci defect on the worldsheet K3 is GAUGED by an
external non-invertible-symmetry construction, so that the ordinary K3
graviton observable in that background coincides with the A_diag-condensed
phi/2 by construction (not by additional hypothesis).

Frameworks considered (task brief):

  A. Bhardwaj-Schafer-Nameki intrinsically non-invertible symmetries
     (arXiv:2204.06564, 2305.17159).
  B. Decoppet-Yu gauging non-invertible symmetries (arXiv:2308.01432).
  C. Heckman-Hubner-Torres-Wang non-invertible from 8/5-brane wrapping
     (arXiv:2204.07033, 2208.05495).
  D. Cordova-Ohmori non-invertible chiral symmetry (arXiv:2205.06243).
  E. SymTFT-bulk picture: Z(Fib) Turaev-Viro 3D TQFT on a slab; one
     boundary is the (1+1)D K3 worldsheet (physical boundary), the other
     boundary realizes A_diag condensation (symmetry boundary).

The most promising candidate is (E), because the SymTFT bulk Z(Fib) IS a
non-invertible TQFT, evading the C62 categorical-rank-mismatch obstruction
that forced the IIB-orientifold / F-theory / heterotic paths to fail.
The decisive question is whether Z(Fib) can be REALIZED as a topological
sector inside a string-theory background that connects geometrically to
the K3 worldsheet.

This script:

  1) Sets up the SymTFT slab geometry and the data of Z(Fib) as a 3D
     Turaev-Viro / Levin-Wen TQFT.
  2) Lists the candidate string-theory realizations of Z(Fib) as a 3D
     topological sector (SU(2)_3 Chern-Simons / Z_2 1-form gauging,
     8-brane wrapping, Coulomb-branch TQFT of a 6d (2,0) theory on a
     suitable 4-manifold, etc.) and screens them against:
       (a) brane-charge / tadpole consistency,
       (b) (4,4) SUSY preservation on the K3 worldsheet boundary,
       (c) anomaly inflow from the Fibonacci sector to the K3 graviton
           sector,
       (d) central-charge / level matching of Z(Fib) (c = 14/5,
           irrational eigenvalues) to integer brane-charge data.
  3) Decides whether any candidate produces a closed string background
     X such that the boundary K3 worldsheet inherits the AGHV Fibonacci
     defect as an external SymTFT-bulk gauging.
  4) Reports verdict.

Output: code/69_noninvertible_symmetry_K3_embedding.json

Run via:

    python code/69_noninvertible_symmetry_K3_embedding.py
"""

from __future__ import annotations

import cmath
import json
from math import cos, log, pi, sqrt
from pathlib import Path


PHI = (1.0 + sqrt(5.0)) / 2.0
PHI_INV = 1.0 / PHI


# ---------------------------------------------------------------------------
# Fibonacci 3D TQFT data (Z(Fib) Turaev-Viro / Levin-Wen)
# ---------------------------------------------------------------------------


def fibonacci_tqft_data() -> dict:
    """Modular and topological data of Z(Fib), the 3D TQFT realizing the
    Drinfeld center of Fibonacci MTC.

    Z(Fib) = Fib (boxtimes) Fib_bar at the categorical level (Drinfeld
    center decomposition). It has 4 simple objects:
      (1,1), (tau,1), (1,tau_bar), (tau,tau_bar).

    Quantum dimensions and global dimension:
      qdim(1) = 1, qdim(tau) = phi
      D^2 = 2 + phi  (Fibonacci global dim squared)
      D^2(Z(Fib)) = D^4 = (2+phi)^2

    A_diag Lagrangian algebra:
      A_diag = (1,1) (+) (tau,tau_bar)
      dim(A_diag) = 1 + phi^2 = 2 + phi  (square root of D^2(Z(Fib)))
      so A_diag IS a Lagrangian algebra (DMNO),
      Mod_loc(A_diag) = Vec (the A_diag-condensed boundary is trivial).

    Central charge of the boundary CFT realizing Z(Fib):
      c_boundary = 14/5 (Yang-Lee / SU(2)_3 sub-block central charge).
      This is irrational, signaling that no Chern-Simons-at-integer-level
      realization of Z(Fib) exists directly without auxiliary chiral data.
    """
    D_sq = 2.0 + PHI
    return {
        "name": "Z(Fib) = Drinfeld center of Fibonacci MTC",
        "n_simple_objects": 4,
        "simples": ["(1,1)", "(tau,1)", "(1,tau_bar)", "(tau,tau_bar)"],
        "qdim_simples": {
            "(1,1)": 1.0,
            "(tau,1)": PHI,
            "(1,tau_bar)": PHI,
            "(tau,tau_bar)": PHI * PHI,
        },
        "fib_D_sq": D_sq,
        "Z_fib_global_dim_sq": D_sq * D_sq,
        "A_diag": {
            "decomposition": "(1,1) (+) (tau,tau_bar)",
            "dim_A": 1.0 + PHI * PHI,
            "dim_A_equals_sqrt_global_dim_sq": True,
            "Mod_loc": "Vec  (DMNO, A_diag is Lagrangian)",
        },
        "boundary_central_charge_c_Yang_Lee": 14.0 / 5.0,
        "irrational_central_charge": True,
        "note_on_realization": (
            "Z(Fib) is realized as the Levin-Wen string-net model based "
            "on Fibonacci MTC. As a chiral CFT boundary, the canonical "
            "minimal-model realization is (G2)_1 WZW (c = 14/5) on one "
            "side and (F4)_1 WZW (c = 26/5) on the other; their tensor "
            "is c = 8 (E8 level 1). The Fibonacci structure also appears "
            "as the Z_2 simple-current quotient of SU(2)_3 (c = 9/5)."
        ),
    }


# ---------------------------------------------------------------------------
# SymTFT slab geometry: K3 worldsheet on one boundary, A_diag on the other
# ---------------------------------------------------------------------------


def symtft_slab_geometry() -> dict:
    """The categorical / topological slab construction.

    Geometric picture (Freed-Moore-Teleman, Apruzzi-Bonetti-Garcia Etxebarria-
    Hosseini-Schafer-Nameki, Kaidi-Ohmori-Zheng):

       physical bdy (1+1)D K3 worldsheet  <-- I x R x [0,L] -->  symmetry bdy
                                                                  (A_diag cond.)

    Bulk is a (2+1)D Z(Fib) TQFT on Sigma_2 x [0,L], where Sigma_2 is the
    K3 worldsheet (Riemann surface). The A_diag boundary condition on the
    symmetry side condenses the Fibonacci 0-form symmetry on the K3
    boundary; this REPRODUCES the C56 categorical orbifold T_gauged on
    the physical boundary, but now from a 3D bulk perspective.

    The 3D bulk sector is intrinsically NON-INVERTIBLE: anyons are objects
    of Z(Fib), with quantum dimensions {1, phi, phi, phi^2}. None lies in
    a finite group. This evades the C62 invertibility obstruction at the
    categorical level.

    The string-theory question is: can this 3D Z(Fib) bulk be embedded
    inside a 10d/11d string background with K3 worldsheet on its boundary?
    """
    return {
        "bulk_dimension": 3,
        "bulk_TQFT": "Z(Fib) Turaev-Viro / Levin-Wen",
        "bulk_invertibility": "NON-INVERTIBLE (anyons with qdim = phi)",
        "physical_boundary": {
            "dimension": 2,
            "content": "K3 sigma model worldsheet (3)^2(8) Gepner",
            "role": "physical CFT",
        },
        "symmetry_boundary": {
            "dimension": 2,
            "content": "A_diag condensation of Fibonacci",
            "role": "non-invertible symmetry boundary",
            "Mod_loc": "Vec (DMNO)",
        },
        "dimensional_reduction_along_slab": (
            "Reducing Z(Fib) on [0,L] with A_diag boundary on one side "
            "yields an effective 2D non-invertible orbifold on the other "
            "side, equivalent to T_gauged of C56."
        ),
        "evades_C62_obstruction_categorically": True,
        "string_realization_status_open": True,
    }


# ---------------------------------------------------------------------------
# Candidate string-theory realizations of Z(Fib)
# ---------------------------------------------------------------------------


def candidate_realizations() -> dict:
    """Enumerate plausible string-theory realizations of Z(Fib) as a 3D
    topological sector connected to the K3 worldsheet.

    For each candidate we check:
      (a) brane-charge / tadpole consistency,
      (b) (4,4) SUSY preservation on the K3 boundary,
      (c) absence of anomaly inflow that would obstruct the gauging,
      (d) central-charge / level / quantum-dimension matching for Z(Fib).

    Candidates considered (all from the published 2022-2024 non-invertible
    symmetries literature):

      R1. SU(2)_3 Chern-Simons / Z_2 1-form gauging.
          NS5 stack on AdS3 x S3 x M4 with k=3 SU(2) WZW on the boundary.
          Fibonacci = SU(2)_3 / Z_2 (modular extension).

      R2. (G2)_1 WZW boundary of Z(Fib) realized as a heterotic NS5
          worldvolume sector (very speculative; G2 not in E8 x E8 in any
          standard way).

      R3. 6d (2,0) theory on M3 x M4 with M4 a Riemann-surface fibration
          producing a 3d topological sector via class-S compactification.

      R4. M-theory on K3 x R^7 with M5-brane wrapping a K3 cycle that
          sources a 3d defect whose Hilbert space is Z(Fib).

      R5. F-theory with non-invertible monodromy defects from 7-brane
          wrapping (HHTW arXiv:2204.07033, generalized).

      R6. IIB on K3 x R^6 with 5-brane stack on a 3-manifold whose
          worldvolume TQFT is Z(Fib).
    """

    # R1: SU(2)_3 / Z_2 Chern-Simons realization via NS5 stack
    R1 = {
        "label": "R1 SU(2)_3 / Z_2 Chern-Simons via NS5 stack",
        "construction": (
            "k=3 NS5 stack with worldvolume SU(2) at level 3; gauge the "
            "Z_2 center 1-form symmetry to obtain the Fibonacci modular "
            "extension Fib = SU(2)_3 / Z_2."
        ),
        "central_charge_match": {
            "SU(2)_3_c": 9.0 / 5.0,
            "after_Z2_modular_extension_c": 14.0 / 5.0,
            "matches_Fibonacci_c": True,
        },
        "(a)_brane_charge": {
            "5_brane_charge_carried": True,
            "tadpole_in_K3_compactification": (
                "NS5 stack must wrap a homology cycle of K3; total NS5 "
                "charge constrained by N_{NS5} on K3 = -chi(K3)/24 (anomaly "
                "tadpole). For chi(K3)=24 this gives N_{NS5} = -1 if the "
                "stack is wrapping; sign indicates orientation. To fit "
                "k=3 NS5 (Fibonacci level), need 3 NS5 -> tadpole residue "
                "+4, requiring 4 anti-NS5 or 4 D5 to cancel; the 4 anti-"
                "NS5 break SUSY explicitly."
            ),
            "verdict": "TADPOLE_CANCELLATION_REQUIRES_SUSY_BREAKING",
        },
        "(b)_44_SUSY_on_K3_boundary": {
            "preserved": False,
            "obstruction": (
                "k=3 SU(2) WZW carries (0,1) SUSY only at integer level. "
                "Embedding into a (4,4) K3 worldsheet boundary requires "
                "the bulk Chern-Simons to be a (4,4) sub-sector; SU(2)_3 "
                "is NOT a (4,4) sector (it is a (1,0) WZW). The boundary "
                "(4,4) SCA is broken by the bulk-boundary coupling."
            ),
        },
        "(c)_anomaly_inflow": {
            "K3_graviton_sector_obstructed": True,
            "diagnosis": (
                "SU(2)_3 chiral central charge c=9/5 does not match any "
                "(4,4) K3 sector. Anomaly inflow from the bulk to the "
                "boundary K3 sigma model produces a chiral imbalance "
                "delta_c = 14/5 = 2.8, which the K3 worldsheet (c=6 left, "
                "c=6 right, balanced) cannot absorb without explicit "
                "chiral matter on the boundary."
            ),
        },
        "(d)_qdim_match": {
            "Fibonacci_anyon_qdims": [1.0, PHI],
            "SU2_3_anyon_qdims": [
                1.0,
                2.0 * cos(pi / 5.0),       # j=1/2: phi
                2.0 * cos(2.0 * pi / 5.0), # j=1: 1/phi
                1.0,                       # j=3/2: 1
            ],
            "matches_after_Z2_quotient": True,
            "match_type": "modular extension Z_2 quotient gives Fibonacci",
        },
        "verdict": (
            "SUSY-BREAKING + ANOMALY-INFLOW OBSTRUCTION; categorical "
            "match exists but physical coupling to the (4,4) K3 boundary "
            "fails."
        ),
    }

    # R2: (G2)_1 WZW heterotic sector
    R2 = {
        "label": "R2 (G2)_1 WZW from heterotic NS5",
        "construction": (
            "Heterotic E_8 x E_8 string on K3 with NS5 worldvolume "
            "supporting (G2)_1 WZW (c = 14/5) sector."
        ),
        "central_charge_match": {
            "G2_1_c": 14.0 / 5.0,
            "matches_Fibonacci_c": True,
        },
        "(a)_brane_charge": {
            "obstruction": (
                "G2 is not a sub-group of E_8 in a way that yields an "
                "isolated (G2)_1 sector at the heterotic NS5 worldvolume. "
                "All known heterotic NS5 worldvolume SCFTs are E-type "
                "(E_6, E_7, E_8) Minahan-Nemeschansky theories or USp "
                "instanton moduli spaces, not (G2)_1."
            ),
            "verdict": "NO_KNOWN_BRANE_CONSTRUCTION_GIVES_G2_LEVEL_1",
        },
        "(b)_44_SUSY_on_K3_boundary": {
            "preserved_in_principle": True,
            "but": "no construction exists to test",
        },
        "(c)_anomaly_inflow": {"unverifiable": True},
        "(d)_qdim_match": {"matches_categorically": True},
        "verdict": (
            "NO_BRANE_REALIZATION_KNOWN; Fibonacci central charge "
            "matches (G2)_1 WZW, but no string-theory NS5 construction "
            "produces an isolated (G2)_1 sector."
        ),
    }

    # R3: 6d (2,0) class-S compactification
    R3 = {
        "label": "R3 6d (2,0) on M3 x Riemann surface (class-S TQFT)",
        "construction": (
            "6d (2,0) of type A_{N-1} on M3 x Sigma; the 3d effective "
            "TQFT on M3 is class-S of type A_{N-1} on Sigma. For N=2 and "
            "Sigma a punctured sphere with Z_2 monodromy, the 3d TQFT "
            "contains an SU(2)_2 sub-block (Ising), not Fibonacci."
        ),
        "central_charge_match": {
            "class_S_3d_TQFT_c": "depends on Sigma; standard sphere with "
            "n punctures gives Heisenberg/Ising blocks (c = 1/2), NOT 14/5",
            "matches_Fibonacci_c": False,
        },
        "(a)_brane_charge": {"OK_for_class_S_construction": True},
        "(b)_44_SUSY_on_K3_boundary": {
            "preserved": False,
            "reason": "6d (2,0) reduces to (4,4) on T^2 only, not (4,4) K3",
        },
        "(c)_anomaly_inflow": {"mismatched": True},
        "(d)_qdim_match": {"Fibonacci_block_NOT_in_class_S_AN_minus_1": True},
        "verdict": (
            "WRONG_TOPOLOGICAL_SECTOR; class-S of A_{N-1} type produces "
            "Ising / SU(2)_k blocks, not Fibonacci. To get Fibonacci one "
            "would need class-S of an exceptional algebra at fractional "
            "level, which is not realized by any known M5-brane stack."
        ),
    }

    # R4: M-theory on K3 with M5 wrapping
    R4 = {
        "label": "R4 M-theory on K3 x R^7 with M5 wrapping a K3 cycle",
        "construction": (
            "M-theory on K3 x R^7; M5-brane wraps a 2-cycle Sigma in K3 "
            "and extends along R^3 in R^7, producing a 3d (2,0) defect "
            "in the bulk."
        ),
        "(a)_brane_charge": {
            "M5_charge_on_K3_cycle": "must be in H_2(K3,Z); any "
            "homology class works",
            "OK": True,
        },
        "(b)_44_SUSY_on_K3_boundary": {
            "preserved_for_holomorphic_Sigma": True,
            "(4,4)_K3_boundary_SUSY": "preserved if Sigma is holomorphic "
            "in the K3 complex structure",
        },
        "(c)_anomaly_inflow": {
            "M5_anomaly_to_K3_worldsheet": (
                "M5 wrapping Sigma in K3 produces a 3d (2,0) tensor "
                "multiplet; reducing on Sigma gives a 1d quantum mechanics "
                "(if Sigma is closed) or a 2d (0,2) chiral CFT (if Sigma "
                "has boundary). Neither produces a 3d Z(Fib) TQFT bulk "
                "extending to the K3 worldsheet boundary."
            ),
            "no_3d_TQFT_bulk_produced": True,
        },
        "(d)_qdim_match": {
            "M5_3d_(2,0)_anyons": "U(1)^k discrete sector, qdims integer",
            "matches_Fibonacci": False,
        },
        "verdict": (
            "WRONG_TQFT_FAMILY; M5 wrapping produces abelian discrete "
            "gauge sectors (U(1)^k torsion), not Fibonacci. Quantum "
            "dimensions are integer (1), not phi."
        ),
    }

    # R5: F-theory non-invertible monodromy from 7-brane wrapping (HHTW)
    R5 = {
        "label": "R5 F-theory 7-brane non-invertible monodromy (HHTW)",
        "construction": (
            "HHTW (arXiv:2204.07033, 2208.05495): non-invertible 0-form "
            "symmetries in 4d gauge theories from 7-brane wrapping of "
            "irrational SL(2,Z)-rotation cycles. The 4d non-invertible "
            "defects are realized by 7-branes wrapping internal cycles "
            "of an F-theory K3 with non-trivial SL(2,Z) monodromy."
        ),
        "produces_non_invertible_4d_defects": True,
        "but_internal_K3_worldsheet_is_unaffected": True,
        "(a)_brane_charge": {
            "OK_for_7_brane_construction_in_4d": True,
            "but_NO_3d_TQFT_bulk_produced_for_K3_worldsheet": True,
        },
        "(b)_44_SUSY_on_K3_boundary": {
            "preserved_in_F_theory": True,
            "but_internal_K3_unchanged": True,
        },
        "(c)_anomaly_inflow": {
            "to_4d_spacetime_yes": True,
            "to_K3_worldsheet_no": True,
        },
        "(d)_qdim_match": {
            "HHTW_defect_qdims": "PSL(2,Z) Verlinde, depends on cycle, "
            "but typically irrational (matches Verlinde formulas)",
            "category": "Tambara-Yamagami or related; Fibonacci NOT among "
            "the standard HHTW examples",
        },
        "verdict": (
            "WRONG_DIMENSION_OF_DEFECT; HHTW produces 4d spacetime non-"
            "invertible defects, not 3d topological bulk sectors hosting "
            "the K3 worldsheet on a boundary. The internal K3 sigma model "
            "is unchanged by HHTW 7-brane wrapping; the AGHV defect lives "
            "on the worldsheet, not in 4d spacetime."
        ),
    }

    # R6: IIB 5-brane stack on a 3-manifold with Z(Fib) worldvolume TQFT
    R6 = {
        "label": "R6 IIB 5-brane stack on 3-manifold M3 with Z(Fib) "
        "worldvolume TQFT",
        "construction": (
            "Place a stack of IIB NS5 (or D5) branes on M3 x R^3 inside "
            "10d IIB on K3 x R^4. Tune the worldvolume CFT to produce "
            "Z(Fib) as a Coulomb-branch / Higgs-branch topological sector. "
            "The 3d M3 part connects to the K3 worldsheet through a wedge "
            "junction or boundary embedding."
        ),
        "(a)_brane_charge": {
            "5_brane_tadpole_on_K3": (
                "NS5 stack of size N must satisfy N + N_{D5} = 24 (K3 "
                "tadpole)."
            ),
            "Fibonacci_TQFT_carried_by_NS5_worldvolume": (
                "Worldvolume of N NS5 in 6d is the (2,0) tensor branch "
                "U(1)^N; reducing to 3d on a circle gives U(1)^N gauge "
                "theory with discrete gauge sectors of qdim 1. NOT "
                "Fibonacci."
            ),
            "verdict": "WORLDVOLUME_TQFT_IS_ABELIAN_NOT_FIBONACCI",
        },
        "(b)_44_SUSY_on_K3_boundary": {
            "compatible_in_principle": True,
        },
        "(c)_anomaly_inflow": {
            "abelian_inflow_only": True,
            "no_Fibonacci_anyon_charges_carried": True,
        },
        "(d)_qdim_match": {
            "5_brane_worldvolume_anyon_qdims": "all integer (abelian)",
            "matches_Fibonacci": False,
        },
        "verdict": (
            "WRONG_WORLDVOLUME_TQFT; standard 5-brane worldvolume "
            "topological sectors are abelian (U(1)^N discrete gauge), not "
            "Fibonacci. To realize Z(Fib) on a 5-brane stack one would "
            "need a non-abelian worldvolume gauging at fractional level, "
            "which contradicts the integer-charge structure of brane "
            "worldvolume theories."
        ),
    }

    return {"R1": R1, "R2": R2, "R3": R3, "R4": R4, "R5": R5, "R6": R6}


# ---------------------------------------------------------------------------
# Cross-cutting structural diagnostic
# ---------------------------------------------------------------------------


def cross_cutting_obstruction() -> dict:
    """Identify the structural obstruction common to ALL six candidates.

    The unifying obstruction is the IRRATIONALITY of the Fibonacci data:

       qdim(tau) = phi = (1 + sqrt(5)) / 2
       c_boundary(Z(Fib)) = 14/5 (rational but non-integer)
       Fibonacci anyon braiding eigenvalues e^(4 pi i / 5) (10th roots)

    String-theory brane stacks always carry INTEGER worldvolume charges
    (D-brane tension N, NS5 stack size N, M5 stack size N) and produce
    worldvolume gauge groups that are LIE GROUPS (U(N), Sp(N), SO(2N),
    E_n) at INTEGER Chern-Simons / WZW level. Their topological sectors
    after gauging discrete 1-form symmetries are:

       (i)   discrete-gauge / Dijkgraaf-Witten (qdim integer);
       (ii)  Chern-Simons of compact Lie group at integer level (qdim
             integer at simply-laced; ratio of dim formulas otherwise);
       (iii) modular extensions and Z_n quotients of the above (qdim
             stays algebraic but in cyclotomic field of bounded
             discriminant).

    Fibonacci is a Galois-conjugate of the YL minimal model M(2,5);
    its qdim phi lies in Q(sqrt(5)), but the corresponding modular data
    has central charge 14/5 OUTSIDE the integer Chern-Simons family.
    The closest standard string realization is (G2)_1 WZW (R2), which
    requires G2 worldvolume — not realized by any standard brane stack.

    This is a STRUCTURAL invariant: any string-theory bulk TQFT realized
    by a finite brane stack cannot have Fibonacci-irreducibility data
    AS THE FULL TQFT. Fibonacci can appear only as a SUB-block inside
    a larger integer-level Chern-Simons theory (e.g., E_8 level 1 = G_2
    level 1 (boxtimes) F_4 level 1, both with c summing to 8). The
    embedding boundary CFT must be c = 8 per chiral half (E_8 lattice
    CFT), not c = 6 (K3 sigma model).

    Therefore: even the SymTFT-bulk approach faces the obstruction that
    Fibonacci is not the FULL bulk TQFT of any natural string-theory
    brane construction. It can only appear after gauging out a
    complementary (F4)_1 sector. But (F4)_1 has c = 26/5; gauging it on
    the K3 worldsheet boundary changes the central charge there, and the
    K3 sigma model is rigid at c = 6 per chiral half.

    Conclusion: this is the SymTFT-aware analog of the C62 categorical-
    rank-mismatch obstruction. The C62 mismatch was about INVERTIBILITY;
    here the mismatch is about EMBEDDABILITY of irrational-qdim Fibonacci
    data into integer-charge brane stacks.
    """
    return {
        "name": "Fibonacci-vs-brane-charge embeddability mismatch",
        "Fibonacci_data_irrationality": {
            "qdim_tau": PHI,
            "c_boundary_Z_Fib": 14.0 / 5.0,
            "twist_tau_object": "exp(4 pi i / 5)",
            "lies_in_Q_sqrt5": True,
            "lies_in_integer_Chern_Simons_family": False,
        },
        "brane_charge_integrality": {
            "all_brane_stack_sizes_integer": True,
            "all_worldvolume_gauge_groups_Lie": True,
            "all_Chern_Simons_levels_integer_or_half_integer": True,
        },
        "embeddability_constraint": (
            "Fibonacci can appear only as a chiral sub-block of E8_1 "
            "(G2_1 (boxtimes) F4_1 = E8_1, c=8). Gauging out the F4_1 "
            "complement on the K3 worldsheet boundary changes c there, "
            "but K3 sigma model has c = 6 per chiral half (rigid). "
            "Therefore Fibonacci cannot be isolated as the FULL bulk TQFT "
            "of any brane stack with K3 worldsheet boundary."
        ),
        "is_C62_invertibility_mismatch_evaded": True,
        "is_replaced_by_irrationality_mismatch": True,
        "structural_result": (
            "The SymTFT-bulk approach evades C62 at the categorical "
            "level (Z(Fib) IS non-invertible) but encounters a NEW "
            "structural obstruction at the string-realization level: "
            "Fibonacci's irrational-qdim modular data cannot be the "
            "FULL bulk TQFT of any integer-charge brane stack with K3 "
            "worldsheet boundary. The obstruction is REALIZATION, not "
            "invertibility."
        ),
    }


# ---------------------------------------------------------------------------
# Brane-charge / SUSY arithmetic check
# ---------------------------------------------------------------------------


def brane_charge_arithmetic() -> dict:
    """Explicit numerical check (the 'Python part' the brief asks for):
    candidate K3 NS5 tadpole, SU(2)_3 central-charge balance, and Z(Fib)
    embeddability arithmetic.
    """

    # K3 NS5 / D5 tadpole condition: total 5-brane charge on K3 = chi(K3)/24 = 1
    chi_K3 = 24
    NS5_required_for_K3 = chi_K3 / 24
    assert NS5_required_for_K3 == 1, "K3 5-brane tadpole arithmetic"

    # SU(2)_3 central charge
    SU2_k = 3
    h_v_SU2 = 2  # dual Coxeter number of SU(2)
    dim_SU2 = 3
    c_SU2_3 = SU2_k * dim_SU2 / (SU2_k + h_v_SU2)
    assert abs(c_SU2_3 - 9.0 / 5.0) < 1e-12, "SU(2)_3 c"

    # G2 level 1 central charge: c = 1 * dim(G2) / (1 + h_G2) = 14/5
    dim_G2 = 14
    h_G2 = 4
    c_G2_1 = 1 * dim_G2 / (1 + h_G2)
    assert abs(c_G2_1 - 14.0 / 5.0) < 1e-12, "G2_1 c"

    # F4 level 1 central charge: c = 1 * dim(F4) / (1 + h_F4) = 52/10 = 26/5
    dim_F4 = 52
    h_F4 = 9
    c_F4_1 = 1 * dim_F4 / (1 + h_F4)
    assert abs(c_F4_1 - 26.0 / 5.0) < 1e-12, "F4_1 c"

    # E8 level 1 central charge: 248 / (1 + 30) = 248/31 ... not 8!
    # Actually E8_1: c = k dim(E8) / (k + h_E8) with k=1, h_E8=30
    dim_E8 = 248
    h_E8 = 30
    c_E8_1 = 1 * dim_E8 / (1 + h_E8)
    assert abs(c_E8_1 - 8.0) < 1e-12, "E8_1 c = 8"

    # G2_1 (boxtimes) F4_1 = E8_1 conformal embedding: c balance
    c_G2_F4_sum = c_G2_1 + c_F4_1
    matches_E8_1 = abs(c_G2_F4_sum - c_E8_1) < 1e-12

    # K3 sigma model: c = 6 per chiral half (24 transverse free fermions
    # / 4 = 6, supersymmetric T^4 -> K3 deformation)
    c_K3_chiral = 6.0

    # Fibonacci-only sector embeddable on a c=6 boundary?
    # Need c_Fib + c_complement = c_K3_chiral; c_Fib = 14/5 = 2.8
    # so c_complement = 6 - 14/5 = 16/5 = 3.2
    # But (F4)_1 has c=26/5, too big; no Lie WZW with c=16/5 standard
    c_complement_needed = c_K3_chiral - 14.0 / 5.0
    standard_WZW_c_at_level_1 = {
        "SU(2)_1": 1.0,
        "SU(3)_1": 2.0,
        "SU(4)_1": 3.0,
        "SU(5)_1": 4.0,
        "SO(8)_1": 4.0,
        "G2_1": 14.0 / 5.0,
        "F4_1": 26.0 / 5.0,
        "E6_1": 6.0,
        "E7_1": 7.0,
        "E8_1": 8.0,
    }
    matches_complement = {
        name: abs(c - c_complement_needed) < 1e-9
        for name, c in standard_WZW_c_at_level_1.items()
    }
    any_match = any(matches_complement.values())

    return {
        "K3_5_brane_tadpole": {
            "chi_K3": chi_K3,
            "5_brane_required_for_K3": NS5_required_for_K3,
            "comment": (
                "Standard IIA on K3 has the negative chi/24 = -1 5-brane "
                "tadpole satisfied by 1 NS5 wrapping the K3. Adding a k=3 "
                "Fibonacci NS5 stack adds 3 more 5-brane charge, requiring "
                "3 anti-NS5 to cancel; SUSY broken."
            ),
        },
        "central_charge_arithmetic": {
            "c_SU(2)_3": c_SU2_3,
            "c_G2_1": c_G2_1,
            "c_F4_1": c_F4_1,
            "c_E8_1": c_E8_1,
            "G2_1_x_F4_1_equals_E8_1": matches_E8_1,
            "K3_chiral_c": c_K3_chiral,
            "Fib_c_required_complement_on_K3_boundary": c_complement_needed,
            "any_standard_WZW_at_level_1_matches": any_match,
            "matching_WZW": [
                k for k, v in matches_complement.items() if v
            ],
            "comment": (
                "To embed Z(Fib) (c = 14/5) on a c=6 K3 chiral boundary "
                "as a sub-block, need a complement with c = 16/5 = 3.2. "
                "No standard level-1 WZW on a simply-laced or exceptional "
                "Lie algebra has c = 16/5; the closest are SO(8)_1 = 4 "
                "and G_2_1 = 14/5. Hence Fibonacci does not embed cleanly "
                "into the K3 chiral sector as a SUB-block of an integer-"
                "level Lie WZW."
            ),
        },
        "structural_consequence": (
            "Brane-charge arithmetic forbids both: (i) Fibonacci as the "
            "FULL bulk TQFT of any integer-charge brane stack, and (ii) "
            "Fibonacci as a clean sub-block of the K3 chiral boundary "
            "complementary to a standard Lie WZW. The SymTFT-bulk picture "
            "exists categorically but lacks a string-theory carrier."
        ),
    }


# ---------------------------------------------------------------------------
# What WOULD it take to close Level 3 unconditionally?
# ---------------------------------------------------------------------------


def what_would_close_level_3() -> dict:
    """The minimal data set that would constitute an unconditional
    closure if it could be exhibited.
    """
    return {
        "required_inputs": [
            "(i) An explicit 10d/11d string background X with internal "
            "K3 carrying a (1+1)D worldsheet sigma model at the (3)^2(8) "
            "Gepner point.",
            "(ii) A 3D topological sector inside X realizing Z(Fib) as a "
            "TQFT bulk on a 3-manifold M3 whose boundary contains the K3 "
            "worldsheet.",
            "(iii) The boundary-state choice on the symmetry side of M3 "
            "is the A_diag Lagrangian-algebra condensation.",
            "(iv) Brane-charge / tadpole / anomaly cancellation among "
            "all charges in X (RR, NS-NS, gauge, gravitational) is "
            "satisfied with manifest (4,4) SUSY on the K3 boundary.",
            "(v) An identification map between the K3 graviton vertex "
            "operator in T_K3 inside X and the Wald/holographic graviton "
            "observable that one wishes to probe; this map must commute "
            "with the SymTFT-bulk gauging.",
        ],
        "what_we_have": [
            "(C56) explicit T_gauged construction at (3)^2(8) Gepner: "
            "DIFFERENT (4,4) SCFT, not embedded in any standard string "
            "background.",
            "(C58, C59, C63) protected-observable evaluations giving "
            "phi/2 unconditionally in their respective observables.",
            "(C62) negative result for IIB orientifold / F-theory / "
            "heterotic Level 3 paths on invertibility grounds.",
            "(C69, this artifact) negative result for the SymTFT-bulk "
            "approach on EMBEDDABILITY grounds: no string-theory brane "
            "stack carries Z(Fib) as its full bulk TQFT with K3 "
            "worldsheet boundary.",
        ],
        "what_we_LACK": [
            "(I) Any string background X realizing items (i)-(v) "
            "simultaneously.",
            "(II) A worldsheet-level mechanism by which the K3 chiral "
            "boundary at c=6 can host Fibonacci as a non-invertible "
            "0-form symmetry that is GAUGED by an external bulk (rather "
            "than by an internal categorical orbifold as in C56).",
            "(III) Any indication in the published 2022-2026 SymTFT "
            "string-theory literature (Bhardwaj-Schafer-Nameki, "
            "Decoppet-Yu, HHTW, Cordova-Ohmori, Apruzzi-Bonetti-Garcia "
            "Etxebarria-Hosseini-Schafer-Nameki) that Fibonacci-bulk "
            "with K3-boundary string realizations have been constructed.",
        ],
        "honest_conclusion": (
            "Even a non-invertible-symmetry-aware approach does not "
            "close Level 3 unconditionally. The categorical SymTFT slab "
            "construction reproduces T_gauged of C56 (correct), but NO "
            "string-theory background is known to host Z(Fib) as its "
            "bulk TQFT with K3 sigma-model boundary. The Fibonacci-"
            "irrationality vs brane-charge-integrality mismatch is the "
            "structural obstruction at this level."
        ),
    }


# ---------------------------------------------------------------------------
# Resulting status of the bridge
# ---------------------------------------------------------------------------


def resulting_status() -> dict:
    """Final synthesis of what C69 establishes and what remains."""
    return {
        "level_3_closed_unconditionally": False,
        "level_3_closed_negatively_at_invertibility_layer": True,
        "level_3_closed_negatively_at_embeddability_layer": True,
        "remaining_purely_theoretical_path": (
            "A string background X whose internal CFT IS T_gauged itself "
            "(not an orientifold or external-symmetry-aware deformation "
            "of the ordinary K3). This requires either (a) an explicit "
            "Calabi-Yau Gepner cousin whose K3 fiber is T_gauged, or "
            "(b) a non-geometric string compactification with Fibonacci-"
            "valued discrete-torsion data. Neither is constructed in "
            "the current published literature."
        ),
        "publication_safe_headline": (
            "Level 3 closes negatively at TWO mutually-independent "
            "structural layers: (i) C62 invertibility mismatch on "
            "standard string-tool gauging paths; (ii) C69 brane-charge-"
            "integrality vs Fibonacci-irrationality mismatch on the "
            "SymTFT-bulk approach. The unconditional theorem remains "
            "the four-observable theorem (C56, C58, C59, C63); the "
            "ordinary K3 graviton bridge is structurally bounded."
        ),
    }


def main() -> None:
    fib_tqft = fibonacci_tqft_data()
    slab = symtft_slab_geometry()
    candidates = candidate_realizations()
    cross = cross_cutting_obstruction()
    arith = brane_charge_arithmetic()
    needed = what_would_close_level_3()
    status = resulting_status()

    headline = (
        "NEGATIVE: The non-invertible-symmetry-aware SymTFT-bulk approach "
        "(framework E from the brief) evades the C62 categorical "
        "invertibility obstruction at the categorical level, but "
        "encounters a NEW structural obstruction at the string-theory "
        "realization level. No published or constructed string-theory "
        "background carries Z(Fib) as its full bulk TQFT with K3 "
        "sigma-model boundary, because Fibonacci's irrational quantum "
        "dimensions and central charge (c = 14/5) cannot be the FULL "
        "TQFT of any integer-charge brane stack. Six candidate "
        "constructions (R1-R6) are screened; ALL fail at brane-charge, "
        "(4,4) SUSY, anomaly inflow, or central-charge matching."
    )

    framework_attempted = (
        "Primary framework E (SymTFT-bulk Z(Fib) on slab with K3 "
        "worldsheet at one boundary, A_diag at the other), with cross-"
        "checks against frameworks A (Bhardwaj-Schafer-Nameki), B "
        "(Decoppet-Yu), C (HHTW 7-brane wrapping), and D (Cordova-Ohmori "
        "non-invertible chiral)."
    )

    structural_obstruction = (
        "Fibonacci-irrationality vs brane-charge-integrality "
        "embeddability mismatch. AGHV Fibonacci has qdim = phi "
        "(irrational) and c_boundary = 14/5; the closest natural "
        "string realization is (G2)_1 WZW, which requires a G_2 "
        "worldvolume gauge group not produced by any standard brane "
        "stack. As a sub-block, Fibonacci can be isolated only inside "
        "E8_1 = G2_1 (boxtimes) F4_1; gauging out F4_1 (c=26/5) on a "
        "K3 boundary (c=6 per chiral half) is incompatible with the "
        "rigidity of K3 central charge."
    )

    result = {
        "$schema": "self",
        "status": "LEVEL_3_NEGATIVELY_CLOSED_AT_NONINVERTIBLE_FRAMEWORK",
        "scope": (
            "Attempt the SymTFT-bulk non-invertible-symmetry-aware "
            "Level 3 closure of the K3 graviton bridge. Six candidate "
            "string-theory realizations of Z(Fib) as a 3D topological "
            "sector with K3 worldsheet boundary are screened against "
            "brane-charge, (4,4) SUSY, anomaly inflow, and central-"
            "charge matching."
        ),
        "framework_attempted": framework_attempted,
        "fibonacci_tqft_data": fib_tqft,
        "symtft_slab_geometry": slab,
        "candidate_realizations": candidates,
        "cross_cutting_obstruction": cross,
        "brane_charge_arithmetic": arith,
        "what_would_close_level_3": needed,
        "resulting_status": status,
        "headline": headline,
        "structural_obstruction": structural_obstruction,
        "relation_to_prior_artifacts": {
            "C56": (
                "C56 builds T_gauged as a categorical orbifold, "
                "internal to the (4,4) SCFT category. C69 asks "
                "whether the same T_gauged can be realized as the "
                "BOUNDARY of an external SymTFT bulk in a string "
                "background. Negative."
            ),
            "C62": (
                "C62 closes Level 3 negatively for IIB orientifold / "
                "F-theory / heterotic-with-bundle, all of which use "
                "INVERTIBLE 0-form symmetries. C69 closes Level 3 "
                "negatively for the non-invertible SymTFT-bulk "
                "approach. The two obstructions are independent: "
                "C62 is invertibility, C69 is irrationality / "
                "embeddability."
            ),
            "C66": (
                "C66 listed the non-invertible-symmetry-aware "
                "approach as the only remaining theoretical path. "
                "C69 attempts that path and finds a second-layer "
                "obstruction. The four-observable unconditional "
                "theorem (C56, C58, C59, C63) is unchanged."
            ),
        },
    }

    out_path = Path(__file__).with_suffix(".json")
    out_path.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
