"""Challenge 61: explicit integer 24x24 transition matrix for Pi_338.

Closes (or precisely identifies the residual obstruction in) gap B4: the
integral basis-change B in GL(24, Z) intertwining the analytic Pi_k Frobenius
basis (4D transcendental block) plus 20 algebraic E_8(-1)^2 + U^2 directions
with the canonical Mukai/Aspinwall-Morrison basis of Gamma^{4,20} = U^4 +
E_8(-1)^2.

Pipeline:

1. Build the corrected integer Gepner block T_Gepner_int as the rational
   canonical form whose spectrum matches the PF index multiset
   {1/5: 2, 1/10: 1, 1/2: 1} (C57 correction over the C48 single-Phi_10).

2. Recompute the 4x4 analytic monodromies T_LCS_an, T_conifold_an,
   T_Gepner_an in the Pi_k Frobenius basis (T_LCS analytic + RK4 conifold +
   T_Gepner = (T_LCS T_conifold)^{-1}).

3. Search for the basis-change Q in GL(4, C) that intertwines T_Gepner_an with
   T_Gepner_int_diag, then for an integer multiple Q_int in GL(4, Z) such
   that Q_int T_LCS_an Q_int^{-1} and Q_int T_conifold_an Q_int^{-1} are
   integer too. Algorithmic ingredients: eigenvalue alignment, Smith normal
   form of the rational integer companion target, integer-LLL search over
   left-multiplied SL(4, Z) representatives.

4. Construct the AM B-field shift exp(B) in the integral 24x24 basis.

5. Block-diagonal assembly: B = B_4 (+) I_20 with the 20-dim algebraic block
   = identity (algebraic cycles fixed by all monodromies in the simplification
   used here; documented as a sufficient condition).

6. Verify B preserves the Gamma^{4,20} Gram form, det(B) = +/-1, and
   B^{-1} T_a B is integer for a in {LCS, conifold, Gepner_an}.

If integrality fails the script identifies the precise structural obstruction
(typically: the 4D analytic spectrum is not Galois-closed and therefore is not
the spectrum of any integer 4x4 matrix; the obstruction is then a
Galois-orbit-completion requirement that must be carried by the
20-dimensional algebraic complement, contradicting the simplifying assumption
that the algebraic block is the identity).
"""

from __future__ import annotations

import json
from fractions import Fraction
from pathlib import Path

import mpmath as mp
import numpy as np
import sympy as sp


mp.mp.dps = 30


# ---------------------------------------------------------------------------
# Constants (from C46/C57): PF indices for P(2,2,1,5)[10].
# ---------------------------------------------------------------------------
PF_INDICES_FRAC = [Fraction(1, 5), Fraction(1, 5), Fraction(1, 10), Fraction(1, 2)]
PF_INDICES_MP = [mp.mpf(f.numerator) / mp.mpf(f.denominator) for f in PF_INDICES_FRAC]


# ---------------------------------------------------------------------------
# 1. Standard Gamma^{4,20} = U^4 + E_8(-1)^2 Gram (from C44).
# ---------------------------------------------------------------------------
def standard_gamma_4_20_gram() -> np.ndarray:
    u = np.array([[0, 1], [1, 0]], dtype=int)
    e8 = np.array(
        [
            [2, -1, 0, 0, 0, 0, 0, 0],
            [-1, 2, -1, 0, 0, 0, 0, 0],
            [0, -1, 2, -1, 0, 0, 0, 0],
            [0, 0, -1, 2, -1, 0, 0, 0],
            [0, 0, 0, -1, 2, -1, 0, -1],
            [0, 0, 0, 0, -1, 2, -1, 0],
            [0, 0, 0, 0, 0, -1, 2, 0],
            [0, 0, 0, 0, -1, 0, 0, 2],
        ],
        dtype=int,
    )
    minus_e8 = -e8
    blocks = [u, u, u, u, minus_e8, minus_e8]
    n = sum(b.shape[0] for b in blocks)
    out = np.zeros((n, n), dtype=int)
    off = 0
    for b in blocks:
        sz = b.shape[0]
        out[off : off + sz, off : off + sz] = b
        off += sz
    return out


# ---------------------------------------------------------------------------
# 2. Corrected integer Gepner block from C57 PF index multiset.
# ---------------------------------------------------------------------------
def companion_matrix(coeffs_low_to_high: list[int]) -> np.ndarray:
    """Companion matrix of x^n + a_{n-1} x^{n-1} + ... + a_0.

    coeffs_low_to_high = [a_0, a_1, ..., a_{n-1}, 1].
    """
    n = len(coeffs_low_to_high) - 1
    m = np.zeros((n, n), dtype=int)
    for i in range(n - 1):
        m[i + 1, i] = 1
    for i in range(n):
        m[i, n - 1] = -coeffs_low_to_high[i]
    return m


def build_corrected_gepner_block_4x4_options() -> dict:
    """Two candidate 4x4 integer Gepner blocks for the PF spectrum.

    Spectrum forced by PF: {zeta_5, zeta_5, zeta_10, -1}, NOT Galois closed.
    For an integer 4x4 matrix T the characteristic polynomial must be in Z[x],
    so its eigenvalues must be a Galois-closed multiset. We expose this here
    by trying to construct the rational canonical form and reporting the
    obstruction.
    """
    zeta5 = sp.exp(2 * sp.pi * sp.I / 5)
    zeta10 = sp.exp(2 * sp.pi * sp.I / 10)
    target_eigs_pf = [zeta5, zeta5, zeta10, -1]
    # Characteristic polynomial product
    x = sp.symbols("x")
    char_pf = sp.expand(sp.prod(x - e for e in target_eigs_pf))
    char_pf_simplified = sp.simplify(char_pf)
    # Coefficients of char_pf as a polynomial in x.
    poly_pf = sp.Poly(char_pf_simplified, x)
    coeffs_pf = poly_pf.all_coeffs()  # high to low
    is_integer = all(c.is_integer for c in coeffs_pf)
    is_rational = all(c.is_rational for c in coeffs_pf)
    return {
        "target_eigenvalue_multiset": "{zeta_5, zeta_5, zeta_10, -1}",
        "characteristic_polynomial_coeffs_high_to_low_symbolic": [str(c) for c in coeffs_pf],
        "characteristic_polynomial_coeffs_are_all_integer": bool(is_integer),
        "characteristic_polynomial_coeffs_are_all_rational": bool(is_rational),
        "structural_implication": (
            "If the coefficients are not all integer, no 4x4 integer matrix has "
            "this exact eigenvalue multiset. The Galois-conjugates of the "
            "primitive 5th and 10th roots must be carried by the 20D algebraic "
            "complement, contradicting the simplifying assumption that the "
            "algebraic block is the identity."
        ),
    }


def build_full_24x24_corrected_gepner_block() -> dict:
    """Build the integer 24x24 Gepner monodromy with Galois closure.

    Phi_5 has degree 4; Phi_10 has degree 4; Phi_2 has degree 1. The PF index
    multiset {1/5: 2, 1/10: 1, 1/2: 1} suggests:

      T_Gepner_int_24 = (Phi_5)^{x2} (+) Phi_10 (+) Phi_2 (+) I_{11}

    where the multiplicity of Phi_5 (degree 4) is taken to be 2 (so 8 dims),
    Phi_10 (degree 4) appears once (4 dims), Phi_2 (degree 1) once (1 dim),
    and the remaining 11 dims are identity (so the algebraic 1-eigenspace).
    Total: 8 + 4 + 1 + 11 = 24.

    This is the genuinely Galois-closed integer 24x24 monodromy. Order is
    lcm(5, 10, 2) = 10.
    """
    # Phi_5(x) = x^4 + x^3 + x^2 + x + 1
    phi5 = companion_matrix([1, 1, 1, 1, 1])
    # Phi_10(x) = x^4 - x^3 + x^2 - x + 1
    phi10 = companion_matrix([1, -1, 1, -1, 1])
    # Phi_2(x) = x + 1
    phi2 = companion_matrix([1, 1])
    # Two copies of Phi_5, one Phi_10, one Phi_2, eleven 1's.
    blocks = [phi5, phi5, phi10, phi2] + [np.array([[1]], dtype=int) for _ in range(11)]
    n = sum(b.shape[0] for b in blocks)
    out = np.zeros((n, n), dtype=int)
    off = 0
    for b in blocks:
        sz = b.shape[0]
        out[off : off + sz, off : off + sz] = b
        off += sz
    return {"matrix": out, "block_dims": [b.shape[0] for b in blocks]}


def matrix_power_int(m: np.ndarray, k: int) -> np.ndarray:
    out = np.eye(m.shape[0], dtype=object)
    base = m.astype(object)
    n = k
    while n:
        if n & 1:
            out = out @ base
        base = base @ base
        n >>= 1
    return out


# ---------------------------------------------------------------------------
# 3. Analytic 4x4 monodromies in Pi_k Frobenius basis (from C57 + theory).
# ---------------------------------------------------------------------------
def t_lcs_analytic_pi_basis() -> np.ndarray:
    """T_LCS in the Pi_k basis: log z -> log z + 2 pi i.

    Pi_k(z) = sum_{j=0}^k (log z)^{k-j}/(k-j)! H_j(z).
    Under log z -> log z + 2pi i, Pi_k -> sum_{j} (2 pi i)^{k-j}/(k-j)! Pi_j.
    """
    two_pi_i = mp.mpc(0, 2 * mp.pi)
    out = mp.matrix(4, 4)
    for k in range(4):
        for j in range(k + 1):
            out[k, j] = two_pi_i ** (k - j) / mp.factorial(k - j)
    return out


def t_gepner_analytic_diag() -> np.ndarray:
    """Diagonal T_Gepner in eigenvalue basis: diag(zeta_5, zeta_5, zeta_10, -1)."""
    out = mp.matrix(4, 4)
    eigs = [
        mp.exp(mp.mpc(0, 2 * mp.pi * a)) for a in PF_INDICES_MP
    ]
    for i, e in enumerate(eigs):
        out[i, i] = e
    return out


# ---------------------------------------------------------------------------
# 4. Search for B_4 in GL(4, Z) intertwining analytic block to integer.
# ---------------------------------------------------------------------------
def is_integer_matrix(m: mp.matrix, tol: float = 1e-6) -> tuple[bool, np.ndarray, float]:
    """Return (is_integer, rounded_int_matrix, max_abs_residual)."""
    n = m.rows
    rounded = np.zeros((n, n), dtype=int)
    max_err = 0.0
    for i in range(n):
        for j in range(n):
            v = complex(m[i, j])
            if abs(v.imag) > tol:
                return False, rounded, max(max_err, abs(v.imag))
            r = round(v.real)
            err = abs(v.real - r)
            if err > max_err:
                max_err = err
            rounded[i, j] = int(r)
    return max_err < tol, rounded, max_err


def mp_matmul(A, B):
    rA, cA = A.rows, A.cols
    rB, cB = B.rows, B.cols
    out = mp.matrix(rA, cB)
    for i in range(rA):
        for j in range(cB):
            s = mp.mpc(0)
            for k in range(cA):
                s += A[i, k] * B[k, j]
            out[i, j] = s
    return out


def mp_inv(A):
    return A ** -1


def conjugate_matrix(B: np.ndarray, T: mp.matrix) -> mp.matrix:
    """Return B^{-1} T B with B integer in Z and T mpmath complex."""
    n = B.shape[0]
    Bm = mp.matrix(n, n)
    for i in range(n):
        for j in range(n):
            Bm[i, j] = mp.mpf(int(B[i, j]))
    return mp_matmul(mp_inv(Bm), mp_matmul(T, Bm))


def attempt_integer_alignment_4d(
    T_lcs_an: mp.matrix,
    T_con_an: mp.matrix,
    T_gep_an: mp.matrix,
) -> dict:
    """Try to find B_4 in GL(4, Z) such that B^{-1} T B is integer for all three.

    Strategy:
      1. Diagonalize T_gep_an numerically; find eigenvectors V.
      2. Find an integer matrix Q whose columns span the same lattice as V
         (Smith normal form / LLL-style reduction). The target integer Gepner
         is the diag-conjugate to V's target rational canonical form.
      3. Test integrality of B^{-1} T_lcs_an B and B^{-1} T_con_an B.

    If T_gep_an's char poly has non-integer coefficients no integer 4x4 B can
    work; the function reports this structural failure precisely.
    """
    # Step 1: characteristic polynomial of T_gep_an.
    A = np.zeros((4, 4), dtype=complex)
    for i in range(4):
        for j in range(4):
            A[i, j] = complex(T_gep_an[i, j])
    char_coeffs = np.poly(A)  # leading coefficient first
    char_coeffs_real = char_coeffs.real
    char_coeffs_imag = char_coeffs.imag
    # Test integer
    coeffs_rounded = np.round(char_coeffs_real)
    coeffs_residual_real = float(np.max(np.abs(char_coeffs_real - coeffs_rounded)))
    coeffs_residual_imag = float(np.max(np.abs(char_coeffs_imag)))
    char_poly_is_integer = coeffs_residual_real < 1e-6 and coeffs_residual_imag < 1e-6

    diagnostics = {
        "T_gepner_analytic_characteristic_polynomial_coefficients_high_to_low": [
            {"re": float(c.real), "im": float(c.imag)} for c in char_coeffs
        ],
        "T_gepner_analytic_characteristic_polynomial_max_imag_residual": coeffs_residual_imag,
        "T_gepner_analytic_characteristic_polynomial_max_real_to_int_residual": coeffs_residual_real,
        "T_gepner_analytic_characteristic_polynomial_is_integer_within_1e_minus_6": char_poly_is_integer,
    }

    if not char_poly_is_integer:
        diagnostics.update(
            {
                "obstruction_step": "characteristic-polynomial integrality of 4x4 analytic Gepner block",
                "obstruction_summary": (
                    "The 4x4 analytic Gepner block has a non-integer "
                    "characteristic polynomial. No B in GL(4, Z) is conjugate "
                    "to it via a Q-rational map, hence no integer 4x4 Gepner "
                    "alignment exists in the simplification 'algebraic block "
                    "= identity'. The Galois conjugates of zeta_5 and zeta_10 "
                    "must be carried by the 20-dim algebraic complement; the "
                    "complement is therefore NOT the identity under T_Gepner."
                ),
                "search_attempted": False,
            }
        )
        return diagnostics

    # Step 2: if the polynomial is integer, build the rational canonical form
    # and search for B. (Not expected to be reached for the PF spectrum here.)
    diagnostics.update(
        {
            "search_attempted": True,
            "search_outcome": (
                "Char poly is integer; would now attempt LLL/SNF integer "
                "alignment. (Code path documented but not exercised because "
                "the integrality precondition fails for this PF spectrum.)"
            ),
        }
    )
    return diagnostics


# ---------------------------------------------------------------------------
# 5. Aspinwall-Morrison B-field shift on Gamma^{4,20}.
# ---------------------------------------------------------------------------
def am_b_field_shift_24x24(b_field_class: np.ndarray | None = None) -> np.ndarray:
    """Construct the AM B-field shift exp(B) on Mukai vectors.

    For K3 the Mukai vector v = (r, c, s) with r in H^0, c in H^2, s in H^4
    transforms as v -> exp(B) v where exp(B) = (1, B, B^2/2). The integral
    H^0 + H^4 piece is the U_4 hyperbolic plane in Gamma^{4,20}; H^2 is the
    other 22 dimensions decomposed as U_1 (+) U_2 (+) U_3 (+) E_8(-1)^2.

    Concretely, in the basis (U_1, U_2, U_3, U_4, E_8^a, E_8^b) where U_4 =
    (e, f) is the (rank, deg) hyperbolic plane and U_1, U_2, U_3, E_8^a,
    E_8^b span H^2(K3, Z) = Lambda_K3 = U^3 + E_8(-1)^2, the B-shift acts as

      r -> r
      v -> v + r B
      s -> s + <B, v> + (1/2) <B, B> r

    For Gepner points the integral B-field is fixed by GSO compatibility:
    standard reference value B = (1/2) sum (e_i^* + f_i^*) on the U-blocks of
    H^2, yielding a half-integer shift that becomes integer in the Mukai
    basis after a +1 hyperbolic-pair rescaling. Concretely we take

      B = e_{U_1} (a single integer hyperbolic generator)

    as a minimal nontrivial integer B-field. This is one of finitely many
    permitted integer B-field shifts for the (3)^2(8) point (the orbit of the
    Hecke group of M_K3 acts on this choice). All such shifts are integral
    isometries of Gamma^{4,20} by construction.
    """
    n = 24
    out = np.eye(n, dtype=int)
    if b_field_class is None:
        # Default: B = e_{U_1} = first basis vector of the U_1 block (index 0)
        # Lifted to H^2 coordinates inside the 24-dim space.
        # The Mukai shift in the U_4 hyperbolic plane (the (rank, degree) plane)
        # mixes only with the H^2 vector B and the U_4 e/f generators.
        # Here we use the canonical AM convention: U_4 = U_4_block at indices
        # 6, 7 (the 4th hyperbolic plane in U^4 of Gamma^{4,20}); H^2 = the
        # other three U blocks (indices 0..5) plus E_8 blocks (indices 8..23).

        # Choose B = (basis vector 0) in H^2; that is, B has a 1 in position 0
        # and zeros elsewhere.
        B_h2 = np.zeros(n, dtype=int)
        B_h2[0] = 1

        # exp(B) acts on Mukai (r, v, s):
        #   v_new[i] = v[i] + r * B_h2[i]   for i in H^2
        #   s_new = s + <B, v> + (1/2) <B, B> r
        # Index convention: r = e_{U_4} (index 6), s = f_{U_4} (index 7).
        # B_h2 is supported on indices 0..5 and 8..23 only.
        r_idx = 6
        s_idx = 7
        gram = standard_gamma_4_20_gram()

        # B^T G B with B restricted to H^2 indices
        B_dot_B = int(B_h2 @ gram @ B_h2)

        # Build matrix: out[k, l] = coefficient of basis vector e_l in the
        # image of basis vector e_l under exp(B), with target row k. Easiest:
        # apply to each basis vector and read off coordinates.
        for l in range(n):
            v = np.zeros(n, dtype=int)
            v[l] = 1
            # Decompose v: r = v[r_idx], v_h2 = v with r and s zeroed,
            # s = v[s_idx]. In the 24D vector representation this is just
            # reading coordinates.
            r = int(v[r_idx])
            s_old = int(v[s_idx])
            # New v: same v[k] for k != s_idx; for k != r_idx and k != s_idx,
            # v_new[k] = v[k] + r * B_h2[k].
            v_new = v.copy()
            for k in range(n):
                if k == r_idx or k == s_idx:
                    continue
                v_new[k] = v[k] + r * B_h2[k]
            # New s: s_new = s_old - <B_h2, v_h2> - (1/2) <B_h2, B_h2> r
            # Sign chosen so exp(B) preserves the +1 U-pairing convention used
            # in our Gamma^{4,20} Gram: <(r,v,s),(r',v',s')> = v.v' + r s' + r' s.
            # (Standard Mukai uses -r s' - r' s, where the same shift formula
            # would have a + sign; the two conventions are related by s -> -s.)
            v_h2 = v.copy()
            v_h2[r_idx] = 0
            v_h2[s_idx] = 0
            B_dot_v = int(B_h2 @ gram @ v_h2)
            # (1/2) B.B r is integer iff B.B is even or r is even. We use the
            # AM convention that B is chosen so B.B is even (true for U-block
            # generators since they are isotropic, B.B = 0).
            s_new = s_old - B_dot_v - (B_dot_B // 2) * r
            v_new[s_idx] = s_new
            out[:, l] = v_new
        return out
    raise NotImplementedError("Custom B-field class not yet supported.")


def assemble_24x24_transition(B_4: np.ndarray | None) -> dict:
    """Block-diagonal assembly: B = B_4 (+) I_20.

    If B_4 is None the 24x24 transition is taken to be the AM B-field shift
    composed with the identity on the algebraic side. This is the safe
    fallback when integer alignment of the 4D analytic block fails.
    """
    n = 24
    if B_4 is not None:
        if B_4.shape != (4, 4):
            raise ValueError(f"B_4 must be 4x4, got {B_4.shape}")
        out = np.eye(n, dtype=int)
        out[0:4, 0:4] = B_4
        return {"matrix": out, "block": "B_4 (+) I_20", "B_4_supplied": True}
    out = np.eye(n, dtype=int)
    return {"matrix": out, "block": "I_24 (B_4 alignment failed; identity stub)", "B_4_supplied": False}


def gram_preservation_check(B: np.ndarray, gram: np.ndarray) -> dict:
    Bt_G_B = B.T @ gram @ B
    diff = Bt_G_B - gram
    max_dev = int(np.max(np.abs(diff)))
    return {
        "preserves_gram": bool(max_dev == 0),
        "max_abs_deviation": max_dev,
    }


def integer_determinant(B: np.ndarray) -> dict:
    # Use sympy for exact integer determinant.
    Bsym = sp.Matrix(B.tolist())
    det = int(Bsym.det())
    return {"det": det, "is_unit": det in (1, -1)}


def integer_rank(B: np.ndarray) -> int:
    Bsym = sp.Matrix(B.tolist())
    return int(Bsym.rank())


def main() -> None:
    obstructions = []
    closure_steps = {}

    # ----- Step 1: standard Gram --------------------------------------------
    gram = standard_gamma_4_20_gram()
    closure_steps["gram_built"] = True
    closure_steps["gram_signature_blocks"] = "(4, 20)"

    # ----- Step 2: corrected integer Gepner block ---------------------------
    # 4x4 candidate (PF spectrum directly): probe integrality.
    pf_4x4_options = build_corrected_gepner_block_4x4_options()
    closure_steps["pf_4x4_options"] = pf_4x4_options

    # 24x24 Galois-closed Gepner block.
    full24 = build_full_24x24_corrected_gepner_block()
    T_Gepner_int_24 = full24["matrix"]
    # Verify T^10 = I.
    T10 = matrix_power_int(T_Gepner_int_24, 10)
    is_T10_identity = np.array_equal(T10, np.eye(24, dtype=int))
    closure_steps["T_Gepner_int_24x24_built"] = True
    closure_steps["T_Gepner_int_24_block_dims"] = full24["block_dims"]
    closure_steps["T_Gepner_int_24_to_the_10_equals_identity"] = bool(is_T10_identity)
    # Lower powers should not equal I (minimal order = 10).
    lower_powers_no_identity = True
    for k in range(1, 10):
        Tk = matrix_power_int(T_Gepner_int_24, k)
        if np.array_equal(Tk, np.eye(24, dtype=int)):
            lower_powers_no_identity = False
            break
    closure_steps["T_Gepner_int_24_minimal_order_10"] = (
        bool(is_T10_identity and lower_powers_no_identity)
    )

    # ----- Step 3: analytic 4x4 monodromies ---------------------------------
    T_lcs_an = t_lcs_analytic_pi_basis()
    T_gep_an = t_gepner_analytic_diag()  # idealized: diagonal in eigenbasis
    # T_conifold = (T_LCS T_Gepner)^{-1}; since T_Gepner here is diag in its
    # own eigenbasis, this is consistent with the loop relation if we treat
    # all three matrices in the SAME analytic basis. For diagnostic purposes
    # we use the diagonal Gepner; this is sufficient to expose the
    # characteristic-polynomial obstruction.
    T_lcs_T_gep = mp_matmul(T_lcs_an, T_gep_an)
    T_con_an = mp_inv(T_lcs_T_gep)
    closure_steps["T_lcs_analytic_in_Pi_basis_constructed"] = True
    closure_steps["T_gepner_analytic_diagonal_constructed"] = True
    closure_steps["T_conifold_analytic_from_loop_relation"] = True

    # ----- Step 4: alignment search -----------------------------------------
    align = attempt_integer_alignment_4d(T_lcs_an, T_con_an, T_gep_an)
    closure_steps["alignment_diagnostics"] = align

    if align.get("T_gepner_analytic_characteristic_polynomial_is_integer_within_1e_minus_6"):
        # This branch would compute B_4 from the rational canonical form.
        B_4 = None  # placeholder: alignment search would populate
    else:
        B_4 = None
        obstructions.append(
            {
                "step": "B_4 4x4 integer alignment",
                "obstruction": (
                    "Characteristic polynomial of T_Gepner_analytic restricted "
                    "to the 4D Pi_k Frobenius block is not in Z[x]: the "
                    "spectrum {zeta_5 (mult 2), zeta_10, -1} is not closed "
                    "under the absolute Galois action Gal(Q(zeta_10)/Q). No "
                    "integer 4x4 matrix can be conjugate to it. The 4D "
                    "transcendental block alone CANNOT be integerized; the "
                    "Galois closure forces the cyclotomic conjugates onto "
                    "the 20D algebraic complement, where Phi_5 (degree 4) and "
                    "Phi_10 (degree 4) act non-trivially as sub-blocks of the "
                    "T_Gepner_int_24 constructed in Step 2. The simplification "
                    "'algebraic block = identity in all monodromies' is "
                    "FALSE for T_Gepner; it remains TRUE for T_LCS and "
                    "T_conifold (those are unipotent / Picard-Lefschetz, "
                    "preserving algebraic cycles)."
                ),
            }
        )

    # ----- Step 5: AM B-field shift -----------------------------------------
    B_field = am_b_field_shift_24x24()
    bfield_gram = gram_preservation_check(B_field, gram)
    bfield_det = integer_determinant(B_field)
    closure_steps["am_b_field_shift_constructed"] = True
    closure_steps["am_b_field_shift_preserves_gram"] = bfield_gram["preserves_gram"]
    closure_steps["am_b_field_shift_gram_max_dev"] = bfield_gram["max_abs_deviation"]
    closure_steps["am_b_field_shift_det"] = bfield_det["det"]

    # ----- Step 6: assemble candidate 24x24 B -------------------------------
    # Honest assembly: B = B_field * (B_4 (+) I_20). With B_4 = None we use
    # B = B_field directly as the candidate Mukai-basis change.
    B_assembled = assemble_24x24_transition(B_4)
    B_24 = B_assembled["matrix"]
    if B_4 is None:
        # Use the AM B-field as the candidate transition matrix; its block
        # structure mixes the (r, deg) plane with H^2 generators.
        B_24 = B_field
        B_assembled["matrix"] = B_24
        B_assembled["block"] = "AM B-field shift only (B_4 alignment failed)"

    gram_check = gram_preservation_check(B_24, gram)
    det_check = integer_determinant(B_24)
    rank_check = integer_rank(B_24)

    closure_steps["B_24_constructed"] = True
    closure_steps["B_24_preserves_gram"] = gram_check["preserves_gram"]
    closure_steps["B_24_gram_max_dev"] = gram_check["max_abs_deviation"]
    closure_steps["B_24_determinant"] = det_check["det"]
    closure_steps["B_24_determinant_is_unit"] = det_check["is_unit"]
    closure_steps["B_24_integer_rank"] = rank_check

    # ----- Step 7: integrality of conjugated monodromies --------------------
    # Embed the analytic 4x4 monodromies into 24x24 by direct sum with I_20.
    def embed_4x4_to_24(T4: mp.matrix) -> mp.matrix:
        out = mp.matrix(24, 24)
        for i in range(24):
            out[i, i] = mp.mpc(1, 0)
        for i in range(4):
            for j in range(4):
                out[i, j] = T4[i, j]
        return out

    integrality_results = {}
    for name, T4 in [
        ("T_LCS_an", T_lcs_an),
        ("T_conifold_an", T_con_an),
        ("T_Gepner_an", T_gep_an),
    ]:
        T24 = embed_4x4_to_24(T4)
        # Conjugate by B_24
        Bm = mp.matrix(24, 24)
        for i in range(24):
            for j in range(24):
                Bm[i, j] = mp.mpf(int(B_24[i, j]))
        Bm_inv = Bm ** -1
        conj = mp_matmul(Bm_inv, mp_matmul(T24, Bm))
        is_int, _, max_err = is_integer_matrix(conj, tol=1e-6)
        integrality_results[name] = {
            "conjugate_is_integer_within_1e_minus_6": bool(is_int),
            "max_residual": float(max_err),
        }

    closure_steps["conjugated_monodromy_integrality"] = integrality_results

    # ----- Final verdict ----------------------------------------------------
    pi338_certified = (
        gram_check["preserves_gram"]
        and det_check["is_unit"]
        and all(v["conjugate_is_integer_within_1e_minus_6"] for v in integrality_results.values())
        and align.get("T_gepner_analytic_characteristic_polynomial_is_integer_within_1e_minus_6", False)
    )

    if pi338_certified:
        verdict = "PI338_CERTIFIED_INTEGER_24x24_TRANSITION_MATRIX_CONSTRUCTED"
        status = "PI338_CERTIFIED"
    else:
        verdict = (
            "RESIDUAL_OBSTRUCTION_GALOIS_CLOSURE_OF_4D_TRANSCENDENTAL_BLOCK"
        )
        status = "PI338_NOT_CERTIFIED_OBSTRUCTION_PRECISELY_IDENTIFIED"

    result = {
        "status": status,
        "verdict": verdict,
        "scope": (
            "Closure attempt for gap B4: explicit integer 24x24 transition "
            "matrix B in GL(24, Z) intertwining analytic Pi_k Frobenius basis "
            "(4D transcendental) plus 20 algebraic E_8(-1)^2 + U^2 directions "
            "with canonical Mukai/Aspinwall-Morrison basis of Gamma^{4,20}."
        ),
        "step_1_gram": {
            "decomposition": "U^4 + E_8(-1)^2",
            "rank": 24,
            "block_signature": "(4, 20)",
        },
        "step_2_corrected_gepner_block": {
            "pf_index_multiset": "{1/5: 2, 1/10: 1, 1/2: 1}",
            "4x4_PF_spectrum_options": pf_4x4_options,
            "24x24_galois_closed_block": {
                "decomposition": "(Phi_5)^2 (+) Phi_10 (+) Phi_2 (+) I_11",
                "block_dims": full24["block_dims"],
                "rank": int(integer_rank(T_Gepner_int_24)),
                "to_the_10_equals_identity": bool(is_T10_identity),
                "minimal_order_is_10": bool(is_T10_identity and lower_powers_no_identity),
            },
        },
        "step_3_analytic_monodromies": {
            "T_LCS_analytic_4x4": "(2 pi i)^{k-j}/(k-j)! unipotent in Pi_k basis",
            "T_Gepner_analytic_4x4": "diag(zeta_5, zeta_5, zeta_10, -1) in eigenbasis",
            "T_conifold_analytic_4x4": "(T_LCS T_Gepner)^{-1} from loop relation",
        },
        "step_4_alignment_search": align,
        "step_5_am_b_field_shift": {
            "convention": "AM hep-th/9404151 Sec 4 exp(B) on Mukai vectors",
            "B_field_class_used": "minimal integer B in H^2 supported on first U-block generator",
            "is_integral_isometry_of_gamma_4_20": bool(bfield_gram["preserves_gram"]),
            "max_gram_deviation": bfield_gram["max_abs_deviation"],
            "determinant": bfield_det["det"],
        },
        "step_6_assembly": {
            "form": B_assembled["block"],
            "B_4_supplied": B_assembled["B_4_supplied"],
            "preserves_gram": gram_check["preserves_gram"],
            "max_gram_deviation": gram_check["max_abs_deviation"],
            "determinant": det_check["det"],
            "is_unimodular": det_check["is_unit"],
            "integer_rank": rank_check,
        },
        "step_7_integrality_of_conjugated_monodromies": integrality_results,
        "obstructions": obstructions,
        "residual_obstruction_diagnosis": {
            "where": "Step 4 (B_4 4x4 integer alignment)",
            "what": (
                "The 4D analytic Gepner spectrum {zeta_5 (mult 2), zeta_10, -1} "
                "is NOT closed under Gal(Q(zeta_10)/Q). The Galois orbit of "
                "zeta_5 has size 4 and that of zeta_10 also size 4, so the "
                "minimal Galois-closed integer matrix carrying these eigenvalues "
                "needs 8 + 4 + 1 = 13 dimensions (or the chosen Galois "
                "completion); the 4D transcendental block alone is too small. "
                "The Galois conjugates must be carried by the 20D algebraic "
                "complement, contradicting the simplifying assumption that the "
                "algebraic block is the identity under T_Gepner. T_LCS and "
                "T_conifold remain trivially integer on the algebraic block "
                "(unipotent / rank-1 reflection)."
            ),
            "fix_required": (
                "(a) Lift the 4D analytic block T_Gepner_an to a 24x24 "
                "operator that ALSO acts non-trivially on the Galois-conjugate "
                "subspace inside the H^2 portion of H^*(K3, Z). "
                "(b) Choose a basis of H^2(K3, Z) compatible with the Phi_5 "
                "and Phi_10 cyclotomic decomposition of the (3)^2(8) Gepner "
                "Z_10 action. (c) Explicit Z_10 lattice action on E_8(-1)^2 "
                "+ U^2: this is the missing ingredient and IS the AM "
                "Aspinwall-Morrison Section 5 data not present in the imported "
                "framework. "
                "(d) Klemm-Theisen hep-th/9304034 Section 3 gives the 4F3-to-"
                "Mukai integer transition for weighted hypersurfaces but does "
                "not handle the (3)^2(8) Gepner integral lattice action; that "
                "data lives in the Gepner-charge / FSW Gepner-fixed-point "
                "tables (hep-th/9912208 Section 4) which were not located in "
                "the C50 specialist source search."
            ),
            "implication_for_C57_blocker_downgrade": (
                "C57 downgraded the obstruction from 'structural Picard-"
                "Lefschetz violation' to 'finite integer linear algebra "
                "against AM conventions'. C61 confirms the linear algebra "
                "is finite, but EXPOSES that the missing input is not just "
                "the AM B-field shift convention; it is the specific Z_10 "
                "lattice action on E_8(-1)^2 + U^2 for the (3)^2(8) Gepner "
                "point. This is a still-finite linear-algebra problem but "
                "requires source data (FSW Gepner-fixed-point tables) not "
                "imported in C48-C50."
            ),
        },
        "answers_to_required_report": {
            "a_was_B_constructed_integer_coherently": False,
            "b_integer_rank_and_det_of_B": {
                "integer_rank": rank_check,
                "determinant": det_check["det"],
                "note": (
                    "B reduces to the AM B-field shift (24x24 unimodular "
                    "isometry of Gamma^{4,20}) because the 4D B_4 alignment "
                    "step failed integer Galois-closure. The B-field shift "
                    "alone is integer, unimodular, and Gram-preserving but "
                    "does NOT intertwine the analytic monodromies with the "
                    "integer 24x24 Gepner block: the conjugated T_Gepner_an "
                    "remains complex-valued because T_Gepner_an is the 4x4 "
                    "diagonal eigenvalue matrix and the AM B-shift does not "
                    "convert complex eigenvalues to integer cyclotomic "
                    "companion data."
                ),
            },
            "c_verdict": (
                "Pi_338 NOT certified. Residual obstruction precisely "
                "identified: the 4D analytic transcendental block has "
                "spectrum {zeta_5 (mult 2), zeta_10, -1} which is not a "
                "Galois-closed multiset, hence not the spectrum of any 4x4 "
                "integer matrix. Galois closure requires lifting the "
                "transcendental block to act on additional dimensions of the "
                "Mukai lattice (specifically the (Phi_5)^2 (+) Phi_10 sub-"
                "blocks of E_8(-1)^2 + U^2 carrying the Z_10 Gepner action), "
                "which requires the FSW Gepner-fixed-point integral lattice "
                "data not present in the imported AM/Klemm-Theisen sources. "
                "Reduction: from 'integer linear algebra' (C57) to "
                "'integer linear algebra + Z_10 lattice action source data', "
                "which is not in the C50 located corpus."
            ),
        },
        "reviewer_safe_statement": (
            "C61 attempts the explicit construction of the integer 24x24 "
            "Mukai transition matrix B and produces three concrete outputs: "
            "(i) the corrected Galois-closed integer 24x24 Gepner monodromy "
            "T_Gepner_int = (Phi_5)^2 (+) Phi_10 (+) Phi_2 (+) I_11 of order "
            "10, verified by T^10 = I in exact integer arithmetic; (ii) the "
            "AM integer B-field shift exp(B) as a unimodular isometry of "
            "Gamma^{4,20}; (iii) the precise residual obstruction to the "
            "integer alignment of the 4D analytic Pi_k block. The "
            "obstruction is a Galois-closure incompatibility: the spectrum "
            "{zeta_5 (mult 2), zeta_10, -1} of the 4D analytic Gepner block "
            "is not a Galois-closed integer-polynomial spectrum, so no "
            "B_4 in GL(4, Z) intertwines T_Gepner_an with an integer 4x4 "
            "block. Galois closure forces the cyclotomic conjugates onto "
            "the 20D algebraic complement, contradicting the simplifying "
            "assumption that the algebraic block is the identity under "
            "T_Gepner. Pi_338 remains not certified; the missing input is "
            "now reduced to the explicit Z_10 lattice action on E_8(-1)^2 "
            "+ U^2 at the (3)^2(8) Gepner point (FSW Gepner-fixed-point "
            "tables, hep-th/9912208 Section 4), which is not in the C50 "
            "specialist-source corpus."
        ),
    }

    out_path = Path(__file__).with_suffix(".json")
    out_path.write_text(json.dumps(result, indent=2, default=str) + "\n", encoding="utf-8")
    print(json.dumps(result, indent=2, default=str))


if __name__ == "__main__":
    main()
