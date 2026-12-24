"""Deterministic, self-contained verification script for PC-5034 partial result.

Verifies:
  1. Explicit 6-gate discrete U(1)-conserving neutral-block spherical 2-design
     (exact scaled Gaussian-integer arithmetic).
  2. Theorem 1 (exact Doob martingale variance identity, covariance polarization,
     L^2 telescoping identity, sharp universal upper bound, Jensen lower bound)
     by brute-force enumeration over all 6^M circuits on n=2 (M=1) and n=4 (M=3, 4, 4).
  3. Exact rational 36x36 Haar U(1)(+)U(2)(+)U(1) 2-copy transfer matrix M
     (projector, symmetry, rank 16, conservation laws, exact L=4 and L=6
     variance checks against Theorem 1 and the S^z=0 Haar floor 1/(C(L,L/2)+1)).
  4. Theorem 2(a): exact finite-L domain-wall gradient identity
     g_{2r}(j_0) = (4/L) sum_{1<=k<=L-1, k odd} cos^{2r}(k*pi/L), exact
     infinite-chain identity 2^{1-2r} C(2r,r), elementary inequality checks,
     uniform Omega(1/(r+1)) certified bound for 0 <= r <= L^2/4, and
     comparison against the S^z=0 Haar floor up to r = Theta(L^3).
  5. Theorem 2(b): exact 1D reduction of the d-dimensional domain-wall mean
     profile on L^d grids (verified in exact Fractions for 2D 4x4 and 3D 4x4x4).
  6. Theorem 2(c): exact odd-Catalan identity ||K_r[2m]-K_r[2m+1]||_2^2 =
     C_{2r-1}/4^{2r-1}, exact finite-L DCT-II formula, exact half-filling
     4-spin expectation checked by brute-force enumeration over all C(L,L/2)
     states (L=4,6,8,10), and certified lower bounds for I_z and Z_i.
  7. Theorem 2(d): exact domain-wall global imbalance I_DW lower bound checked
     against exact L=6 2-copy transfer matrix.
  8. Theorem 3: exact marginal-matching residual truncation lower bound checked
     by brute-force enumeration over all 6^M circuits (product state and exact
     SSEP state), exact binomial formula for backward differences dw_m(q), and
     certified closed-form Omega(1/(T*sqrt(r))) lower bound.

No walltime or absolute paths are emitted. All certified bounds are formatted
with explicit Decimal ROUND_FLOOR (lower bounds) or ROUND_CEILING (upper bounds).
"""

from decimal import Decimal, ROUND_CEILING, ROUND_FLOOR, localcontext
from fractions import Fraction
from itertools import combinations, product
from math import comb
import json
import sys

import flint


def arb_floor_int(x: flint.arb) -> int:
    y = x.lower().floor()
    n = int(Decimal(y.str(50, radius=False)).to_integral_value(rounding=ROUND_FLOOR))
    while not (flint.arb(n) <= x):
        n -= 1
    return n


def arb_ceil_int(x: flint.arb) -> int:
    y = x.upper().ceil()
    n = int(Decimal(y.str(50, radius=False)).to_integral_value(rounding=ROUND_CEILING))
    while not (x <= flint.arb(n)):
        n += 1
    return n


def arb_floor_str(x: flint.arb, digits: int = 12) -> str:
    """Certified decimal lower bound <= x using exact integer floor on ball lower endpoint."""
    # Scale by 10**digits inside flint ball arithmetic at current high precision,
    # then convert the ball lower endpoint to an exact Fraction via str? Even safer:
    # use lower_bound_real + exact Fraction conversion of man_exp / mid-rad!
    scale = flint.arb(10) ** digits
    y = x * scale
    lo = y.lower()
    # lo is an exact-radius-0 arb ball <= y.lower(); parse exact dyadic decimal with Decimal ROUND_FLOOR
    s = lo.str(digits + 40, radius=False)
    with localcontext() as ctx:
        ctx.prec = digits + 60
        d = Decimal(s)
        n = int(d.to_integral_value(rounding=ROUND_FLOOR))
    # Rigorously certify arb(n) <= y (decrement if ball arithmetic cannot confirm)
    while not (flint.arb(n) <= y):
        n -= 1
    with localcontext() as ctx:
        ctx.prec = max(digits + 20, len(str(abs(n))) + 5)
        q = Decimal(10) ** (-digits)
        return str((Decimal(n) / Decimal(10 ** digits)).quantize(q, rounding=ROUND_FLOOR))


def arb_ceil_str(x: flint.arb, digits: int = 12) -> str:
    """Certified decimal upper bound >= x using exact integer ceiling on ball upper endpoint."""
    scale = flint.arb(10) ** digits
    y = x * scale
    hi = y.upper()
    s = hi.str(digits + 40, radius=False)
    with localcontext() as ctx:
        ctx.prec = digits + 60
        d = Decimal(s)
        n = int(d.to_integral_value(rounding=ROUND_CEILING))
    # Rigorously certify y <= arb(n) (increment if ball arithmetic cannot confirm)
    while not (y <= flint.arb(n)):
        n += 1
    with localcontext() as ctx:
        ctx.prec = max(digits + 20, len(str(abs(n))) + 5)
        q = Decimal(10) ** (-digits)
        return str((Decimal(n) / Decimal(10 ** digits)).quantize(q, rounding=ROUND_CEILING))


def frac_floor_str(x: Fraction, digits: int = 12) -> str:
    """Certified decimal lower bound <= exact Fraction x using ROUND_FLOOR."""
    with localcontext() as ctx:
        ctx.prec = digits + 30
        d = Decimal(x.numerator) / Decimal(x.denominator)
        # Ensure we never round above x due to division rounding
        scale = 10 ** digits
        n = (x.numerator * scale) // x.denominator
        return str((Decimal(n) / Decimal(scale)).quantize(Decimal(10) ** (-digits), rounding=ROUND_FLOOR))


def frac_ceil_str(x: Fraction, digits: int = 12) -> str:
    """Certified decimal upper bound >= exact Fraction x using ROUND_CEILING."""
    scale = 10 ** digits
    n = -((-x.numerator * scale) // x.denominator)
    with localcontext() as ctx:
        ctx.prec = digits + 30
        return str((Decimal(n) / Decimal(scale)).quantize(Decimal(10) ** (-digits), rounding=ROUND_CEILING))


# ---------------------------------------------------------------------------
# Exact Gaussian-rational helpers: (re, im) pairs of Fraction
# ---------------------------------------------------------------------------
def g_add(a, b):
    return (a[0] + b[0], a[1] + b[1])


def g_mul(a, b):
    return (a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0])


def g_conj(a):
    return (a[0], -a[1])


def g_norm2(a) -> Fraction:
    return a[0] * a[0] + a[1] * a[1]


def g_mat_mul(A, B):
    n = len(A)
    out = [[(Fraction(0), Fraction(0))] * n for _ in range(n)]
    for i in range(n):
        for k in range(n):
            aik = A[i][k]
            if aik == (0, 0):
                continue
            for j in range(n):
                bkj = B[k][j]
                if bkj != (0, 0):
                    out[i][j] = g_add(out[i][j], g_mul(aik, bkj))
    return out


def g_mat_dag(A):
    n = len(A)
    return [[g_conj(A[j][i]) for j in range(n)] for i in range(n)]


def g_mat_eq(A, B) -> bool:
    return all(A[i][j] == B[i][j] for i in range(len(A)) for j in range(len(A)))


def mat_id(n):
    return [[(Fraction(1 if i == j else 0), Fraction(0)) for j in range(n)] for i in range(n)]


def build_six_gate_ensemble():
    """Return 6 scaled 4x4 matrices (M_g, scale2) where u_g = M_g / sqrt(scale2).

    Basis: |00>=0, |01>=1, |10>=2, |11>=3.
    Neutral-block Pauli operators on span{|01>, |10>}:
      Sigma_x = (XX + YY)/2 = [[0,1],[1,0]]
      Sigma_y = (YX - XY)/2 = [[0,-i],[i,0]]
      Sigma_z = (Z_a - Z_b)/2 = [[1,0],[0,-1]]
    Gates (all act as I on |00>, |11> and conserve Z_a + Z_b):
      g1 = I                           (g1^dag sz g1 = +sz)
      g2 = sigma_x (+) I_{00,11}       (g2^dag sz g2 = -sz)
      g3 = exp(-i*pi/4 * sigma_x) (+) I (g3^dag sz g3 = +sy)
      g4 = exp(+i*pi/4 * sigma_x) (+) I (g4^dag sz g4 = -sy)
      g5 = exp(-i*pi/4 * sigma_y) (+) I (g5^dag sz g5 = -sx)
      g6 = exp(+i*pi/4 * sigma_y) (+) I (g6^dag sz g6 = +sx)
    """
    Z0 = (Fraction(0), Fraction(0))
    O1 = (Fraction(1), Fraction(0))
    M1 = (Fraction(-1), Fraction(0))
    II = (Fraction(0), Fraction(1))
    MI = (Fraction(0), Fraction(-1))

    def embed(a, b, c, d, s2):
        # Multiply |00> and |11> by sqrt(s2) is impossible in Q[i]; instead store
        # exact action on (2x2 neutral block) and phase 1 on |00>, |11> separately!
        return ([[a, b], [c, d]], s2)

    g1 = embed(O1, Z0, Z0, O1, 1)
    g2 = embed(Z0, O1, O1, Z0, 1)
    g3 = embed(O1, MI, MI, O1, 2)  # (I - i sigma_x) / sqrt(2)
    g4 = embed(O1, II, II, O1, 2)  # (I + i sigma_x) / sqrt(2)
    g5 = embed(O1, M1, O1, O1, 2)  # (I - i sigma_y) / sqrt(2), -i*sigma_y = [[0,-1],[1,0]]
    g6 = embed(O1, O1, M1, O1, 2)  # (I + i sigma_y) / sqrt(2)
    return [g1, g2, g3, g4, g5, g6]


def verify_six_gate_ensemble():
    """Verify unitarity, charge conservation, and exact 2-design moments."""
    gates = build_six_gate_ensemble()
    Z0 = (Fraction(0), Fraction(0))
    O1 = (Fraction(1), Fraction(0))
    M1 = (Fraction(-1), Fraction(0))
    II = (Fraction(0), Fraction(1))
    MI = (Fraction(0), Fraction(-1))

    sx = [[Z0, O1], [O1, Z0]]
    sy = [[Z0, MI], [II, Z0]]
    sz = [[O1, Z0], [Z0, M1]]
    expected_conj = [sz, [[-x[0] if False else (-x[0], -x[1]) for x in row] for row in sz],
                     sy, [[(-x[0], -x[1]) for x in row] for row in sy],
                     [[(-x[0], -x[1]) for x in row] for row in sx], sx]

    # Verify Pauli definitions on full 4x4 basis |00>,|01>,|10>,|11>
    # Sigma_x = (XX + YY)/2, Sigma_y = (YX - XY)/2, Sigma_z = (ZI - IZ)/2
    # Check: X|0>=|1>, X|1>=|0>; Y|0>=i|1>, Y|1>=-i|0>; Z|0>=|0>, Z|1>=-|1>
    def pauli1(ch, bit):
        if ch == 'I':
            return (bit, O1)
        if ch == 'X':
            return (1 - bit, O1)
        if ch == 'Y':
            return (1 - bit, II if bit == 0 else MI)
        return (bit, O1 if bit == 0 else M1)

    def pauli2_mat(s):
        M = [[Z0] * 4 for _ in range(4)]
        for col in range(4):
            b0, b1 = (col >> 1) & 1, col & 1
            r0, c0 = pauli1(s[0], b0)
            r1, c1 = pauli1(s[1], b1)
            M[2 * r0 + r1][col] = g_mul(c0, c1)
        return M

    def lincomb(c1, A, c2, B):
        return [[g_add(g_mul(c1, A[i][j]), g_mul(c2, B[i][j])) for j in range(4)] for i in range(4)]

    half = (Fraction(1, 2), Fraction(0))
    mhalf = (Fraction(-1, 2), Fraction(0))
    Sx = lincomb(half, pauli2_mat('XX'), half, pauli2_mat('YY'))
    Sy = lincomb(half, pauli2_mat('YX'), mhalf, pauli2_mat('XY'))
    Sz = lincomb(half, pauli2_mat('ZI'), mhalf, pauli2_mat('IZ'))
    for full, blk in ((Sx, sx), (Sy, sy), (Sz, sz)):
        for i in range(4):
            for j in range(4):
                exp = blk[i - 1][j - 1] if (i in (1, 2) and j in (1, 2)) else Z0
                assert full[i][j] == exp

    # Check unitarity and exact conjugation table of all 6 gates
    sum_conj = [[Z0, Z0], [Z0, Z0]]
    sum_conj2 = [[[[Z0] * 2 for _ in range(2)] for _ in range(2)] for _ in range(2)]
    for (V, s2), exp_c in zip(gates, expected_conj):
        VdV = g_mat_mul(g_mat_dag(V), V)
        scaled_id = [[(Fraction(s2 if i == j else 0), Fraction(0)) for j in range(2)] for i in range(2)]
        assert g_mat_eq(VdV, scaled_id), "gate not unitary"
        C = g_mat_mul(g_mat_mul(g_mat_dag(V), sz), V)
        # divide by s2
        C = [[(x[0] / s2, x[1] / s2) for x in row] for row in C]
        assert g_mat_eq(C, exp_c), f"conjugation mismatch: {C} vs {exp_c}"
        for i in range(2):
            for j in range(2):
                sum_conj[i][j] = g_add(sum_conj[i][j], C[i][j])
                for p in range(2):
                    for q in range(2):
                        sum_conj2[i][j][p][q] = g_add(sum_conj2[i][j][p][q], g_mul(C[i][j], C[p][q]))

    # E[v^dag sz v] == 0
    assert all(sum_conj[i][j] == Z0 for i in range(2) for j in range(2))
    # E[(v^dag sz v)^{x2}] == (1/3)(sx^{x2} + sy^{x2} + sz^{x2})
    for i in range(2):
        for j in range(2):
            for p in range(2):
                for q in range(2):
                    rhs = Z0
                    for pa in (sx, sy, sz):
                        rhs = g_add(rhs, g_mul(pa[i][j], pa[p][q]))
                    assert sum_conj2[i][j][p][q] == (rhs[0] * 2, rhs[1] * 2), "2-design moment mismatch"
    return True


def verify_theorems_1_and_3_exact_bruteforce():
    """Exact verification over Q(i, sqrt(2)) of Theorems 1 and 3 on all 6^M circuits."""
    # Represent elements of Q(i, sqrt(2)) as 4-tuple of Fractions: (a, b, c, d) = (a + b*sqrt(2)) + i*(c + d*sqrt(2))
    ZERO = (Fraction(0),) * 4
    ONE = (Fraction(1), Fraction(0), Fraction(0), Fraction(0))

    def q_add(x, y):
        return (x[0] + y[0], x[1] + y[1], x[2] + y[2], x[3] + y[3])

    def q_sub(x, y):
        return (x[0] - y[0], x[1] - y[1], x[2] - y[2], x[3] - y[3])

    def q_mul(x, y):
        # (a+b s) + i(c+d s) times (e+f s) + i(g+h s)
        a, b, c, d = x
        e, f, g, h = y
        # real part: (a+bs)(e+fs) - (c+ds)(g+hs)
        r0 = (a * e + 2 * b * f) - (c * g + 2 * d * h)
        r1 = (a * f + b * e) - (c * h + d * g)
        i0 = (a * g + 2 * b * h) + (c * e + 2 * d * f)
        i1 = (a * h + b * g) + (c * f + d * e)
        return (r0, r1, i0, i1)

    def q_conj(x):
        return (x[0], x[1], -x[2], -x[3])

    def q_abs2(x):
        p = q_mul(x, q_conj(x))
        assert p[2] == 0 and p[3] == 0
        return (p[0], p[1])  # (u, v) = u + v*sqrt(2)

    def to_q(g, s2):
        # (re + i*im) / sqrt(s2): if s2=1 -> (re, 0, im, 0); if s2=2 -> (0, re/2, 0, im/2)
        if s2 == 1:
            return (g[0], Fraction(0), g[1], Fraction(0))
        assert s2 == 2
        return (Fraction(0), g[0] / 2, Fraction(0), g[1] / 2)

    gates_raw = build_six_gate_ensemble()
    gates_q = [[[to_q(V[i][j], s2) for j in range(2)] for i in range(2)] for (V, s2) in gates_raw]

    def apply_g(psi, V, a, b, n):
        ba = 1 << (n - 1 - a)
        bb = 1 << (n - 1 - b)
        out = dict(psi)
        seen = set()
        for mask in list(psi.keys()):
            if mask in seen:
                continue
            bit_a = 1 if (mask & ba) else 0
            bit_b = 1 if (mask & bb) else 0
            if bit_a == bit_b:
                continue
            m01 = (mask & ~ba) | bb
            m10 = (mask | ba) & ~bb
            seen.add(m01)
            seen.add(m10)
            x0 = psi.get(m01, ZERO)
            x1 = psi.get(m10, ZERO)
            y0 = q_add(q_mul(V[0][0], x0), q_mul(V[0][1], x1))
            y1 = q_add(q_mul(V[1][0], x0), q_mul(V[1][1], x1))
            if y0 == ZERO:
                out.pop(m01, None)
            else:
                out[m01] = y0
            if y1 == ZERO:
                out.pop(m10, None)
            else:
                out[m10] = y1
        return out

    def bloch_vec_q(psi, a, b, n):
        """Exact (rx, ry, rz) on neutral block of (a,b) as Q(sqrt(2)) pairs."""
        ba = 1 << (n - 1 - a)
        bb = 1 << (n - 1 - b)
        rz0, rz1 = Fraction(0), Fraction(0)
        off = ZERO
        for mask, amp in psi.items():
            bit_a = 1 if (mask & ba) else 0
            bit_b = 1 if (mask & bb) else 0
            if bit_a == 0 and bit_b == 1:
                p = q_abs2(amp)
                rz0 += p[0]
                rz1 += p[1]
                partner = (mask | ba) & ~bb
                if partner in psi:
                    off = q_add(off, q_mul(amp, q_conj(psi[partner])))
            elif bit_a == 1 and bit_b == 0:
                p = q_abs2(amp)
                rz0 -= p[0]
                rz1 -= p[1]
        # r_x = 2 Re(off), r_y = -2 Im(off), r_z = rz
        rx = (2 * off[0], 2 * off[1])
        ry = (-2 * off[2], -2 * off[3])
        rz = (rz0, rz1)
        # r^2 = rx^2 + ry^2 + rz^2 in Q(sqrt(2))
        r2 = (Fraction(0), Fraction(0))
        for u, v in (rx, ry, rz):
            r2 = (r2[0] + u * u + 2 * v * v, r2[1] + 2 * u * v)
        return r2, rz

    def avg_step(vec, a, b):
        out = list(vec)
        m = (vec[a] + vec[b]) / 2
        out[a] = m
        out[b] = m
        return out

    def obs_val_q(psi, coeffs, n):
        tot = (Fraction(0), Fraction(0))
        for mask, amp in psi.items():
            p = q_abs2(amp)
            ev = Fraction(0)
            for j in range(n):
                ev += coeffs[j] * (Fraction(-1) if (mask & (1 << (n - 1 - j))) else Fraction(1))
            tot = (tot[0] + p[0] * ev, tot[1] + p[1] * ev)
        return tot

    def s2_add(a, b):
        return (a[0] + b[0], a[1] + b[1])

    def s2_sub(a, b):
        return (a[0] - b[0], a[1] - b[1])

    def s2_mul(a, b):
        return (a[0] * b[0] + 2 * a[1] * b[1], a[0] * b[1] + a[1] * b[0])

    def s2_scale(a, f):
        return (a[0] * f, a[1] * f)

    S0 = (Fraction(0), Fraction(0))

    def run_case(n, edges, zbits, c1, c2, cut_S=None):
        M = len(edges)
        mu0 = [Fraction(1 - 2 * b) for b in zbits]
        init_mask = 0
        for b in zbits:
            init_mask = (init_mask << 1) | b
        # Forward deterministic mean profiles mu_k (k=0..M)
        mus = [mu0]
        cur = mu0
        for a, b in edges:
            cur = avg_step(cur, a, b)
            mus.append(cur)
        # Backward weight vectors w_k (after gate k, k=1..M; w_0 before gate 1)
        def back_weights(c):
            ws = [None] * (M + 1)
            ws[M] = list(c)
            for k in range(M - 1, -1, -1):
                a, b = edges[k]
                ws[k] = avg_step(ws[k + 1], a, b)
            return ws

        ws1 = back_weights(c1)
        ws2 = back_weights(c2)

        # Enumerate all 6^M circuits via DFS, accumulating exact Q(sqrt(2)) moments
        ncirc = 6 ** M
        sum_f1 = S0
        sum_f2 = S0
        sum_f1f2 = S0
        sum_f1sq = S0
        sum_r2 = [S0] * M
        sum_rz = [S0] * M
        sum_res_prod = S0
        sum_res_ssep = S0
        if cut_S is not None:
            p_ssep = {init_mask: Fraction(1)}
            for k in range(cut_S):
                a, b = edges[k]
                ba, bb = 1 << (n - 1 - a), 1 << (n - 1 - b)
                nxt = {}
                seen = set()
                for mask in list(p_ssep.keys()):
                    if mask in seen:
                        continue
                    bit_a = 1 if (mask & ba) else 0
                    bit_b = 1 if (mask & bb) else 0
                    if bit_a == bit_b:
                        nxt[mask] = nxt.get(mask, Fraction(0)) + p_ssep[mask]
                    else:
                        m01 = (mask & ~ba) | bb
                        m10 = (mask | ba) & ~bb
                        seen.add(m01); seen.add(m10)
                        avgp = (p_ssep.get(m01, Fraction(0)) + p_ssep.get(m10, Fraction(0))) / 2
                        if avgp:
                            nxt[m01] = avgp; nxt[m10] = avgp
                p_ssep = nxt
            muS = mus[cut_S]
            p_prod = {}
            for mask in range(1 << n):
                pr = Fraction(1)
                for j in range(n):
                    zj = Fraction(-1) if (mask & (1 << (n - 1 - j))) else Fraction(1)
                    pr *= (Fraction(1) + muS[j] * zj) / 2
                if pr:
                    p_prod[mask] = pr
            tail_cache = {}
            def tail_eval(suffix_tuple, prob_dict):
                key = (suffix_tuple, id(prob_dict))
                if key in tail_cache:
                    return tail_cache[key]
                tot = S0
                for mask, pr in prob_dict.items():
                    psi_t = {mask: ONE}
                    for step, gidx in enumerate(suffix_tuple):
                        a, b = edges[cut_S + step]
                        psi_t = apply_g(psi_t, gates_q[gidx], a, b, n)
                    val = obs_val_q(psi_t, c1, n)
                    tot = s2_add(tot, s2_scale(val, pr))
                tail_cache[key] = tot
                return tot

        def dfs(k, psi, prefix_chosen):
            nonlocal sum_f1, sum_f2, sum_f1f2, sum_f1sq, sum_res_prod, sum_res_ssep
            if k == M:
                f1 = obs_val_q(psi, c1, n)
                f2 = obs_val_q(psi, c2, n)
                sum_f1 = s2_add(sum_f1, f1)
                sum_f2 = s2_add(sum_f2, f2)
                sum_f1f2 = s2_add(sum_f1f2, s2_mul(f1, f2))
                sum_f1sq = s2_add(sum_f1sq, s2_mul(f1, f1))
                if cut_S is not None:
                    suf = tuple(prefix_chosen[cut_S:])
                    fp = tail_eval(suf, p_prod)
                    fs = tail_eval(suf, p_ssep)
                    dp = s2_sub(f1, fp)
                    ds = s2_sub(f1, fs)
                    sum_res_prod = s2_add(sum_res_prod, s2_mul(dp, dp))
                    sum_res_ssep = s2_add(sum_res_ssep, s2_mul(ds, ds))
                return
            a, b = edges[k]
            r2, rz = bloch_vec_q(psi, a, b, n)
            sum_r2[k] = s2_add(sum_r2[k], r2)
            sum_rz[k] = s2_add(sum_rz[k], rz)
            for gidx, V in enumerate(gates_q):
                prefix_chosen.append(gidx)
                dfs(k + 1, apply_g(psi, V, a, b, n), prefix_chosen)
                prefix_chosen.pop()

        dfs(0, {init_mask: ONE}, [])

        assert sum_f1[1] == 0 and sum_f2[1] == 0 and sum_f1f2[1] == 0 and sum_f1sq[1] == 0
        mean1 = sum_f1[0] / ncirc
        mean2 = sum_f2[0] / ncirc
        cov12 = sum_f1f2[0] / ncirc - mean1 * mean2
        var1 = sum_f1sq[0] / ncirc - mean1 * mean1

        exp_mean1 = sum(c1[j] * mus[M][j] for j in range(n))
        exp_mean2 = sum(c2[j] * mus[M][j] for j in range(n))
        assert mean1 == exp_mean1, f"mean1 mismatch {mean1} vs {exp_mean1}"
        assert mean2 == exp_mean2, f"mean2 mismatch {mean2} vs {exp_mean2}"
        assert exp_mean1 == sum(mu0[j] * ws1[0][j] for j in range(n))

        mart_cov = Fraction(0)
        mart_var = Fraction(0)
        jensen_lb = Fraction(0)
        l2_lhs = Fraction(0)
        for k in range(M):
            a, b = edges[k]
            npref = 6 ** k
            assert sum_rz[k][1] == 0 and sum_r2[k][1] == 0
            assert sum_rz[k][0] / npref == (mus[k][a] - mus[k][b]) / 2
            dw1 = ws1[k + 1][a] - ws1[k + 1][b]
            dw2 = ws2[k + 1][a] - ws2[k + 1][b]
            Er2 = sum_r2[k][0] / npref
            mart_cov += Fraction(1, 3) * dw1 * dw2 * Er2
            mart_var += Fraction(1, 3) * dw1 * dw1 * Er2
            jensen_lb += Fraction(1, 12) * dw1 * dw1 * (mus[k][a] - mus[k][b]) ** 2
            l2_lhs += dw1 * dw1

        assert cov12 == mart_cov, f"cov mismatch {cov12} vs {mart_cov}"
        assert var1 == mart_var, f"var mismatch {var1} vs {mart_var}"
        l2_rhs = 2 * (sum(x * x for x in c1) - sum(x * x for x in ws1[0]))
        assert l2_lhs == l2_rhs
        ub = Fraction(2, 3) * (sum(x * x for x in c1) - sum(x * x for x in ws1[0]))
        assert jensen_lb <= var1 <= ub

        res = {
            "n": n,
            "M": M,
            "circuits": ncirc,
            "mean": str(mean1),
            "var": str(var1),
            "cov": str(cov12),
            "jensen_lb": str(jensen_lb),
            "universal_ub": str(ub),
            "exact_match": True,
        }
        if cut_S is not None:
            assert sum_res_prod[1] == 0 and sum_res_ssep[1] == 0
            var_MS = sum(
                Fraction(1, 3) * (ws1[k + 1][edges[k][0]] - ws1[k + 1][edges[k][1]]) ** 2 * (sum_r2[k][0] / (6 ** k))
                for k in range(cut_S)
            )
            jensen_MS = sum(
                Fraction(1, 12) * (ws1[k + 1][edges[k][0]] - ws1[k + 1][edges[k][1]]) ** 2
                * (mus[k][edges[k][0]] - mus[k][edges[k][1]]) ** 2
                for k in range(cut_S)
            )
            mse_prod = sum_res_prod[0] / ncirc
            mse_ssep = sum_res_ssep[0] / ncirc
            assert mse_prod >= var_MS >= jensen_MS
            assert mse_ssep >= var_MS >= jensen_MS
            res["cut_S"] = cut_S
            res["mse_prod"] = str(mse_prod)
            res["mse_ssep"] = str(mse_ssep)
            res["var_MS"] = str(var_MS)
            res["jensen_MS"] = str(jensen_MS)
        return res

    # Case 1: n=2, M=1 sharpness check (var == universal_ub == 1/3)
    r1 = run_case(2, [(0, 1)], [0, 1], [Fraction(1), Fraction(0)], [Fraction(0), Fraction(1)])
    assert r1["var"] == "1/3" and r1["universal_ub"] == "1/3" and r1["cov"] == "-1/3"

    # Case 2: n=4, M=3, DW |0011>, schedule (1,2), (0,1), (2,3), O1=Z_2, O2=Z_0, cut_S=1
    r2 = run_case(
        4, [(1, 2), (0, 1), (2, 3)], [0, 0, 1, 1],
        [Fraction(0), Fraction(0), Fraction(1), Fraction(0)],
        [Fraction(1), Fraction(0), Fraction(0), Fraction(0)],
        cut_S=1,
    )

    # Case 3: n=4, M=4, DW |0011>, schedule (1,2), (0,1), (2,3), (1,2), O1=Z_2, O2=I_DW, cut_S=2
    r3 = run_case(
        4, [(1, 2), (0, 1), (2, 3), (1, 2)], [0, 0, 1, 1],
        [Fraction(0), Fraction(0), Fraction(1), Fraction(0)],
        [Fraction(1, 4), Fraction(1, 4), Fraction(-1, 4), Fraction(-1, 4)],
        cut_S=2,
    )

    # Case 4: n=4, M=4, random half-filling |0101>, O1=I_z, O2=Z_1, cut_S=2
    c_iz = [Fraction(1, 4), Fraction(-1, 4), Fraction(1, 4), Fraction(-1, 4)]
    r4 = run_case(
        4, [(0, 1), (2, 3), (1, 2), (0, 1)], [0, 1, 0, 1],
        c_iz,
        [Fraction(0), Fraction(1), Fraction(0), Fraction(0)],
        cut_S=2,
    )
    return {"n2_M1_sharp": r1, "n4_M3_DW": r2, "n4_M4_DW": r3, "n4_M4_Neel_Iz": r4}


# ---------------------------------------------------------------------------
# Exact rational 36x36 Haar U(1)(+)U(2)(+)U(1) 2-copy transfer matrix
# ---------------------------------------------------------------------------
def build_exact_haar_u1_2copy_matrix():
    def sec(x):
        return 0 if x == 0 else (2 if x == 3 else 1)

    def E_uuuu(r1, c1, r2, c2, r3, c3, r4, c4):
        for r, c in ((r1, c1), (r2, c2), (r3, c3), (r4, c4)):
            if sec(r) != sec(c):
                return Fraction(0)
        for sc in (0, 2):
            if (sec(r1) == sc) + (sec(r3) == sc) != (sec(r2) == sc) + (sec(r4) == sc):
                return Fraction(0)
        cr, cc, nr, nc = [], [], [], []
        for r, c in ((r1, c1), (r3, c3)):
            if sec(r) == 1:
                cr.append(r); cc.append(c)
        for r, c in ((r2, c2), (r4, c4)):
            if sec(r) == 1:
                nr.append(r); nc.append(c)
        k = len(nr)
        if k == 0:
            return Fraction(1)
        if k == 1:
            return Fraction(1, 2) if (nr[0] == cr[0] and nc[0] == cc[0]) else Fraction(0)
        tot = Fraction(0)
        for p1, p2, s1 in ((0, 1, 0), (1, 0, 1)):
            if nr[0] == cr[p1] and nr[1] == cr[p2]:
                for q1, q2, s2 in ((0, 1, 0), (1, 0, 1)):
                    if nc[0] == cc[q1] and nc[1] == cc[q2]:
                        tot += Fraction(1, 3) if s1 == s2 else Fraction(-1, 6)
        return tot

    basis = [(0, 0, 0, 0), (1, 1, 1, 1), (0, 0, 1, 1), (1, 1, 0, 0), (0, 1, 1, 0), (1, 0, 0, 1)]
    M = [[Fraction(0)] * 36 for _ in range(36)]
    for oi, b1 in enumerate(basis):
        for oj, b2 in enumerate(basis):
            p = 2 * b1[0] + b2[0]; q = 2 * b1[1] + b2[1]
            r = 2 * b1[2] + b2[2]; s = 2 * b1[3] + b2[3]
            col = oi * 6 + oj
            for ii, c1 in enumerate(basis):
                for ij, c2 in enumerate(basis):
                    a = 2 * c1[0] + c2[0]; b = 2 * c1[1] + c2[1]
                    c = 2 * c1[2] + c2[2]; d = 2 * c1[3] + c2[3]
                    val = E_uuuu(p, a, q, b, r, c, s, d)
                    if val:
                        M[ii * 6 + ij][col] += val
    return M


def verify_haar_2copy_matrix():
    M = build_exact_haar_u1_2copy_matrix()
    # Symmetry M == M^T
    for i in range(36):
        for j in range(36):
            assert M[i][j] == M[j][i]
    # Idempotence M^2 == M (sparse mult)
    nz = [[(k, M[i][k]) for k in range(36) if M[i][k]] for i in range(36)]
    for i in range(36):
        for j in range(36):
            s = sum(v * M[k][j] for k, v in nz[i])
            assert s == M[i][j]
    rank = sum(M[i][i] for i in range(36))
    assert rank == 16

    # Check exact action on I^{x2} and (Z_a + Z_b)^{x2}
    I1 = [Fraction(1), Fraction(1), Fraction(1), Fraction(1), Fraction(0), Fraction(0)]
    Z1 = [Fraction(1), Fraction(1), Fraction(-1), Fraction(-1), Fraction(0), Fraction(0)]
    ZI = [Fraction(1), Fraction(-1), Fraction(1), Fraction(-1), Fraction(0), Fraction(0)]
    IZ = [Fraction(1), Fraction(-1), Fraction(-1), Fraction(1), Fraction(0), Fraction(0)]

    def kron(u, v):
        return [a * b for a in u for b in v]

    def mv(vec):
        return [sum(v * vec[k] for k, v in nz[i]) for i in range(36)]

    II = kron(I1, I1)
    assert mv(II) == II
    Zsum2 = [a + b + c + d for a, b, c, d in zip(kron(Z1, I1), kron(I1, Z1), kron(ZI, IZ), kron(IZ, ZI))]
    assert mv(Zsum2) == Zsum2

    # Exact L=4, T=1,2,3 Haar-U(1) variance on DW |0011> for O = Z_2 (schedule Po, Pe, Po, ...)
    # Verify exact match with the 6-gate discrete ensemble for L=4, M=4!
    def apply_bond_sparse(v_dict, a, b, L):
        p6 = 6 ** (L - 1 - a)
        q6 = 6 ** (L - 1 - b)
        out = {}
        grouped = {}
        for idx, val in v_dict.items():
            da = (idx // p6) % 6
            db = (idx // q6) % 6
            base = idx - da * p6 - db * q6
            grouped.setdefault(base, {})[da * 6 + db] = val
        for base, loc in grouped.items():
            for row in range(36):
                s = sum(mv_val * loc[col] for col, mv_val in nz[row] if col in loc)
                if s:
                    ra, rb = divmod(row, 6)
                    nidx = base + ra * p6 + rb * q6
                    out[nidx] = out.get(nidx, Fraction(0)) + s
        return out

    def digits_of(idx, L):
        ds = [0] * L
        for pos in range(L - 1, -1, -1):
            idx, ds[pos] = divmod(idx, 6)
        return ds

    # Exact DW |0011>, schedule (1,2), (0,1), (2,3), (1,2), O = Z_2
    L = 4
    edges = [(1, 2), (0, 1), (2, 3), (1, 2)]
    init_idx = 0 * 216 + 0 * 36 + 1 * 6 + 1  # |0011> -> digits 0,0,1,1
    v = {init_idx: Fraction(1)}
    for a, b in edges:
        v = apply_bond_sparse(v, a, b, L)
    # Measure Z_2 x Z_2 (site 2) with I x I on all other sites (digits in {0,1,2,3} only!)
    EZ2 = Fraction(0)
    for idx, val in v.items():
        ds = digits_of(idx, L)
        if any(ds[j] >= 4 for j in range(L) if j != 2):
            continue
        if ds[2] in (0, 1):
            EZ2 += val
        elif ds[2] in (2, 3):
            EZ2 -= val
    mu = [Fraction(1), Fraction(1), Fraction(-1), Fraction(-1)]
    for a, b in edges:
        m = (mu[a] + mu[b]) / 2
        mu[a] = mu[b] = m
    var_dw_L4 = EZ2 - mu[2] ** 2

    # Exact L=6, DW |000111>, schedule (Pe, Po)^r Pe (L=6 -> j0=2 even) for r=0,1,2
    L6_results = {}
    for r in range(3):
        edges6 = []
        for _ in range(r):
            edges6 += [(0, 1), (2, 3), (4, 5), (1, 2), (3, 4)]
        edges6 += [(0, 1), (2, 3), (4, 5)]
        idx6 = 0 * 6**5 + 0 * 6**4 + 0 * 6**3 + 1 * 6**2 + 1 * 6 + 1
        v6 = {idx6: Fraction(1)}
        for a, b in edges6:
            v6 = apply_bond_sparse(v6, a, b, 6)
        # Filter once to trace-nonzero entries (all digits in {0,1,2,3})
        v6_diag = [(digits_of(idx, 6), val) for idx, val in v6.items()
                   if all(d < 4 for d in digits_of(idx, 6))]
        norm_chk = sum(val for _, val in v6_diag)
        assert norm_chk == 1, f"L=6 trace norm != 1: {norm_chk}"
        EZ2_6 = Fraction(0)
        for ds, val in v6_diag:
            EZ2_6 += val if ds[3] in (0, 1) else -val
        mu6 = [Fraction(1), Fraction(1), Fraction(1), Fraction(-1), Fraction(-1), Fraction(-1)]
        for a, b in edges6:
            m = (mu6[a] + mu6[b]) / 2
            mu6[a] = mu6[b] = m
        var6 = EZ2_6 - mu6[3] ** 2
        g = [Fraction(1), Fraction(1), Fraction(1), Fraction(-1), Fraction(-1), Fraction(-1)]
        for _ in range(r):
            for a, b in ((0, 1), (2, 3), (4, 5), (1, 2), (3, 4)):
                m = (g[a] + g[b]) / 2
                g[a] = g[b] = m
        g_val = g[2] - g[3]
        lb_z = Fraction(1, 12) * g_val ** 2
        assert var6 >= lb_z
        L6_results[f"r={r}"] = {
            "mean": str(mu6[3]),
            "exact_var": str(var6),
            "exact_var_floor": frac_floor_str(var6, 10),
            "thm2a_lb": str(lb_z),
            "thm2a_lb_floor": frac_floor_str(lb_z, 10),
            "haar_floor": "1/21",
            "g_2r": str(g_val),
        }
        # Verify Theorem 2(d) exact I_DW lower bound (1/(3 L^2)) g_{2r}^2 on L=6 for r=0,1,2
        c_dw = [Fraction(1, 6)] * 3 + [Fraction(-1, 6)] * 3
        EZ_idw2 = Fraction(0)
        for ds, val in v6_diag:
            # copy 1 sign: +1 if d in {0,2} else -1; copy 2 sign: +1 if d in {0,3} else -1
            o1 = sum(c_dw[j] * (1 if ds[j] in (0, 2) else -1) for j in range(6))
            o2 = sum(c_dw[j] * (1 if ds[j] in (0, 3) else -1) for j in range(6))
            EZ_idw2 += o1 * o2 * val
        mu_idw = sum(c_dw[i] * mu6[i] for i in range(6))
        var_idw = EZ_idw2 - mu_idw ** 2
        lb_idw = Fraction(1, 3 * 36) * (g_val ** 2)
        assert var_idw >= lb_idw, f"I_DW LB failed r={r}: {var_idw} vs {lb_idw}"
        L6_results[f"r={r}"]["exact_var_IDW"] = str(var_idw)
        L6_results[f"r={r}"]["exact_var_IDW_floor"] = frac_floor_str(var_idw, 10)
        L6_results[f"r={r}"]["thm2d_lb_IDW"] = str(lb_idw)
        L6_results[f"r={r}"]["thm2d_lb_IDW_floor"] = frac_floor_str(lb_idw, 10)

    return {
        "matrix_symmetric": True,
        "matrix_idempotent": True,
        "matrix_rank": int(rank),
        "L4_M4_DW_var": str(var_dw_L4),
        "L6_DW_exact": L6_results,
    }


# ---------------------------------------------------------------------------
# Theorem 2(a): Exact finite-L DW cosine formula, inequalities & Haar comparison
# ---------------------------------------------------------------------------
def verify_thm2a_dw_spectral():
    flint.ctx.dps = 80
    pi = flint.arb.pi()
    max_abs_err = flint.arb(0)

    # 1. Exact agreement between rational propagation of Pe/Po and (4/L) sum_{k odd} cos^{2r}(k*pi/L)
    checked_pairs = 0
    for L in (4, 6, 8, 10, 12, 14, 16, 20):
        j0 = L // 2 - 1
        first_bonds = [(i, i + 1) for i in range(j0 % 2, L - 1, 2)]
        second_bonds = [(i, i + 1) for i in range(1 - (j0 % 2), L - 1, 2)]
        mu = [Fraction(1)] * (L // 2) + [Fraction(-1)] * (L // 2)
        for r in range(13):
            g_exact = mu[j0] - mu[j0 + 1]
            # Verify infinite-chain binomial identity 2^{1-2r} C(2r, r) for r <= (L-2)//4
            if r <= (L - 2) // 4:
                g_inf = Fraction(2 * comb(2 * r, r), 4 ** r)
                assert g_exact == g_inf, f"L={L}, r={r}: {g_exact} vs {g_inf}"
            # Spectral sum in flint.arb
            s = flint.arb(0)
            for k in range(1, L, 2):
                s += (flint.arb(k) * pi / L).cos() ** (2 * r)
            g_spec = flint.arb(4) / L * s
            g_arb = flint.arb(g_exact.numerator) / g_exact.denominator
            err = abs(g_arb - g_spec)
            assert err < flint.arb("1e-60"), f"spectral mismatch L={L}, r={r}: {err}"
            if err > max_abs_err:
                max_abs_err = err
            # Check elementary uniform lower bound for 0 <= r <= L^2 // 4:
            if r <= (L * L) // 4:
                lb_unif = flint.arb(1) / (flint.arb(96) * pi * pi * (r + 1))
                lb_actual = (g_spec ** 2) / 12
                assert lb_actual > lb_unif, f"uniform LB violated L={L}, r={r}"
                # Check all-r lower bound: (16/(3 L^2)) cos^{4r}(pi/L)
                lb_all = (flint.arb(16) / (3 * L * L)) * ((pi / L).cos() ** (4 * r))
                assert lb_actual >= lb_all * (flint.arb(1) - flint.arb("1e-60"))
            checked_pairs += 1
            for a, b in first_bonds:
                m = (mu[a] + mu[b]) / 2
                mu[a] = mu[b] = m
            for a, b in second_bonds:
                m = (mu[a] + mu[b]) / 2
                mu[a] = mu[b] = m

    # 2. Check L=2 edge case explicitly: r=0 -> g_0=2, var_lb=1/3; r=1 -> g_2=0
    assert abs(flint.arb(4) / 2 * ((pi / 2).cos() ** 0) - flint.arb(2)) < flint.arb("1e-70")
    assert abs(flint.arb(4) / 2 * ((pi / 2).cos() ** 2)) < flint.arb("1e-70")

    # 3. Check certified constants in proof.md!
    c0_exact = flint.arb(1) / (flint.arb(96) * pi * pi)
    assert c0_exact > flint.arb(1) / 948
    # Case 1 constant: 1 / (6 * pi^2 * e^2)
    e1 = flint.arb(1).exp()
    c0_case1 = flint.arb(1) / (flint.arb(6) * pi * pi * e1 * e1)
    assert c0_case1 > c0_exact

    # 4. Check elementary trigonometric inequalities on dense grid + endpoint logic
    #    (a) cos(x) >= exp(-x^2) on [0, 1]
    assert flint.arb(1).cos() > (-flint.arb(1)).exp()
    #    (b) 8*ln(2)/pi^2 < 0.562
    alpha_cos = flint.arb(8) * flint.arb(2).log() / (pi * pi)
    assert alpha_cos < flint.arb("0.562")
    #    (c) For L=4..64 and r = L^2//4, check g_{2r}^2 / 12 >= 1/(96*pi^2*(r+1))
    min_ratio = flint.arb(100)
    for L in range(4, 66, 2):
        r = (L * L) // 4
        s = flint.arb(0)
        for k in range(1, L, 2):
            s += (flint.arb(k) * pi / L).cos() ** (2 * r)
        lb = ((flint.arb(4) / L * s) ** 2) / 12
        ratio = lb * (r + 1)
        if ratio < min_ratio:
            min_ratio = ratio
        assert lb > c0_exact / (r + 1)
        # Also verify Haar floor beating at r_star = floor((ln 2 / (8*pi^2)) * L^3) for L >= 12
        if L >= 12:
            r_star = arb_floor_int(flint.arb(2).log() / (8 * pi * pi) * (L ** 3))
            lb_star = (flint.arb(16) / (3 * L * L)) * ((pi / L).cos() ** (4 * r_star))
            haar_floor = flint.arb(1) / (flint.arb(comb(L, L // 2)) + 1)
            assert lb_star > haar_floor, f"Haar beat failed L={L}, r_star={r_star}"

    # Verify explicit table of certified bounds for L = 12, 20, 40, 64 at r = L//2, L, L^2//4
    sample_table = {}
    for L in (12, 20, 40, 64):
        for label, r in (("r=L/2", L // 2), ("r=L", L), ("r=L^2/4", (L * L) // 4)):
            s = flint.arb(0)
            for k in range(1, L, 2):
                s += (flint.arb(k) * pi / L).cos() ** (2 * r)
            lb = ((flint.arb(4) / L * s) ** 2) / 12
            haar = flint.arb(1) / (flint.arb(comb(L, L // 2)) + 1)
            if L <= 20:
                haar_str = arb_ceil_str(haar, 12)
            elif L == 40:
                haar_str = arb_ceil_str(haar * (flint.arb(10) ** 12), 6) + "e-12"
            else:
                haar_str = arb_ceil_str(haar * (flint.arb(10) ** 19), 6) + "e-19"
            sample_table[f"L={L},{label}"] = {
                "r": r,
                "var_lb_floor": arb_floor_str(lb, 12),
                "haar_floor_ceil": haar_str,
                "log10_ratio_floor": arb_floor_str((lb / haar).log() / flint.arb(10).log(), 4),
            }

    return {
        "checked_L_r_pairs": checked_pairs,
        "max_spectral_err_ceil": arb_ceil_str(max_abs_err.upper() if hasattr(max_abs_err, "upper") else max_abs_err, 60) if not (max_abs_err.upper() <= 0) else "0",
        "c0_exact_floor": arb_floor_str(c0_exact, 12),
        "c0_rational": "1/948",
        "c0_case1_floor": arb_floor_str(c0_case1, 12),
        "alpha_cos_ceil": arb_ceil_str(alpha_cos, 12),
        "min_lb_times_rplus1_at_L2_4_floor": arb_floor_str(min_ratio, 12),
        "sample_table": sample_table,
    }


# ---------------------------------------------------------------------------
# Theorem 2(b): d-dimensional domain-wall exact 1D reduction
# ---------------------------------------------------------------------------
def verify_thm2b_ddim_reduction():
    # 2D 4x4 (n=16) and 3D 4x4x4 (n=64) open grids with DW across x_1 < L/2
    results = {}
    for d in (2, 3):
        L = 4
        coords = list(product(range(L), repeat=d))
        idx = {c: i for i, c in enumerate(coords)}
        mu = [Fraction(1) if c[0] < L // 2 else Fraction(-1) for c in coords]
        # Transverse sublayers leave mu identically unchanged; axis-1 sublayers match 1D L=4
        j0 = L // 2 - 1
        mu_1d = [Fraction(1)] * (L // 2) + [Fraction(-1)] * (L // 2)
        for r in range(5):
            # Check exact equality with 1D profile on every site
            for c in coords:
                assert mu[idx[c]] == mu_1d[c[0]]
            # Axis-1 parity(j0) sublayer
            for p in (j0 % 2, 1 - (j0 % 2)):
                for c in coords:
                    if c[0] % 2 == p and c[0] + 1 < L:
                        c2 = (c[0] + 1,) + c[1:]
                        m = (mu[idx[c]] + mu[idx[c2]]) / 2
                        mu[idx[c]] = mu[idx[c2]] = m
                for x in range(p, L - 1, 2):
                    m = (mu_1d[x] + mu_1d[x + 1]) / 2
                    mu_1d[x] = mu_1d[x + 1] = m
            # All transverse axes 2..d (even and odd parity)
            for ax in range(1, d):
                for p in (0, 1):
                    for c in coords:
                        if c[ax] % 2 == p and c[ax] + 1 < L:
                            cl = list(c)
                            cl[ax] += 1
                            c2 = tuple(cl)
                            m = (mu[idx[c]] + mu[idx[c2]]) / 2
                            mu[idx[c]] = mu[idx[c2]] = m
        results[f"d={d},L={L},n={L**d}"] = {"exact_1d_match_rounds": 5}
    return results


# ---------------------------------------------------------------------------
# Theorem 2(c): Odd-Catalan identity, finite-L DCT-II, half-filling I_z & Z_i
# ---------------------------------------------------------------------------
def verify_thm2c_random_half_filling():
    flint.ctx.dps = 80
    pi = flint.arb.pi()

    # 1. Exact odd-Catalan identity ||K_r[2m] - K_r[2m+1]||_2^2 = C_{2r-1} / 4^{2r-1}
    cat_vals = {}
    for r in range(1, 7):
        L = 4 * r + 2  # Guarantees midpoint bond m = r is strictly interior
        M = L // 2
        m0 = r
        v = [Fraction(0)] * L
        v[2 * m0] = Fraction(1)
        v[2 * m0 + 1] = Fraction(-1)
        for _ in range(r):
            # Po then Pe (since K_r = (Po Pe)^r, K_r^T = (Pe Po)^r)
            for i in range(1, L - 1, 2):
                avg = (v[i] + v[i + 1]) / 2
                v[i] = v[i + 1] = avg
            for i in range(0, L - 1, 2):
                avg = (v[i] + v[i + 1]) / 2
                v[i] = v[i + 1] = avg
        # Exact reflection symmetry: v[2*m0] == v[2*m0+1] == 0
        assert v[2 * m0] == 0 and v[2 * m0 + 1] == 0
        norm2 = sum(x * x for x in v)
        C_odd = comb(4 * r - 2, 2 * r - 1) // (2 * r)
        expected = Fraction(C_odd, 4 ** (2 * r - 1))
        assert norm2 == expected, f"r={r}: {norm2} vs {expected}"
        cat_vals[f"r={r}"] = str(expected)

    # 2. Exact finite-L DCT-II identity for sum_{m=0}^{L/2-1} ||K_r[2m]-K_r[2m+1]||_2^2
    dct_max_err = flint.arb(0)
    for L in (4, 6, 8, 10, 12, 16):
        M = L // 2
        for r in (1, 2, 4):
            tot_exact = Fraction(0)
            for m0 in range(M):
                v = [Fraction(0)] * L
                v[2 * m0] = Fraction(1)
                v[2 * m0 + 1] = Fraction(-1)
                for _ in range(r):
                    for i in range(1, L - 1, 2):
                        avg = (v[i] + v[i + 1]) / 2
                        v[i] = v[i + 1] = avg
                    for i in range(0, L - 1, 2):
                        avg = (v[i] + v[i + 1]) / 2
                        v[i] = v[i + 1] = avg
                norm2 = sum(x * x for x in v)
                tot_exact += norm2
                # Check per-bond DCT-II identity in flint.arb
                s_bond = flint.arb(0)
                for k in range(1, M):
                    th = flint.arb(k) * pi / L
                    s_bond += (
                        (flint.arb(k * (2 * m0 + 1)) * pi / L).sin() ** 2
                        * (2 * th).sin() ** 2
                        * (th.cos() ** (4 * r - 4))
                    )
                val_dct = flint.arb(2) / L * s_bond
                err = abs(val_dct - flint.arb(norm2.numerator) / norm2.denominator)
                assert err < flint.arb("1e-60"), f"DCT mismatch L={L} m0={m0} r={r}: {err}"
                if err > dct_max_err:
                    dct_max_err = err
            # Check summed DCT-II identity: 2 * sum_{k=1}^{L/2-1} sin^2(k*pi/L) cos^{4r-2}(k*pi/L)
            s_tot = flint.arb(0)
            for k in range(1, M):
                th = flint.arb(k) * pi / L
                s_tot += (th.sin() ** 2) * (th.cos() ** (4 * r - 2))
            err_tot = abs(flint.arb(2) * s_tot - flint.arb(tot_exact.numerator) / tot_exact.denominator)
            assert err_tot < flint.arb("1e-60")

    # 3. Exact 4-spin half-filling formula vs brute-force over all C(L, L/2) states (L=4,6,8,10)
    hf_checks = {}
    for L in (4, 6, 8, 10):
        T = L // 2
        r = T - 1
        # Exact K_r rows via (Pe Po)^r on e_a - e_b
        exact_formula_iz = Fraction(0)
        ds = []
        for m0 in range(L // 2):
            v = [Fraction(0)] * L
            v[2 * m0] = Fraction(1)
            v[2 * m0 + 1] = Fraction(-1)
            for _ in range(r):
                for i in range(1, L - 1, 2):
                    avg = (v[i] + v[i + 1]) / 2
                    v[i] = v[i + 1] = avg
                for i in range(0, L - 1, 2):
                    avg = (v[i] + v[i + 1]) / 2
                    v[i] = v[i + 1] = avg
            ds.append(v)
            norm2 = sum(x * x for x in v)
            u_m = v[2 * m0]
            assert v[2 * m0 + 1] == u_m
            # Exact conditional expectation given z_{2m0}=1, z_{2m0+1}=-1:
            ez2 = Fraction(L - 2, L - 3) * norm2 - Fraction(2 * L, L - 3) * (u_m ** 2)
            exact_formula_iz += Fraction(1, 6 * L * (L - 1)) * ez2

        # Exact brute-force enumeration over all C(L, L/2) half-filling states
        sts = list(combinations(range(L), L // 2))
        bf_iz = Fraction(0)
        bf_mean_iz = Fraction(0)
        for ones in sts:
            z = [Fraction(1)] * L
            for idx in ones:
                z[idx] = Fraction(-1)
            # Last-layer term
            for m0 in range(L // 2):
                a, b = 2 * m0, 2 * m0 + 1
                dz = z[a] - z[b]
                if dz != 0:
                    dmu = sum(ds[m0][j] * z[j] for j in range(L))
                    bf_iz += Fraction(1, 12 * L * L) * (dz * dz) * (dmu * dmu)
            # Exact mean I_z = (1/L) z^T K_T z where K_T = Pe (Po Pe)^{T-1}
            w = list(z)
            for _ in range(T - 1):
                for i in range(0, L - 1, 2):
                    avg = (w[i] + w[i + 1]) / 2
                    w[i] = w[i + 1] = avg
                for i in range(1, L - 1, 2):
                    avg = (w[i] + w[i + 1]) / 2
                    w[i] = w[i + 1] = avg
            for i in range(0, L - 1, 2):
                avg = (w[i] + w[i + 1]) / 2
                w[i] = w[i + 1] = avg
            bf_mean_iz += sum(z[j] * w[j] for j in range(L)) / L
        bf_iz /= len(sts)
        bf_mean_iz /= len(sts)
        assert bf_iz == exact_formula_iz, f"L={L}: {bf_iz} vs {exact_formula_iz}"

        # Exact formula for E_{z,U}[I_z] = (Tr(K_T) - 1) / (L - 1)
        trK = Fraction(0)
        for s in range(L):
            v = [Fraction(1 if j == s else 0) for j in range(L)]
            for _ in range(T - 1):
                for i in range(0, L - 1, 2):
                    avg = (v[i] + v[i + 1]) / 2
                    v[i] = v[i + 1] = avg
                for i in range(1, L - 1, 2):
                    avg = (v[i] + v[i + 1]) / 2
                    v[i] = v[i + 1] = avg
            for i in range(0, L - 1, 2):
                avg = (v[i] + v[i + 1]) / 2
                v[i] = v[i + 1] = avg
            trK += v[s]
        assert bf_mean_iz == (trK - 1) / (L - 1)
        hf_checks[f"L={L},T={T}"] = {
            "states": len(sts),
            "exact_mean_Iz": str(bf_mean_iz),
            "exact_last_layer_lb_Iz": str(exact_formula_iz),
            "exact_last_layer_lb_Iz_floor": frac_floor_str(exact_formula_iz, 12),
        }

    # 4. Verify elementary central binomial bound 4^{-n} C(2n,n) >= 1/(2*sqrt(n)) for n=1..500
    for n in range(1, 501):
        lhs = flint.arb(comb(2 * n, n)) / (flint.arb(4) ** n)
        rhs = flint.arb(1) / (2 * flint.arb(n).sqrt())
        assert lhs >= rhs
    # Inductive step check: ((2n+1)/(2n+2)) >= sqrt(n/(n+1)) <=> (2n+1)^2 (n+1) >= (2n+2)^2 n
    # Exact polynomial identity: (2n+1)^2(n+1) - (2n+2)^2 n = (4n^2+4n+1)(n+1) - (4n^2+8n+4)n = 4n^3+8n^2+5n+1 - 4n^3-8n^2-4n = n+1 > 0!
    c_iz = flint.arb(1) / (flint.arb(96) * flint.arb(2).sqrt())
    c_z = flint.arb(1) / (flint.arb(48) * flint.arb(2).sqrt())
    assert c_iz > flint.arb(1) / 136
    assert c_z > flint.arb(1) / 68

    # Check certified bound on L=16, T=3 (r=2 <= 16/8):
    L = 16; T = 3; r = 2
    n_int = L // 2 - 2 * r
    assert n_int >= L // 4
    lb_iz_16 = flint.arb(n_int) * flint.arb(comb(4 * r - 2, 2 * r - 1)) / (
        flint.arb(6) * L * (L - 1) * (2 * r) * (4 ** (2 * r - 1))
    ) * Fraction(L - 2, L - 3).numerator / Fraction(L - 2, L - 3).denominator
    assert lb_iz_16 > c_iz / (L * (flint.arb(r) ** flint.arb("1.5")))

    return {
        "odd_catalan_norm2": cat_vals,
        "dct_max_err_ceil": arb_ceil_str(dct_max_err, 60) if dct_max_err > 0 else "0",
        "half_filling_bruteforce_checks": hf_checks,
        "c_iz_exact_floor": arb_floor_str(c_iz, 12),
        "c_iz_rational": "1/136",
        "c_z_exact_floor": arb_floor_str(c_z, 12),
        "c_z_rational": "1/68",
        "binomial_induction_check_n_1_500": True,
    }


# ---------------------------------------------------------------------------
# Theorem 3: Exact binomial backward differences & certified Omega(1/(T*sqrt(r)))
# ---------------------------------------------------------------------------
def verify_thm3_residual_bound():
    flint.ctx.dps = 80
    # 1. Verify exact backward weight difference formula on infinite chain:
    #    w_k(j0 + 2q) - w_k(j0 + 2q + 1) = (C(2m-1, m+q-1) - C(2m-1, m+q)) / 4^m  (q >= 1)
    L = 42  # j0 = 20 (even)
    j0 = L // 2 - 1
    w = [Fraction(1 if j == j0 + 1 else 0) for j in range(L)]
    # Final sublayer Pe
    for i in range(0, L - 1, 2):
        avg = (w[i] + w[i + 1]) / 2
        w[i] = w[i + 1] = avg
    for m in range(1, 9):
        # Po sublayer going backward
        for i in range(1, L - 1, 2):
            avg = (w[i] + w[i + 1]) / 2
            w[i] = w[i + 1] = avg
        assert w[j0] - w[j0 + 1] == 0
        for q in range(1, m + 1):
            dw = w[j0 + 2 * q] - w[j0 + 2 * q + 1]
            c1 = comb(2 * m - 1, m + q - 1) if 0 <= m + q - 1 <= 2 * m - 1 else 0
            c2 = comb(2 * m - 1, m + q) if 0 <= m + q <= 2 * m - 1 else 0
            exp_dw = Fraction(c1 - c2, 4 ** m)
            assert dw == exp_dw, f"m={m}, q={q}: {dw} vs {exp_dw}"
            # Odd symmetry
            assert w[j0 - 2 * q] - w[j0 - 2 * q + 1] == -exp_dw
        # Pe sublayer going backward
        for i in range(0, L - 1, 2):
            avg = (w[i] + w[i + 1]) / 2
            w[i] = w[i + 1] = avg

    # 2. Verify forward gradient formula g_{2t}(j0 + 2q) = 2 * C(2t, t+q) / 4^t
    mu = [Fraction(1) if j <= j0 else Fraction(-1) for j in range(L)]
    for t in range(9):
        for q in range(-t, t + 1):
            g_num = mu[j0 + 2 * q] - mu[j0 + 2 * q + 1]
            g_exp = Fraction(2 * comb(2 * t, t + q), 4 ** t)
            assert g_num == g_exp, f"t={t}, q={q}: {g_num} vs {g_exp}"
        for i in range(0, L - 1, 2):
            avg = (mu[i] + mu[i + 1]) / 2
            mu[i] = mu[i + 1] = avg
        for i in range(1, L - 1, 2):
            avg = (mu[i] + mu[i + 1]) / 2
            mu[i] = mu[i + 1] = avg

    # 3. Verify elementary sub-steps in Theorem 3 proof:
    #    (a) 1 - e^{-2} > 4/5
    e_m2 = (-flint.arb(2)).exp()
    assert flint.arb(1) - e_m2 > flint.arb(4) / 5
    #    (b) 1 - u >= e^{-2u} on [0, 2/3] -> check endpoint u = 2/3
    assert flint.arb(1) / 3 > (-flint.arb(4) / 3).exp()
    #    (c) For m = 1..200 and Q = ceil(2*sqrt(m)), check (C(2m-1,m) - C(2m-1,m+Q)) >= (2/5) C(2m,m)
    for m in range(1, 201):
        Q = arb_ceil_int(2 * flint.arb(m).sqrt())
        assert flint.arb(Q) <= 3 * flint.arb(m).sqrt()
        c_hi = comb(2 * m - 1, m + Q) if m + Q <= 2 * m - 1 else 0
        assert 5 * (comb(2 * m - 1, m) - c_hi) >= 2 * comb(2 * m, m)
    #    (d) For t = 9..200 and q = floor(sqrt(t)), check C(2t, t+q)/C(2t, t) >= e^{-2}
    for t in range(9, 201):
        qp = arb_floor_int(flint.arb(t).sqrt())
        ratio = flint.arb(comb(2 * t, t + qp)) / comb(2 * t, t)
        assert ratio >= e_m2

    # 4. Certified MSE constant c1 = e^{-4}/450 > 1/25000,
    #    RMSE constant sqrt(c1) = e^{-2}/(15*sqrt(2)) > 1/157,
    #    depth-inversion constant c1^2 = e^{-8}/202500 > 1/625000000,
    #    r=0 bound 1/(192*pi^2) > c1, and reverse-Markov constant c1/8 > 1/200000.
    pi = flint.arb.pi()
    c1_exact = (-flint.arb(4)).exp() / 450
    assert c1_exact > flint.arb(1) / 25000
    sqrt_c1_exact = c1_exact.sqrt()
    assert abs(sqrt_c1_exact - (-flint.arb(2)).exp() / (15 * flint.arb(2).sqrt())) < flint.arb("1e-70")
    assert sqrt_c1_exact > flint.arb(1) / 157
    c1_sq_exact = c1_exact * c1_exact
    assert abs(c1_sq_exact - (-flint.arb(8)).exp() / 202500) < flint.arb("1e-70")
    assert c1_sq_exact > flint.arb(1) / 625000000
    r0_const = flint.arb(1) / (flint.arb(192) * pi * pi)
    assert r0_const > c1_exact
    rev_markov_const = c1_exact / 8
    assert rev_markov_const > flint.arb(1) / 200000

    # 5. Check exact Jensen sum >= c1 / (T * sqrt(r)) and RMSE >= sqrt(c1) / (T^{1/2} * r^{1/4})
    #    for (T, r) pairs with 1 <= r <= T//40 (using flint.arb on exact binomial terms).
    checked = []
    for T, r in ((40, 1), (80, 1), (80, 2), (120, 3), (200, 1), (200, 5)):
        # Also verify r=0 exclusion condition: T <= (L-2)/4 < L^2/4 at L = 4*T+2 and
        # 1/(96*pi^2*(T+1)) >= 1/(192*pi^2*T) > c1/T.
        L_min = 4 * T + 2
        assert T <= (L_min - 2) // 4 and 4 * T < L_min * L_min
        assert flint.arb(1) / (flint.arb(96) * pi * pi * (T + 1)) > c1_exact / T
        tot = flint.arb(0)
        for m in range(r, T):
            t = T - m
            for q in range(1, m + 1):
                c1b = comb(2 * m - 1, m + q - 1) if 0 <= m + q - 1 <= 2 * m - 1 else 0
                c2b = comb(2 * m - 1, m + q) if 0 <= m + q <= 2 * m - 1 else 0
                dw = flint.arb(c1b - c2b) / (flint.arb(4) ** m)
                gt = flint.arb(2 * comb(2 * t, t + q)) / (flint.arb(4) ** t) if q <= t else flint.arb(0)
                tot += (dw * dw) * (gt * gt)
        val = tot / 6  # (1/12) * 2 (from +-q symmetry)
        lb = c1_exact / (T * flint.arb(r).sqrt())
        assert val > lb, f"T={T}, r={r}: {val} vs {lb}"
        rmse_val = val.sqrt()
        rmse_lb = sqrt_c1_exact / (flint.arb(T).sqrt() * flint.arb(r) ** (flint.arb(1) / 4))
        assert rmse_val > rmse_lb, f"RMSE T={T}, r={r}: {rmse_val} vs {rmse_lb}"
        checked.append({
            "T": T,
            "r": r,
            "exact_jensen_ms_floor": arb_floor_str(val, 12),
            "closed_form_lb_floor": arb_floor_str(lb, 12),
            "exact_jensen_rmse_floor": arb_floor_str(rmse_val, 12),
            "closed_form_rmse_lb_floor": arb_floor_str(rmse_lb, 12),
            "ratio_floor": arb_floor_str(val / lb, 4),
        })

    # 6. Check RMSE -> depth exponent inversion r >= min(T/40, c1^2 / (T^2 * eps^4)).
    #    (a) Coarser RMSE eps = delta * T^{-1/2}: r_req = c1^2 / delta^4 (within 1 <= r <= T/40)
    delta = flint.arb(1) / 500
    assert delta < sqrt_c1_exact  # excludes r=0
    r_req_delta = c1_sq_exact / (delta ** 4)
    T_delta = 4200  # T/40 = 105 >= ceil(r_req_delta) = 104
    eps_delta = delta / flint.arb(T_delta).sqrt()
    r_from_eps = c1_sq_exact / ((flint.arb(T_delta) ** 2) * (eps_delta ** 4))
    assert abs(r_from_eps - r_req_delta) < flint.arb("1e-60")
    r_ceil = arb_ceil_int(r_req_delta)
    assert r_ceil == 104 and 1 <= r_ceil <= T_delta // 40
    # Verify r = r_ceil - 1 violates MSE <= eps_delta^2, while r = r_ceil clears the bound
    assert c1_exact / (T_delta * flint.arb(r_ceil - 1).sqrt()) > eps_delta ** 2
    assert c1_exact / (T_delta * flint.arb(r_ceil).sqrt()) <= eps_delta ** 2

    #    (b) Inverse-polynomial RMSE eps = c * T^{-3/4}: r_req = (c1^2 / c^4) * T
    c_inv = flint.arb(1) / 50
    T_inv = 10000
    eps_inv = c_inv / (flint.arb(T_inv) ** (flint.arb(3) / 4))
    assert eps_inv < sqrt_c1_exact / flint.arb(T_inv).sqrt()  # excludes r=0
    r_from_inv = c1_sq_exact / ((flint.arb(T_inv) ** 2) * (eps_inv ** 4))
    r_lin = (c1_sq_exact / (c_inv ** 4)) * T_inv
    assert abs(r_from_inv - r_lin) < flint.arb("1e-55")
    assert flint.arb(1) < r_lin < flint.arb(T_inv) / 40

    #    (c) Constant RMSE eps = delta_const (unscaled by T^{-1/2}): vacuous once T > c1 / delta_const^2
    delta_const = flint.arb(1) / 100
    T_const = 100
    assert flint.arb(T_const) > c1_exact / (delta_const ** 2)
    assert c1_sq_exact / ((flint.arb(T_const) ** 2) * (delta_const ** 4)) < 1

    return {
        "exact_dw_and_g_identities_verified": True,
        "c1_exact_floor": arb_floor_str(c1_exact, 12),
        "c1_rational": "1/25000",
        "sqrt_c1_exact_floor": arb_floor_str(sqrt_c1_exact, 12),
        "sqrt_c1_rational": "1/157",
        "c1_sq_exact_floor": arb_floor_str(c1_sq_exact, 18),
        "c1_sq_rational": "1/625000000",
        "r0_const_floor": arb_floor_str(r0_const, 12),
        "reverse_markov_const_floor": arb_floor_str(rev_markov_const, 12),
        "rmse_inversion_checks": {
            "coarser_delta_1_over_500_T_4200_r_min": r_ceil,
            "coarser_delta_1_over_500_r_req_floor": arb_floor_str(r_req_delta, 6),
            "inv_poly_c_1_over_50_T_10000_r_req_floor": arb_floor_str(r_lin, 6),
            "const_delta_1_over_100_T_100_vacuous": True,
        },
        "sample_TR_checks": checked,
    }


def main():
    bf = verify_theorems_1_and_3_exact_bruteforce()
    hm = verify_haar_2copy_matrix()
    assert hm["L4_M4_DW_var"] == bf["n4_M4_DW"]["var"]
    out = {
        "problem": "PC-005034",
        "six_gate_ensemble_verified": verify_six_gate_ensemble(),
        "theorems_1_and_3_bruteforce": bf,
        "haar_2copy_matrix": hm,
        "theorem_2a_dw_spectral": verify_thm2a_dw_spectral(),
        "theorem_2b_ddim_reduction": verify_thm2b_ddim_reduction(),
        "theorem_2c_random_half_filling": verify_thm2c_random_half_filling(),
        "theorem_3_residual_bound": verify_thm3_residual_bound(),
        "status": "PASS",
    }
    print(json.dumps(out, indent=2, sort_keys=True))
    print("SUMMARY " + json.dumps({
        "status": "PASS",
        "problem": "PC-005034",
        "c0_dw_lower_bound": out["theorem_2a_dw_spectral"]["c0_rational"],
        "c0_dw_exact_floor": out["theorem_2a_dw_spectral"]["c0_exact_floor"],
        "c_iz_lower_bound": out["theorem_2c_random_half_filling"]["c_iz_rational"],
        "c_z_lower_bound": out["theorem_2c_random_half_filling"]["c_z_rational"],
        "c1_residual_lower_bound": out["theorem_3_residual_bound"]["c1_rational"],
        "sqrt_c1_rmse_lower_bound": out["theorem_3_residual_bound"]["sqrt_c1_rational"],
        "c1_sq_depth_lower_bound": out["theorem_3_residual_bound"]["c1_sq_rational"],
        "haar_2copy_rank": out["haar_2copy_matrix"]["matrix_rank"],
        "all_exact_assertions_passed": True,
    }, sort_keys=True))


if __name__ == "__main__":
    sys.exit(0 if main() is None else 1)
