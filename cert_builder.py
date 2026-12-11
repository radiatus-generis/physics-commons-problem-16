"""Exact-integer certificate builder and fast C rigidity pre-screener."""
from __future__ import annotations

import ctypes
import json
import math
import os
import sys
from fractions import Fraction
import numpy as np
from scipy.optimize import linprog
from scipy import sparse

# Load compiled C library
_LIB_PATH = os.path.join(os.path.dirname(os.path.abspath(__file__)), "fast_rigidity.so")
_lib = ctypes.CDLL(_LIB_PATH)

_lib.batch_rigidity_ranks.argtypes = [
    ctypes.c_int32,   # d
    ctypes.c_int32,   # N
    ctypes.c_int32,   # M
    np.ctypeslib.ndpointer(dtype=np.int32, flags="C_CONTIGUOUS"),   # ci
    np.ctypeslib.ndpointer(dtype=np.int32, flags="C_CONTIGUOUS"),   # cj
    np.ctypeslib.ndpointer(dtype=np.int64, flags="C_CONTIGUOUS"),   # cn
    np.ctypeslib.ndpointer(dtype=np.int64, flags="C_CONTIGUOUS"),   # g_vecs
    ctypes.c_uint32,  # p
    ctypes.c_int32,   # ntasks
    np.ctypeslib.ndpointer(dtype=np.int32, flags="C_CONTIGUOUS"),   # is_affine
    np.ctypeslib.ndpointer(dtype=np.uint32, flags="C_CONTIGUOUS"),  # z_roots
    np.ctypeslib.ndpointer(dtype=np.int32, flags="C_CONTIGUOUS"),   # out_ranks
]
_lib.batch_rigidity_ranks.restype = None

_lib.find_pivots_mod_p.argtypes = [
    ctypes.c_int32,   # nrows
    ctypes.c_int32,   # ncols
    np.ctypeslib.ndpointer(dtype=np.int32, flags="C_CONTIGUOUS"),   # row_ptr
    np.ctypeslib.ndpointer(dtype=np.int32, flags="C_CONTIGUOUS"),   # col_idx
    np.ctypeslib.ndpointer(dtype=np.int64, flags="C_CONTIGUOUS"),   # row_vals
    ctypes.c_uint32,  # p
    np.ctypeslib.ndpointer(dtype=np.int32, flags="C_CONTIGUOUS"),   # out_piv_rows
    np.ctypeslib.ndpointer(dtype=np.int32, flags="C_CONTIGUOUS"),   # out_piv_cols
]
_lib.find_pivots_mod_p.restype = ctypes.c_int32

_lib.sparse_solve_mod_p.argtypes = [
    ctypes.c_int32,   # n
    np.ctypeslib.ndpointer(dtype=np.int32, flags="C_CONTIGUOUS"),   # row_ptr
    np.ctypeslib.ndpointer(dtype=np.int32, flags="C_CONTIGUOUS"),   # col_idx
    np.ctypeslib.ndpointer(dtype=np.int64, flags="C_CONTIGUOUS"),   # row_vals
    np.ctypeslib.ndpointer(dtype=np.int64, flags="C_CONTIGUOUS"),   # b
    ctypes.c_uint32,  # p
    np.ctypeslib.ndpointer(dtype=np.uint32, flags="C_CONTIGUOUS"),  # x_out
]
_lib.sparse_solve_mod_p.restype = ctypes.c_int32


def _is_prime(n: int) -> bool:
    if n < 2:
        return False
    for q in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % q == 0:
            return n == q
    d, s = n - 1, 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        x = pow(a, d, n)
        if x in (1, n - 1):
            continue
        for _ in range(s - 1):
            x = (x * x) % n
            if x == n - 1:
                break
        else:
            return False
    return True


def _gen_primes(count: int, start: int = (1 << 31) - 1) -> list[int]:
    out = []
    n = start if start % 2 == 1 else start - 1
    while len(out) < count:
        if _is_prime(n):
            out.append(n)
        n -= 2
    return out


CRT_PRIMES = _gen_primes(160)
BLOCH_M = (2, 3, 4)
BLOCH_LCM = 12


def _primes_1_mod(q: int, start: int, count: int) -> list[int]:
    out = []
    n = start - (start % q) + 1
    while len(out) < count:
        if n < start and _is_prime(n):
            out.append(n)
        n -= q
    return out


RIGIDITY_PRIMES = _primes_1_mod(BLOCH_LCM, 2**31, 3)


def _root_of_unity(p: int, q: int) -> int:
    fac = [r for r in range(2, q + 1) if q % r == 0 and all(r % t for t in range(2, r))]
    for a in range(2, 100000):
        x = pow(a, (p - 1) // q, p)
        if all(pow(x, q // r, p) != 1 for r in fac):
            return x
    raise RuntimeError("no root of unity found")


def bloch_points(d: int) -> list[tuple[int, ...]]:
    pts = set()
    for m in BLOCH_M:
        step = BLOCH_LCM // m
        if d == 2:
            grid = [(a, b) for a in range(0, BLOCH_LCM, step) for b in range(0, BLOCH_LCM, step)]
        else:
            grid = [
                (a, b, c)
                for a in range(0, BLOCH_LCM, step)
                for b in range(0, BLOCH_LCM, step)
                for c in range(0, BLOCH_LCM, step)
            ]
        for e in grid:
            if not any(e):
                continue
            ce = tuple((-x) % BLOCH_LCM for x in e)
            pts.add(min(e, ce))
    return sorted(pts)


def ball_order(N: int, contacts: list[tuple[int, int, tuple[int, ...]]]) -> list[int]:
    adj = [[] for _ in range(N)]
    for i, j, _ in contacts:
        if i != j:
            adj[i].append(j)
            adj[j].append(i)
    order, seen = [], [False] * N
    for s in range(N):
        if seen[s]:
            continue
        seen[s] = True
        q = [s]
        while q:
            order.extend(q)
            nq = []
            for v in q:
                for x in sorted(set(adj[v]), key=lambda t: len(adj[t])):
                    if not seen[x]:
                        seen[x] = True
                        nq.append(x)
            q = nq
    pos = [0] * N
    for k, v in enumerate(order):
        pos[v] = k
    return pos


def check_rigidity_fast(
    G: list[list[int]],
    L: list[tuple[int, ...]] | list[list[int]],
    C: list[tuple[int, ...]] | list[list[int]],
    contacts: list[tuple[int, int, tuple[int, ...]]],
    check_bloch: bool = True,
) -> tuple[bool, str]:
    """Fast C+OpenMP check of affine rigidity + Bloch rigidity over GF(p).
    Returns (ok, reason).
    """
    d = len(L)
    N = len(C)
    M = len(contacts)
    target_aff = d * N + d * d - d * (d + 1) // 2
    if M < target_aff:
        return False, f"too few contacts: {M} < {target_aff}"

    pos = ball_order(N, contacts)
    order = sorted(
        range(M),
        key=lambda t: (min(pos[contacts[t][0]], pos[contacts[t][1]]), max(pos[contacts[t][0]], pos[contacts[t][1]])),
    )

    ci = np.empty(M, dtype=np.int32)
    cj = np.empty(M, dtype=np.int32)
    cn = np.empty((M, d), dtype=np.int64)
    g_vecs = np.empty((M, d), dtype=np.int64)

    G_np = np.array(G, dtype=np.int64)
    L_np = np.array(L, dtype=np.int64)
    C_np = np.array(C, dtype=np.int64)

    for idx, t in enumerate(order):
        i, j, n = contacts[t]
        ci[idx] = pos[i]
        cj[idx] = pos[j]
        n_arr = np.array(n, dtype=np.int64)
        cn[idx] = n_arr
        u = C_np[j] - C_np[i] + n_arr @ L_np
        g = G_np @ u
        cg = int(np.gcd.reduce(g))
        if cg > 1:
            g = g // cg
        g_vecs[idx] = g

    bpts = bloch_points(d) if check_bloch else []
    ntasks = 1 + len(bpts)
    is_affine = np.zeros(ntasks, dtype=np.int32)
    is_affine[0] = 1

    p = RIGIDITY_PRIMES[0]
    zq = _root_of_unity(p, BLOCH_LCM)
    z_roots = np.zeros((ntasks, d), dtype=np.uint32)
    for k_idx, e in enumerate(bpts):
        for m in range(d):
            z_roots[1 + k_idx, m] = pow(zq, e[m], p)

    out_ranks = np.empty(ntasks, dtype=np.int32)
    _lib.batch_rigidity_ranks(
        d, N, M, ci, cj, cn.ravel(), g_vecs.ravel(), p, ntasks, is_affine, z_roots.ravel(), out_ranks
    )

    if out_ranks[0] < target_aff:
        return False, f"affine rank {out_ranks[0]} < {target_aff}"
    if check_bloch:
        for k_idx, e in enumerate(bpts):
            if out_ranks[1 + k_idx] < d * N:
                return False, f"bloch rank {out_ranks[1 + k_idx]} < {d*N} at {e}"
    return True, "ok"


def enumerate_contacts(
    G: list[list[int]],
    L: list[tuple[int, ...]] | list[list[int]],
    C: list[tuple[int, ...]] | list[list[int]],
    D: int,
) -> tuple[bool, list[tuple[int, int, tuple[int, ...]]]]:
    """Enumerate all pairs with Q(u) <= D. Returns (no_overlap, contacts_list).
    Each contact is (i, j, n) with u = C[j] + n*L - C[i], Q(u) = D, canonicalized so i <= j.
    """
    d = len(L)
    N = len(C)
    G_np = np.array(G, dtype=np.float64)
    L_np = np.array(L, dtype=np.float64)
    C_np = np.array(C, dtype=np.float64)

    # Fractional coords F = C @ L^{-1}, reduced to [0, 1)
    Linv = np.linalg.inv(L_np)
    F = C_np @ Linv
    S = np.floor(F + 1e-12).astype(np.int64)
    F_red = F - S
    L_int = np.array(L, dtype=np.int64)
    C_int = np.array(C, dtype=np.int64)
    G_int = np.array(G, dtype=np.int64)
    R = C_int - S @ L_int  # reduced integer centers

    LG = L_np @ G_np @ L_np.T
    LGi = np.linalg.inv(LG)
    w = np.sqrt(D * np.diag(LGi)) * (1.0 + 1e-7) + 1e-7

    # Generate all shift vectors n in [-ceil(w_m)-1, ceil(w_m)+1]
    ranges = [np.arange(-int(np.ceil(wm)) - 1, int(np.ceil(wm)) + 2, dtype=np.int64) for wm in w]
    if d == 2:
        n0, n1 = np.meshgrid(ranges[0], ranges[1], indexing="ij")
        shifts = np.stack([n0.ravel(), n1.ravel()], axis=1)
    else:
        n0, n1, n2 = np.meshgrid(ranges[0], ranges[1], ranges[2], indexing="ij")
        shifts = np.stack([n0.ravel(), n1.ravel(), n2.ravel()], axis=1)

    shift_vecs = shifts @ L_int  # (K, d)
    contacts = []
    seen = set()

    # Vectorized over j for each i
    for i in range(N):
        # base = R[j] - R[i] for j >= i
        base = R[i:] - R[i]  # (N-i, d)
        # u_all[j_rel, k] = base[j_rel] + shift_vecs[k] -> shape (N-i, K, d)
        u_all = base[:, None, :] + shift_vecs[None, :, :]
        # Q(u) = sum_{a,b} u_a G_{ab} u_b
        Gu = np.einsum("jkd,de->jke", u_all, G_int)
        q = np.einsum("jkd,jkd->jk", u_all, Gu)

        # Exclude (i == j, shift == 0)
        zero_shift_mask = np.all(shifts == 0, axis=1)
        q[0, zero_shift_mask] = D + 1  # ignore self-zero

        if np.any(q < D):
            return False, []

        jj_rel, kk = np.where(q == D)
        for j_rel, k in zip(jj_rel, kk):
            j = i + int(j_rel)
            # Original shift n_orig: R[j] + n_red*L - R[i] = C[j] - S[j]*L + n_red*L - C[i] + S[i]*L
            n_orig = tuple(int(x) for x in (shifts[k] + S[i] - S[j]))
            u_tuple = tuple(int(x) for x in u_all[j_rel, k])
            if (i, u_tuple) <= (j, tuple(-x for x in u_tuple)):
                key = (i, j, u_tuple)
                if key not in seen:
                    seen.add(key)
                    contacts.append((i, j, n_orig))
            else:
                key = (j, i, tuple(-x for x in u_tuple))
                if key not in seen:
                    seen.add(key)
                    contacts.append((j, i, tuple(-x for x in n_orig)))

    return True, contacts


def _rational_reconstruct(x: int, M: int) -> Fraction | None:
    """Wang's rational reconstruction: find n, d with |n|, d < sqrt(M/2) and n = d*x mod M."""
    limit = math.isqrt(M // 2)
    r0, r1 = M, x % M
    t0, t1 = 0, 1
    while r1 > limit:
        q = r0 // r1
        r0, r1 = r1, r0 - q * r1
        t0, t1 = t1, t0 - q * t1
    if t1 < 0:
        r1, t1 = -r1, -t1
    if t1 <= limit and math.gcd(abs(r1), t1) == 1:
        return Fraction(r1, t1)
    return None


def solve_stress_certificate(
    G: list[list[int]],
    L: list[tuple[int, ...]] | list[list[int]],
    C: list[tuple[int, ...]] | list[list[int]],
    contacts: list[tuple[int, int, tuple[int, ...]]],
    min_w: float = 1.0,
    lp_only: bool = False,
) -> list[int] | None:
    """Find exact positive integer stresses w_c > 0 satisfying force balance and S*G = P*I (P > 0).
    Returns list of integer stresses (length M) or None if infeasible.
    """
    d = len(L)
    N = len(C)
    M = len(contacts)
    if M == 0:
        return None

    # Compute exact integer u_c
    U = []
    for i, j, n in contacts:
        u = [C[j][a] - C[i][a] + sum(n[m] * L[m][a] for m in range(d)) for a in range(d)]
        U.append(u)

    # Adjugate H = det(G) * G^{-1} (exact integer)
    G_frac = [[Fraction(x) for x in row] for row in G]
    if d == 2:
        detG = G[0][0] * G[1][1] - G[0][1] * G[1][0]
        H = [[G[1][1], -G[0][1]], [-G[1][0], G[0][0]]]
    else:
        detG = (
            G[0][0] * (G[1][1] * G[2][2] - G[1][2] * G[2][1])
            - G[0][1] * (G[1][0] * G[2][2] - G[1][2] * G[2][0])
            + G[0][2] * (G[1][0] * G[2][1] - G[1][1] * G[2][0])
        )
        H = [
            [
                G[1][1] * G[2][2] - G[1][2] * G[2][1],
                G[0][2] * G[2][1] - G[0][1] * G[2][2],
                G[0][1] * G[1][2] - G[0][2] * G[1][1],
            ],
            [
                G[1][2] * G[2][0] - G[1][0] * G[2][2],
                G[0][0] * G[2][2] - G[0][2] * G[2][0],
                G[0][2] * G[1][0] - G[0][0] * G[1][2],
            ],
            [
                G[1][0] * G[2][1] - G[1][1] * G[2][0],
                G[0][1] * G[2][0] - G[0][0] * G[2][1],
                G[0][0] * G[1][1] - G[0][1] * G[1][0],
            ],
        ]

    # Build sparse A_eq (R rows, M cols)
    # Rows 0..d*N-1: force balance (ball i, coord a): sum_c sigma_{i,c} u_{c,a} w_c = 0
    # Next d*(d+1)//2 - 1 rows: H[0][0] * S[a][b] - H[a][b] * S[0][0] = 0
    rows_idx = []
    cols_idx = []
    vals = []
    for c, (i, j, _) in enumerate(contacts):
        if i != j:
            u = U[c]
            for a in range(d):
                if u[a] != 0:
                    rows_idx.append(d * i + a)
                    cols_idx.append(c)
                    vals.append(u[a])
                    rows_idx.append(d * j + a)
                    cols_idx.append(c)
                    vals.append(-u[a])

    stress_pairs = [(a, b) for a in range(d) for b in range(a, d) if not (a == 0 and b == 0)]
    base_row = d * N
    H00 = H[0][0]
    for p_idx, (a, b) in enumerate(stress_pairs):
        Hab = H[a][b]
        r = base_row + p_idx
        for c, u in enumerate(U):
            v = H00 * u[a] * u[b] - Hab * u[0] * u[0]
            if v != 0:
                rows_idx.append(r)
                cols_idx.append(c)
                vals.append(v)

    nrows = base_row + len(stress_pairs)
    A_sp = sparse.csr_matrix(
        (np.array(vals, dtype=np.float64), (np.array(rows_idx), np.array(cols_idx))),
        shape=(nrows, M),
    )

    # LP: max t s.t. A_sp @ w = 0, sum(w) = M, w_c - t >= 0, t >= 0
    # Variables: [w_0..w_{M-1}, t] (M+1 vars)
    c_obj = np.zeros(M + 1, dtype=np.float64)
    c_obj[M] = -1.0  # maximize t

    A_eq_lp = sparse.vstack([
        sparse.hstack([A_sp, sparse.csr_matrix((nrows, 1))]),
        sparse.csr_matrix(np.hstack([np.ones((1, M)), np.zeros((1, 1))])),
    ])
    b_eq_lp = np.zeros(nrows + 1, dtype=np.float64)
    b_eq_lp[nrows] = float(M)

    # Inequality: -w_c + t <= 0
    A_ub_lp = sparse.hstack([
        -sparse.eye(M, format="csr"),
        sparse.csr_matrix(np.ones((M, 1), dtype=np.float64)),
    ])
    b_ub_lp = np.zeros(M, dtype=np.float64)

    bounds = [(0.0, None)] * (M + 1)
    res = linprog(c_obj, A_ub=A_ub_lp, b_ub=b_ub_lp, A_eq=A_eq_lp, b_eq=b_eq_lp, bounds=bounds, method="highs")
    if not res.success or res.x[M] <= 1e-7:
        return None
    if lp_only:
        return [1]

    w_fp = res.x[:M]
    if np.min(w_fp) <= 1e-7:
        return None
    w_fp = w_fp / np.min(w_fp)  # scale so min(w_fp) = 1.0

    # Build exact CSR of A_eq (int64)
    # Note: we should ensure no duplicate (r, c) in A_sp
    A_int_sp = sparse.csr_matrix(
        (np.array(vals, dtype=np.int64), (np.array(rows_idx, dtype=np.int32), np.array(cols_idx, dtype=np.int32))),
        shape=(nrows, M),
    )
    A_int_sp.sum_duplicates()
    A_int_sp.sort_indices()

    # Find pivot rows and columns mod p
    p0 = CRT_PRIMES[0]
    out_piv_rows = np.empty(min(nrows, M), dtype=np.int32)
    out_piv_cols = np.empty(min(nrows, M), dtype=np.int32)
    rank = _lib.find_pivots_mod_p(
        nrows, M, A_int_sp.indptr.astype(np.int32), A_int_sp.indices.astype(np.int32),
        A_int_sp.data.astype(np.int64), p0, out_piv_rows, out_piv_cols
    )
    piv_rows = out_piv_rows[:rank]
    piv_cols = out_piv_cols[:rank]
    piv_col_set = set(int(c) for c in piv_cols)
    free_cols = [c for c in range(M) if c not in piv_col_set]
    if not free_cols:
        return None

    # Extract A_P (rank x rank) in CSR with column indices remapped to 0..rank-1
    col_map = {int(c): idx for idx, c in enumerate(piv_cols)}
    A_P_sub = A_int_sp[piv_rows, :][:, piv_cols].tocsr()
    A_P_sub.sort_indices()
    P_indptr = A_P_sub.indptr.astype(np.int32)
    P_indices = A_P_sub.indices.astype(np.int32)
    P_data = A_P_sub.data.astype(np.int64)

    A_F_sub = A_int_sp[piv_rows, :][:, free_cols].tocsr()

    # Try scales S from small to large to keep stress integers small
    for scale in (1000, 100000, 10**7, 10**9):
        w_F = np.array([max(1, int(round(scale * w_fp[c]))) for c in free_cols], dtype=np.int64)
        # Exact integer RHS b = -A_F @ w_F
        b_exact = [0] * rank
        for r_idx in range(rank):
            s_val = 0
            for idx in range(A_F_sub.indptr[r_idx], A_F_sub.indptr[r_idx + 1]):
                s_val -= int(A_F_sub.data[idx]) * int(w_F[A_F_sub.indices[idx]])
            b_exact[r_idx] = s_val

        # Solve A_P x = b mod primes and CRT
        x_crt = [0] * rank
        M_prod = 1
        x_out = np.empty(rank, dtype=np.uint32)
        p_idx = 0
        solved = False

        for batch_end in (4, 10, 20, 40, 80, 140):
            while p_idx < batch_end and p_idx < len(CRT_PRIMES):
                p = CRT_PRIMES[p_idx]
                p_idx += 1
                b_mod = np.array([val % p for val in b_exact], dtype=np.int64)
                st = _lib.sparse_solve_mod_p(rank, P_indptr, P_indices, P_data, b_mod, p, x_out)
                if st != 0:
                    continue
                if M_prod == 1:
                    for i in range(rank):
                        x_crt[i] = int(x_out[i])
                    M_prod = p
                else:
                    inv_M = pow(M_prod, -1, p)
                    for i in range(rank):
                        diff = (int(x_out[i]) - x_crt[i]) % p
                        k = (diff * inv_M) % p
                        x_crt[i] += M_prod * k
                    M_prod *= p

            # Attempt rational reconstruction
            w_P_frac = []
            ok_rec = True
            for i in range(rank):
                fr = _rational_reconstruct(x_crt[i], M_prod)
                if fr is None or fr <= 0:
                    ok_rec = False
                    break
                w_P_frac.append(fr)
            if not ok_rec:
                continue

            # Clear denominators
            lcm_den = 1
            for fr in w_P_frac:
                lcm_den = lcm_den * fr.denominator // math.gcd(lcm_den, fr.denominator)
            w_int = [0] * M
            for idx, c in enumerate(piv_cols):
                w_int[c] = int(w_P_frac[idx] * lcm_den)
            for idx, c in enumerate(free_cols):
                w_int[c] = int(w_F[idx]) * lcm_den

            # Divide by overall gcd
            g_all = 0
            for val in w_int:
                g_all = math.gcd(g_all, val)
            if g_all > 1:
                w_int = [val // g_all for val in w_int]

            if max(w_int) >= 10**399 or min(w_int) <= 0:
                continue

            # Exact verification of all rows
            ok_eq = True
            # Force balance
            for i in range(N):
                pass
            force = [[0] * d for _ in range(N)]
            S_mat = [[0] * d for _ in range(d)]
            for (ci, cj, _), u, w in zip(contacts, U, w_int):
                for a in range(d):
                    force[ci][a] += w * u[a]
                    force[cj][a] -= w * u[a]
                    for b in range(d):
                        S_mat[a][b] += w * u[a] * u[b]
            if any(any(f) for f in force):
                ok_eq = False
            if ok_eq:
                SG = [[sum(S_mat[a][c] * G[c][b] for c in range(d)) for b in range(d)] for a in range(d)]
                P_val = SG[0][0]
                if P_val <= 0 or any(SG[a][b] != (P_val if a == b else 0) for a in range(d) for b in range(d)):
                    ok_eq = False

            if ok_eq:
                return w_int

    return None


def compute_phi(G: list[list[int]], L: list[list[int]], N: int, D: int) -> float:
    d = len(L)
    detG = round(np.linalg.det(np.array(G, dtype=np.float64)))
    detL = abs(round(np.linalg.det(np.array(L, dtype=np.float64))))
    if d == 3:
        X = (N * N * (D**3)) / (36.0 * detL * detL * detG)
    else:
        X = (N * N * (D**2)) / (16.0 * detL * detL * detG)
    return math.pi * math.sqrt(X)


def save_packing(
    path: str,
    d: int,
    G: list[list[int]],
    L: list[list[int]],
    C: list[list[int]],
    contacts: list[tuple[int, int, tuple[int, ...]]],
    w_list: list[int],
) -> None:
    obj = {
        "dim": d,
        "gram": [[int(x) for x in row] for row in G],
        "lattice": [[int(x) for x in row] for row in L],
        "centers": [[int(x) for x in c] for c in C],
        "contacts": [
            [int(i), int(j)] + [int(x) for x in n] + [int(w)]
            for (i, j, n), w in zip(contacts, w_list)
        ],
    }
    os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)
    with open(path, "w", encoding="utf-8") as f:
        json.dump(obj, f)
