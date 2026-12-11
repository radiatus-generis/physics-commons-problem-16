#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <omp.h>

static inline uint64_t mod_pow(uint64_t base, int64_t exp, uint64_t mod) {
    uint64_t res = 1;
    base %= mod;
    while (exp > 0) {
        if (exp & 1) res = (res * base) % mod;
        base = (base * base) % mod;
        exp >>= 1;
    }
    return res;
}

static inline uint64_t mod_inv(uint64_t a, uint64_t p) {
    return mod_pow(a, (int64_t)(p - 2), p);
}

static inline uint32_t mod_norm(int64_t v, uint32_t p) {
    int64_t r = v % (int64_t)p;
    if (r < 0) r += (int64_t)p;
    return (uint32_t)r;
}

typedef struct {
    int32_t len;
    int32_t *cols;
    uint32_t *vals;
} SparseRow;

/* Compute rank mod p of a sparse matrix given in CSR format (rows 0..nrows-1, cols 0..ncols-1).
 * Entries in row_vals are int64_t (already reduced or will be reduced mod p).
 */
int32_t sparse_rank_mod_p(
    int32_t nrows,
    int32_t ncols,
    const int32_t *row_ptr,
    const int32_t *col_idx,
    const int64_t *row_vals,
    uint32_t p
) {
    SparseRow *piv = (SparseRow *)calloc((size_t)ncols, sizeof(SparseRow));
    uint32_t *dense = (uint32_t *)calloc((size_t)ncols, sizeof(uint32_t));
    int32_t *nz_cols = (int32_t *)malloc((size_t)ncols * sizeof(int32_t));
    int32_t rank = 0;

    for (int32_t r = 0; r < nrows; r++) {
        int32_t start = row_ptr[r];
        int32_t end = row_ptr[r + 1];
        int32_t min_c = ncols;
        int32_t max_c = -1;

        for (int32_t idx = start; idx < end; idx++) {
            int32_t c = col_idx[idx];
            uint32_t v = mod_norm(row_vals[idx], p);
            if (v) {
                uint32_t cur = dense[c] + v;
                if (cur >= p) cur -= p;
                dense[c] = cur;
                if (c < min_c) min_c = c;
                if (c > max_c) max_c = c;
            }
        }

        if (min_c > max_c) continue;

        int32_t c = min_c;
        while (c <= max_c) {
            uint32_t fc = dense[c];
            if (fc == 0) {
                c++;
                continue;
            }
            if (piv[c].len == 0) {
                /* New pivot at column c */
                uint64_t inv = mod_inv(fc, p);
                int32_t nnz = 0;
                for (int32_t k = c; k <= max_c; k++) {
                    if (dense[k]) {
                        nz_cols[nnz++] = k;
                    }
                }
                piv[c].len = nnz;
                piv[c].cols = (int32_t *)malloc((size_t)nnz * sizeof(int32_t));
                piv[c].vals = (uint32_t *)malloc((size_t)nnz * sizeof(uint32_t));
                for (int32_t i = 0; i < nnz; i++) {
                    int32_t k = nz_cols[i];
                    piv[c].cols[i] = k;
                    piv[c].vals[i] = (uint32_t)(((uint64_t)dense[k] * inv) % p);
                    dense[k] = 0;
                }
                rank++;
                break;
            } else {
                /* Eliminate using piv[c] */
                uint64_t f = fc;
                int32_t plen = piv[c].len;
                const int32_t *pcols = piv[c].cols;
                const uint32_t *pvals = piv[c].vals;
                dense[c] = 0;
                for (int32_t i = 1; i < plen; i++) {
                    int32_t k = pcols[i];
                    uint64_t sub = (f * (uint64_t)pvals[i]) % p;
                    uint32_t cur = dense[k];
                    if (cur >= sub) {
                        dense[k] = cur - (uint32_t)sub;
                    } else {
                        dense[k] = (uint32_t)(cur + p - sub);
                    }
                    if (k > max_c && dense[k] != 0) max_c = k;
                }
                c++;
            }
        }
    }

    for (int32_t c = 0; c < ncols; c++) {
        if (piv[c].cols) free(piv[c].cols);
        if (piv[c].vals) free(piv[c].vals);
    }
    free(piv);
    free(dense);
    free(nz_cols);
    return rank;
}

/* Batch rigidity rank check for affine + Bloch tasks using OpenMP.
 * Contacts must already be sorted by ball position pos[i], pos[j].
 * g_vecs: M * d int64_t (G * u_c)
 * ci, cj: M int32_t (already mapped through pos, i.e., pos[i], pos[j])
 * cn: M * d int64_t (lattice shifts n)
 * is_affine: ntasks int32_t (1 for affine, 0 for bloch)
 * z_roots: ntasks * d uint32_t (roots of unity mod p for bloch tasks)
 * out_ranks: ntasks int32_t
 */
void batch_rigidity_ranks(
    int32_t d,
    int32_t N,
    int32_t M,
    const int32_t *ci,
    const int32_t *cj,
    const int64_t *cn,
    const int64_t *g_vecs,
    uint32_t p,
    int32_t ntasks,
    const int32_t *is_affine,
    const uint32_t *z_roots,
    int32_t *out_ranks
) {
    #pragma omp parallel for schedule(dynamic, 1)
    for (int32_t t = 0; t < ntasks; t++) {
        int32_t aff = is_affine[t];
        int32_t ncols = aff ? (d * N + d * d) : (d * N);
        int32_t max_nnz = M * (aff ? (2 * d + d * d) : (2 * d));
        int32_t *row_ptr = (int32_t *)malloc((size_t)(M + 1) * sizeof(int32_t));
        int32_t *col_idx = (int32_t *)malloc((size_t)max_nnz * sizeof(int32_t));
        int64_t *row_vals = (int64_t *)malloc((size_t)max_nnz * sizeof(int64_t));

        int32_t ptr = 0;
        row_ptr[0] = 0;
        if (aff) {
            int32_t base = d * N;
            for (int32_t c = 0; c < M; c++) {
                int32_t i = ci[c];
                int32_t j = cj[c];
                const int64_t *g = &g_vecs[c * d];
                if (i != j) {
                    for (int32_t a = 0; a < d; a++) {
                        if (g[a] != 0) {
                            col_idx[ptr] = d * i + a;
                            row_vals[ptr++] = -g[a];
                            col_idx[ptr] = d * j + a;
                            row_vals[ptr++] = g[a];
                        }
                    }
                }
                for (int32_t m = 0; m < d; m++) {
                    int64_t nm = cn[c * d + m];
                    if (nm != 0) {
                        for (int32_t a = 0; a < d; a++) {
                            if (g[a] != 0) {
                                col_idx[ptr] = base + d * m + a;
                                row_vals[ptr++] = nm * g[a];
                            }
                        }
                    }
                }
                row_ptr[c + 1] = ptr;
            }
        } else {
            const uint32_t *z = &z_roots[t * d];
            for (int32_t c = 0; c < M; c++) {
                int32_t i = ci[c];
                int32_t j = cj[c];
                const int64_t *g = &g_vecs[c * d];
                uint64_t ph = 1;
                for (int32_t m = 0; m < d; m++) {
                    int64_t nm = cn[c * d + m] % (int64_t)(p - 1);
                    if (nm < 0) nm += (int64_t)(p - 1);
                    if (nm != 0) {
                        ph = (ph * mod_pow(z[m], nm, p)) % p;
                    }
                }
                if (i != j) {
                    for (int32_t a = 0; a < d; a++) {
                        int64_t ga = g[a] % (int64_t)p;
                        if (ga < 0) ga += p;
                        if (ga != 0) {
                            col_idx[ptr] = d * i + a;
                            row_vals[ptr++] = (int64_t)(p - ga);
                            col_idx[ptr] = d * j + a;
                            row_vals[ptr++] = (int64_t)(((uint64_t)ga * ph) % p);
                        }
                    }
                } else {
                    uint64_t phm1 = (ph + p - 1) % p;
                    for (int32_t a = 0; a < d; a++) {
                        int64_t ga = g[a] % (int64_t)p;
                        if (ga < 0) ga += p;
                        if (ga != 0 && phm1 != 0) {
                            col_idx[ptr] = d * i + a;
                            row_vals[ptr++] = (int64_t)(((uint64_t)ga * phm1) % p);
                        }
                    }
                }
                row_ptr[c + 1] = ptr;
            }
        }

        out_ranks[t] = sparse_rank_mod_p(M, ncols, row_ptr, col_idx, row_vals, p);
        free(row_ptr);
        free(col_idx);
        free(row_vals);
    }
}

/* Find pivot columns (rank_out) and solve A_P x = b mod p (if b != NULL) or just return pivot cols.
 * Actually, let's provide a general sparse RREF / linear solver mod p for an nrows x ncols matrix A
 * with an optional RHS vector b[nrows] (if solve_rhs != 0, ncols must be <= nrows? No, we can pass
 * an r x r invertible matrix A_P and multiple RHS or one RHS).
 * Here: find_pivots_mod_p finds the row-basis and col-basis of A (nrows x ncols) mod p.
 * piv_rows[rank_out], piv_cols[rank_out] are filled.
 */
int32_t find_pivots_mod_p(
    int32_t nrows,
    int32_t ncols,
    const int32_t *row_ptr,
    const int32_t *col_idx,
    const int64_t *row_vals,
    uint32_t p,
    int32_t *out_piv_rows,
    int32_t *out_piv_cols
) {
    SparseRow *piv = (SparseRow *)calloc((size_t)ncols, sizeof(SparseRow));
    uint32_t *dense = (uint32_t *)calloc((size_t)ncols, sizeof(uint32_t));
    int32_t *nz_cols = (int32_t *)malloc((size_t)ncols * sizeof(int32_t));
    int32_t rank = 0;

    for (int32_t r = 0; r < nrows; r++) {
        int32_t start = row_ptr[r];
        int32_t end = row_ptr[r + 1];
        int32_t min_c = ncols;
        int32_t max_c = -1;

        for (int32_t idx = start; idx < end; idx++) {
            int32_t c = col_idx[idx];
            uint32_t v = mod_norm(row_vals[idx], p);
            if (v) {
                uint32_t cur = dense[c] + v;
                if (cur >= p) cur -= p;
                dense[c] = cur;
                if (c < min_c) min_c = c;
                if (c > max_c) max_c = c;
            }
        }

        if (min_c > max_c) continue;

        int32_t c = min_c;
        while (c <= max_c) {
            uint32_t fc = dense[c];
            if (fc == 0) {
                c++;
                continue;
            }
            if (piv[c].len == 0) {
                uint64_t inv = mod_inv(fc, p);
                int32_t nnz = 0;
                for (int32_t k = c; k <= max_c; k++) {
                    if (dense[k]) nz_cols[nnz++] = k;
                }
                piv[c].len = nnz;
                piv[c].cols = (int32_t *)malloc((size_t)nnz * sizeof(int32_t));
                piv[c].vals = (uint32_t *)malloc((size_t)nnz * sizeof(uint32_t));
                for (int32_t i = 0; i < nnz; i++) {
                    int32_t k = nz_cols[i];
                    piv[c].cols[i] = k;
                    piv[c].vals[i] = (uint32_t)(((uint64_t)dense[k] * inv) % p);
                    dense[k] = 0;
                }
                out_piv_rows[rank] = r;
                out_piv_cols[rank] = c;
                rank++;
                break;
            } else {
                uint64_t f = fc;
                int32_t plen = piv[c].len;
                const int32_t *pcols = piv[c].cols;
                const uint32_t *pvals = piv[c].vals;
                dense[c] = 0;
                for (int32_t i = 1; i < plen; i++) {
                    int32_t k = pcols[i];
                    uint64_t sub = (f * (uint64_t)pvals[i]) % p;
                    uint32_t cur = dense[k];
                    if (cur >= sub) dense[k] = cur - (uint32_t)sub;
                    else dense[k] = (uint32_t)(cur + p - sub);
                    if (k > max_c && dense[k] != 0) max_c = k;
                }
                c++;
            }
        }
    }

    for (int32_t c = 0; c < ncols; c++) {
        if (piv[c].cols) free(piv[c].cols);
        if (piv[c].vals) free(piv[c].vals);
    }
    free(piv);
    free(dense);
    free(nz_cols);
    return rank;
}

/* Solve A x = b mod p for an n x n invertible sparse matrix A in CSR format.
 * Uses sparse forward elimination + back-substitution.
 * Returns 0 on success, -1 if singular mod p.
 */
int32_t sparse_solve_mod_p(
    int32_t n,
    const int32_t *row_ptr,
    const int32_t *col_idx,
    const int64_t *row_vals,
    const int64_t *b,
    uint32_t p,
    uint32_t *x_out
) {
    SparseRow *piv = (SparseRow *)calloc((size_t)n, sizeof(SparseRow));
    uint32_t *piv_rhs = (uint32_t *)calloc((size_t)n, sizeof(uint32_t));
    uint32_t *dense = (uint32_t *)calloc((size_t)n, sizeof(uint32_t));
    int32_t *nz_cols = (int32_t *)malloc((size_t)n * sizeof(int32_t));
    int32_t rank = 0;

    for (int32_t r = 0; r < n; r++) {
        int32_t start = row_ptr[r];
        int32_t end = row_ptr[r + 1];
        int32_t min_c = n;
        int32_t max_c = -1;
        uint32_t rhs = mod_norm(b[r], p);

        for (int32_t idx = start; idx < end; idx++) {
            int32_t c = col_idx[idx];
            uint32_t v = mod_norm(row_vals[idx], p);
            if (v) {
                uint32_t cur = dense[c] + v;
                if (cur >= p) cur -= p;
                dense[c] = cur;
                if (c < min_c) min_c = c;
                if (c > max_c) max_c = c;
            }
        }

        int32_t c = min_c;
        while (c <= max_c) {
            uint32_t fc = dense[c];
            if (fc == 0) {
                c++;
                continue;
            }
            if (piv[c].len == 0) {
                uint64_t inv = mod_inv(fc, p);
                int32_t nnz = 0;
                for (int32_t k = c; k <= max_c; k++) {
                    if (dense[k]) nz_cols[nnz++] = k;
                }
                piv[c].len = nnz;
                piv[c].cols = (int32_t *)malloc((size_t)nnz * sizeof(int32_t));
                piv[c].vals = (uint32_t *)malloc((size_t)nnz * sizeof(uint32_t));
                for (int32_t i = 0; i < nnz; i++) {
                    int32_t k = nz_cols[i];
                    piv[c].cols[i] = k;
                    piv[c].vals[i] = (uint32_t)(((uint64_t)dense[k] * inv) % p);
                    dense[k] = 0;
                }
                piv_rhs[c] = (uint32_t)(((uint64_t)rhs * inv) % p);
                rank++;
                break;
            } else {
                uint64_t f = fc;
                int32_t plen = piv[c].len;
                const int32_t *pcols = piv[c].cols;
                const uint32_t *pvals = piv[c].vals;
                dense[c] = 0;
                for (int32_t i = 1; i < plen; i++) {
                    int32_t k = pcols[i];
                    uint64_t sub = (f * (uint64_t)pvals[i]) % p;
                    uint32_t cur = dense[k];
                    if (cur >= sub) dense[k] = cur - (uint32_t)sub;
                    else dense[k] = (uint32_t)(cur + p - sub);
                    if (k > max_c && dense[k] != 0) max_c = k;
                }
                uint64_t rsub = (f * (uint64_t)piv_rhs[c]) % p;
                if (rhs >= rsub) rhs -= (uint32_t)rsub;
                else rhs = (uint32_t)(rhs + p - rsub);
                c++;
            }
        }
    }

    int32_t status = (rank == n) ? 0 : -1;
    if (status == 0) {
        /* Back-substitution */
        for (int32_t c = n - 1; c >= 0; c--) {
            uint64_t val = piv_rhs[c];
            int32_t plen = piv[c].len;
            const int32_t *pcols = piv[c].cols;
            const uint32_t *pvals = piv[c].vals;
            for (int32_t i = 1; i < plen; i++) {
                uint64_t sub = ((uint64_t)pvals[i] * (uint64_t)x_out[pcols[i]]) % p;
                if (val >= sub) val -= sub;
                else val += p - sub;
            }
            x_out[c] = (uint32_t)val;
        }
    }

    for (int32_t c = 0; c < n; c++) {
        if (piv[c].cols) free(piv[c].cols);
        if (piv[c].vals) free(piv[c].vals);
    }
    free(piv);
    free(piv_rhs);
    free(dense);
    free(nz_cols);
    return status;
}
