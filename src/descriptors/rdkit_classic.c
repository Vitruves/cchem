/**
 * @file rdkit_classic.c
 * @brief Classic published RDKit 2D descriptors & Rogers-Hahn Morgan fingerprint (ARM NEON)
 *
 * Implements the classic published RDKit descriptors not previously exposed under
 * their standard definitions (25 descriptors) plus exact bond-set-deduplicated
 * Rogers & Hahn (2010) Morgan / ECFP circular fingerprints:
 *
 *  1. E-State & Gasteiger Partial Charge absolute extrema (4, NEON float64x2_t):
 *     MaxAbsEStateIndex, MinAbsEStateIndex, MaxAbsPartialCharge, MinAbsPartialCharge
 *  2. Hall-Kier n-variant molecular connectivity indices (5):
 *     Chi0n, Chi1n, Chi2n, Chi3n, Chi4n
 *  3. Rogers & Hahn (2010) Morgan fingerprint densities (3) + molecule_morgan_fingerprint():
 *     FpDensityMorgan1, FpDensityMorgan2, FpDensityMorgan3
 *  4. Bonchev-Trinajstic adjacency characteristic-polynomial information content (2, NEON FMA):
 *     Ipc, AvgIpc (O(n^2) NEON polynomial expansion from cached adjacency eigenvalues)
 *  5. Classic Lipinski, ring-subtype, amide, stereo & Kier flexibility descriptors (11):
 *     NHOHCount, NOCount, NumAliphaticCarbocycles, NumAliphaticHeterocycles,
 *     NumAromaticCarbocycles, NumSaturatedCarbocycles, NumSaturatedHeterocycles,
 *     NumAmideBonds, NumAtomStereoCenters, NumUnspecifiedAtomStereoCenters, Phi
 *
 * All descriptors are invariant to atom ordering, explicit/implicit H, and Kekule form.
 */

#include "cchem/compat.h"
#include <float.h>
#include <math.h>
#include <stdbool.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

#include "cache.h"
#include "charges.h"
#include "chemistry.h"
#include "distances.h"
#include "fast_linalg.h"
#include "properties.h"
#include "cchem/canonicalizer/invariant.h"
#include "cchem/utils/descriptors.h"

#if (defined(__ARM_NEON) || defined(__aarch64__)) && !defined(CCHEM_RDKIT_CLASSIC_DISABLE_NEON)
#include <arm_neon.h>
#define RKC_HAVE_NEON 1
#else
#define RKC_HAVE_NEON 0
#endif

#define RKC_STACK_ATOMS 128
#define RKC_STACK_WORDS 4 /* covers up to 256 heavy bonds on the stack */

#define RDKIT_CLASSIC_COLUMNS(X) \
    X(MaxAbsEStateIndex, DOUBLE, "Maximum absolute Kier-Hall E-State index") \
    X(MinAbsEStateIndex, DOUBLE, "Minimum absolute Kier-Hall E-State index") \
    X(MaxAbsPartialCharge, DOUBLE, "Maximum absolute Gasteiger partial charge") \
    X(MinAbsPartialCharge, DOUBLE, "Minimum absolute extremal Gasteiger partial charge") \
    X(Chi0n, DOUBLE, "0-order Hall-Kier n-variant connectivity index") \
    X(Chi1n, DOUBLE, "1st-order Hall-Kier n-variant connectivity index") \
    X(Chi2n, DOUBLE, "2nd-order Hall-Kier n-variant connectivity index") \
    X(Chi3n, DOUBLE, "3rd-order Hall-Kier n-variant connectivity index") \
    X(Chi4n, DOUBLE, "4th-order Hall-Kier n-variant connectivity index") \
    X(FpDensityMorgan1, DOUBLE, "Morgan fingerprint density at radius 1") \
    X(FpDensityMorgan2, DOUBLE, "Morgan fingerprint density at radius 2") \
    X(FpDensityMorgan3, DOUBLE, "Morgan fingerprint density at radius 3") \
    X(Ipc, DOUBLE, "Bonchev-Trinajstic polynomial information content") \
    X(AvgIpc, DOUBLE, "Average Bonchev-Trinajstic polynomial information content") \
    X(NHOHCount, INT, "Lipinski H-bond donors (H atoms attached to N or O)") \
    X(NOCount, INT, "Lipinski H-bond acceptors (N and O heavy atom count)") \
    X(NumAliphaticCarbocycles, INT, "Number of aliphatic carbocyclic rings") \
    X(NumAliphaticHeterocycles, INT, "Number of aliphatic heterocyclic rings") \
    X(NumAromaticCarbocycles, INT, "Number of aromatic carbocyclic rings") \
    X(NumSaturatedCarbocycles, INT, "Number of saturated carbocyclic rings") \
    X(NumSaturatedHeterocycles, INT, "Number of saturated heterocyclic rings") \
    X(NumAmideBonds, INT, "Number of C(=O)-N amide bonds") \
    X(NumAtomStereoCenters, INT, "Total number of potential tetrahedral stereocenters") \
    X(NumUnspecifiedAtomStereoCenters, INT, "Number of unspecified tetrahedral stereocenters") \
    X(Phi, DOUBLE, "Kier molecular flexibility index (Kappa1 * Kappa2 / N)")

enum {
#define RKC_ENUM(col, type, text) RKC_##col,
    RDKIT_CLASSIC_COLUMNS(RKC_ENUM)
#undef RKC_ENUM
    NUM_RDKIT_CLASSIC
};

/* ============================================================================
 * 1. Exact Rogers & Hahn (2010) Morgan Fingerprint with Bond-Set Deduplication
 * ============================================================================ */

static inline uint64_t rkc_splitmix64(uint64_t x) {
    x = (x ^ (x >> 30)) * UINT64_C(0xbf58476d1ce4e5b9);
    x = (x ^ (x >> 27)) * UINT64_C(0x94d049bb133111eb);
    return x ^ (x >> 31);
}

static inline uint64_t rkc_hash_combine(uint64_t seed, uint64_t value) {
    return seed ^ (value + UINT64_C(0x9e3779b97f4a7c15) + (seed << 6) + (seed >> 2));
}

typedef struct {
    uint64_t inv;
    int heavy_idx;
} morgan_cand_t;

static int cmp_morgan_cand(const void* a, const void* b) {
    const morgan_cand_t* x = (const morgan_cand_t*)a;
    const morgan_cand_t* y = (const morgan_cand_t*)b;
    if (x->inv != y->inv) return (x->inv > y->inv) - (x->inv < y->inv);
    return (x->heavy_idx > y->heavy_idx) - (x->heavy_idx < y->heavy_idx);
}

static int cmp_u64_asc(const void* a, const void* b) {
    uint64_t x = *(const uint64_t*)a;
    uint64_t y = *(const uint64_t*)b;
    return (x > y) - (x < y);
}

typedef struct {
    uint64_t bond_hash;
    int offset; /* index into seen_words */
} seen_set_t;

static inline uint64_t bitset_hash(const uint64_t* w, int nwords) {
    uint64_t h = UINT64_C(0x243f6a8885a308d3);
    for (int k = 0; k < nwords; k++) {
        h = rkc_hash_combine(h, w[k]);
    }
    return rkc_splitmix64(h);
}

static inline bool bitset_equal(const uint64_t* a, const uint64_t* b, int nwords) {
    for (int k = 0; k < nwords; k++) {
        if (a[k] != b[k]) return false;
    }
    return true;
}

static inline bool bitset_seen(const seen_set_t* seen, int n_seen,
                               const uint64_t* seen_words, int nwords,
                               const uint64_t* bs, uint64_t h) {
    for (int i = 0; i < n_seen; i++) {
        if (seen[i].bond_hash == h &&
            bitset_equal(seen_words + (size_t)seen[i].offset * (size_t)nwords, bs, nwords)) {
            return true;
        }
    }
    return false;
}

/* RDKit Morgan connectivity invariant (MorganFingerprints::getConnectivityInvariants):
 * (atomicNum, heavyDegree, totalNumHs, formalCharge, deltaMass, isInRing). */
static uint64_t morgan_initial_inv(const molecule_t* mol, int atom_idx) {
    const atom_t* a = &mol->atoms[atom_idx];
    int h = attached_h(mol, a);
    int deg = heavy_degree(mol, a);
    int in_ring = a->ring_count > 0 ? 1 : 0;
    int delta_mass = a->isotope > 0 ? a->isotope : 0;
    uint64_t k = 0;
    k = rkc_hash_combine(k, (uint64_t)(unsigned int)a->element);
    k = rkc_hash_combine(k, (uint64_t)(unsigned int)deg);
    k = rkc_hash_combine(k, (uint64_t)(unsigned int)h);
    k = rkc_hash_combine(k, (uint64_t)(uint32_t)(a->charge + 128));
    k = rkc_hash_combine(k, (uint64_t)(unsigned int)delta_mass);
    k = rkc_hash_combine(k, (uint64_t)(unsigned int)in_ring);
    return rkc_splitmix64(k);
}

static inline uint32_t morgan_bond_code(const bond_t* b) {
    if (b->aromatic || b->type == BOND_AROMATIC) return 12u;
    switch (bond_base_type(b->type)) {
        case BOND_SINGLE: return 1u;
        case BOND_DOUBLE: return 2u;
        case BOND_TRIPLE: return 3u;
        default: return 1u;
    }
}

/* Compute Rogers-Hahn Morgan environments up to `radius`.
 * If `unique_counts_by_r` is non-NULL, stores cumulative unique environment
 * counts for r = 0..radius (array length radius + 1).
 * If `ids` is non-NULL, writes all emitted environment IDs (with multiplicity)
 * up to `capacity` and returns total count emitted. */
static int compute_morgan_core(const molecule_t* mol, int radius,
                               uint64_t* ids, size_t capacity,
                               int* unique_counts_by_r) {
    if (!mol || radius < 0 || radius > CCHEM_MAX_FP_RADIUS || !mol->rings_computed)
        return CCHEM_ERROR_INVALID_INPUT;

    int na = mol->num_atoms;
    int nb = mol->num_bonds;

    /* Map heavy atoms and heavy-heavy bonds */
    int stack_a2h[RKC_STACK_ATOMS];
    int stack_h2a[RKC_STACK_ATOMS];
    int stack_b2hb[RKC_STACK_ATOMS * 2];

    int* a2h = (na <= RKC_STACK_ATOMS) ? stack_a2h : (int*)malloc((size_t)na * sizeof(int));
    int* h2a = (na <= RKC_STACK_ATOMS) ? stack_h2a : (int*)malloc((size_t)na * sizeof(int));
    int* b2hb = (nb <= RKC_STACK_ATOMS * 2) ? stack_b2hb : (int*)malloc((size_t)(nb > 0 ? nb : 1) * sizeof(int));
    if (!a2h || !h2a || !b2hb) {
        if (a2h != stack_a2h) free(a2h);
        if (h2a != stack_h2a) free(h2a);
        if (b2hb != stack_b2hb) free(b2hb);
        return CCHEM_ERROR_MEMORY;
    }

    int nv = 0;
    for (int i = 0; i < na; i++) {
        if (mol->atoms[i].element != ELEM_H) {
            a2h[i] = nv;
            h2a[nv] = i;
            nv++;
        } else {
            a2h[i] = -1;
        }
    }

    int nhb = 0;
    for (int b = 0; b < nb; b++) {
        if (mol->atoms[mol->bonds[b].atom1].element != ELEM_H &&
            mol->atoms[mol->bonds[b].atom2].element != ELEM_H) {
            b2hb[b] = nhb++;
        } else {
            b2hb[b] = -1;
        }
    }

    if (nv == 0) {
        if (unique_counts_by_r) {
            for (int r = 0; r <= radius; r++) unique_counts_by_r[r] = 0;
        }
        if (a2h != stack_a2h) free(a2h);
        if (h2a != stack_h2a) free(h2a);
        if (b2hb != stack_b2hb) free(b2hb);
        return 0;
    }

    int max_emitted = nv * (radius + 1);
    int nwords = (nhb + 63) / 64;
    if (nwords < 1) nwords = 1;

    uint64_t* inv_prev = (uint64_t*)malloc((size_t)nv * sizeof(uint64_t));
    uint64_t* inv_next = (uint64_t*)malloc((size_t)nv * sizeof(uint64_t));
    uint8_t* dead = (uint8_t*)calloc((size_t)nv, sizeof(uint8_t));
    uint64_t* bs_prev = (uint64_t*)calloc((size_t)nv * (size_t)nwords, sizeof(uint64_t));
    uint64_t* bs_next = (uint64_t*)calloc((size_t)nv * (size_t)nwords, sizeof(uint64_t));
    seen_set_t* seen = (seen_set_t*)malloc((size_t)max_emitted * sizeof(seen_set_t));
    uint64_t* seen_words = (uint64_t*)malloc((size_t)max_emitted * (size_t)nwords * sizeof(uint64_t));
    morgan_cand_t* cands = (morgan_cand_t*)malloc((size_t)nv * sizeof(morgan_cand_t));
    uint64_t* emitted_tmp = unique_counts_by_r
        ? (uint64_t*)malloc((size_t)max_emitted * sizeof(uint64_t))
        : NULL;

    if (!inv_prev || !inv_next || !dead || !bs_prev || !bs_next ||
        !seen || !seen_words || !cands || (unique_counts_by_r && !emitted_tmp)) {
        free(inv_prev); free(inv_next); free(dead);
        free(bs_prev); free(bs_next); free(seen); free(seen_words);
        free(cands); free(emitted_tmp);
        if (a2h != stack_a2h) free(a2h);
        if (h2a != stack_h2a) free(h2a);
        if (b2hb != stack_b2hb) free(b2hb);
        return CCHEM_ERROR_MEMORY;
    }

    int total_emitted = 0;
    int n_seen = 0;

    /* Radius 0 */
    for (int u = 0; u < nv; u++) {
        uint64_t id = morgan_initial_inv(mol, h2a[u]);
        inv_prev[u] = id;
        if (ids && (size_t)total_emitted < capacity) ids[total_emitted] = id;
        if (emitted_tmp) emitted_tmp[total_emitted] = id;
        total_emitted++;
    }
    if (unique_counts_by_r) {
        uint64_t* tmp = (uint64_t*)malloc((size_t)total_emitted * sizeof(uint64_t));
        if (tmp) {
            memcpy(tmp, emitted_tmp, (size_t)total_emitted * sizeof(uint64_t));
            qsort(tmp, (size_t)total_emitted, sizeof(uint64_t), cmp_u64_asc);
            int uniq = 0;
            for (int k = 0; k < total_emitted; k++) {
                if (k == 0 || tmp[k] != tmp[k - 1]) uniq++;
            }
            unique_counts_by_r[0] = uniq;
            free(tmp);
        } else {
            unique_counts_by_r[0] = 0;
        }
    }

    /* Radii 1..radius */
    for (int r = 1; r <= radius; r++) {
        int n_cands = 0;
        for (int u = 0; u < nv; u++) {
            if (dead[u]) continue;
            const atom_t* a = &mol->atoms[h2a[u]];
            uint64_t nbr_keys[MAX_NEIGHBORS];
            int deg = 0;
            uint64_t* dst_bs = bs_next + (size_t)u * (size_t)nwords;
            memcpy(dst_bs, bs_prev + (size_t)u * (size_t)nwords, (size_t)nwords * sizeof(uint64_t));

            for (int k = 0; k < a->num_neighbors; k++) {
                int v_atom = a->neighbors[k];
                int v = a2h[v_atom];
                if (v < 0) continue;
                int bidx = a->neighbor_bonds[k];
                int hb = b2hb[bidx];
                const bond_t* b = &mol->bonds[bidx];
                uint32_t bcode = morgan_bond_code(b);
                nbr_keys[deg++] = rkc_hash_combine((uint64_t)bcode, inv_prev[v]);
                if (hb >= 0) {
                    dst_bs[hb >> 6] |= UINT64_C(1) << (hb & 63);
                }
                const uint64_t* src_bs = bs_prev + (size_t)v * (size_t)nwords;
                for (int w = 0; w < nwords; w++) dst_bs[w] |= src_bs[w];
            }

            if (deg == 0) {
                /* Isolated heavy atom: never covers any bonds */
                dead[u] = 1;
                inv_next[u] = inv_prev[u];
                continue;
            }

            /* Sort neighbor keys */
            for (int i = 1; i < deg; i++) {
                uint64_t key = nbr_keys[i];
                int j = i;
                while (j > 0 && nbr_keys[j - 1] > key) {
                    nbr_keys[j] = nbr_keys[j - 1];
                    j--;
                }
                nbr_keys[j] = key;
            }
            uint64_t h = rkc_hash_combine((uint64_t)r, inv_prev[u]);
            for (int i = 0; i < deg; i++) h = rkc_hash_combine(h, nbr_keys[i]);
            h = rkc_splitmix64(h);
            inv_next[u] = h;

            uint64_t bh = bitset_hash(dst_bs, nwords);
            if (bitset_seen(seen, n_seen, seen_words, nwords, dst_bs, bh)) {
                dead[u] = 1;
            } else {
                cands[n_cands].inv = h;
                cands[n_cands].heavy_idx = u;
                n_cands++;
            }
        }

        /* Sort surviving candidates by (inv, heavy_idx) and deduplicate same bond-set */
        if (n_cands > 1) {
            qsort(cands, (size_t)n_cands, sizeof(morgan_cand_t), cmp_morgan_cand);
        }
        int round_start = n_seen;
        for (int c = 0; c < n_cands; c++) {
            int u = cands[c].heavy_idx;
            const uint64_t* bs = bs_next + (size_t)u * (size_t)nwords;
            uint64_t bh = bitset_hash(bs, nwords);
            if (bitset_seen(seen + round_start, n_seen - round_start, seen_words, nwords, bs, bh)) {
                /* Another atom at the same radius already covers this exact bond set */
                continue;
            }
            memcpy(seen_words + (size_t)n_seen * (size_t)nwords, bs, (size_t)nwords * sizeof(uint64_t));
            seen[n_seen].bond_hash = bh;
            seen[n_seen].offset = n_seen;
            n_seen++;

            uint64_t id = cands[c].inv;
            if (ids && (size_t)total_emitted < capacity) ids[total_emitted] = id;
            if (emitted_tmp) emitted_tmp[total_emitted] = id;
            total_emitted++;
        }

        if (unique_counts_by_r) {
            uint64_t* tmp = (uint64_t*)malloc((size_t)total_emitted * sizeof(uint64_t));
            if (tmp) {
                memcpy(tmp, emitted_tmp, (size_t)total_emitted * sizeof(uint64_t));
                qsort(tmp, (size_t)total_emitted, sizeof(uint64_t), cmp_u64_asc);
                int uniq = 0;
                for (int k = 0; k < total_emitted; k++) {
                    if (k == 0 || tmp[k] != tmp[k - 1]) uniq++;
                }
                unique_counts_by_r[r] = uniq;
                free(tmp);
            } else {
                unique_counts_by_r[r] = 0;
            }
        }

        uint64_t* t_inv = inv_prev; inv_prev = inv_next; inv_next = t_inv;
        uint64_t* t_bs  = bs_prev;  bs_prev  = bs_next;  bs_next  = t_bs;
    }

    free(inv_prev); free(inv_next); free(dead);
    free(bs_prev); free(bs_next); free(seen); free(seen_words);
    free(cands); free(emitted_tmp);
    if (a2h != stack_a2h) free(a2h);
    if (h2a != stack_h2a) free(h2a);
    if (b2hb != stack_b2hb) free(b2hb);
    return total_emitted;
}

int molecule_morgan_fingerprint(const molecule_t* mol, int radius,
                                uint64_t* ids, size_t capacity) {
    if (!mol || radius < 0 || radius > CCHEM_MAX_FP_RADIUS || !mol->rings_computed)
        return CCHEM_ERROR_INVALID_INPUT;
    if (!ids) {
        int heavy = 0;
        for (int i = 0; i < mol->num_atoms; i++) heavy += (mol->atoms[i].element != ELEM_H);
        return heavy * (radius + 1);
    }
    return compute_morgan_core(mol, radius, ids, capacity, NULL);
}

/* ============================================================================
 * 2. Hall-Kier Chi0n..Chi4n (n-variant connectivity, bond-path convention)
 * ============================================================================ */

typedef struct {
    int path[5];
    double sum[5];
    double* w;
} chin_ctx_t;

static void chin_extend(const molecule_t* mol, chin_ctx_t* ctx, int depth, double prod) {
    const atom_t* a = &mol->atoms[ctx->path[depth]];
    int length = depth + 1;
    for (int j = 0; j < a->num_neighbors; j++) {
        int next = a->neighbors[j];
        if (mol->atoms[next].element == ELEM_H) continue;
        if (depth && next == ctx->path[depth - 1]) continue;
        int prev = 0;
        while (prev < depth && ctx->path[prev] != next) prev++;
        bool closed = prev < depth;
        bool take = ctx->path[0] < next;
        double next_prod = prod;
        if (closed && prev == 0) {
            take = ctx->path[1] < ctx->path[depth];
            for (int k = 1; k <= depth; k++) {
                if (ctx->path[k] < next) take = false;
            }
        } else {
            if (closed) take = ctx->path[2] < ctx->path[3];
            next_prod *= ctx->w[next];
        }
        if (take) ctx->sum[length] += next_prod;
        if (!closed && length < 4) {
            ctx->path[length] = next;
            chin_extend(mol, ctx, length, next_prod);
        }
    }
}

static void compute_chin(const molecule_t* mol, double out[5]) {
    for (int k = 0; k < 5; k++) out[k] = 0.0;
    int na = mol->num_atoms;
    if (na <= 0) return;

    double stack_w[RKC_STACK_ATOMS];
    double* w = (na <= RKC_STACK_ATOMS) ? stack_w : (double*)calloc((size_t)na, sizeof(double));
    if (!w) return;
    if (w == stack_w) memset(w, 0, (size_t)na * sizeof(double));

    double chi0n = 0.0;
    for (int i = 0; i < na; i++) {
        const atom_t* a = &mol->atoms[i];
        if (a->element == ELEM_H) continue;
        int dn = outer_electrons(a->element) - attached_h(mol, a);
        if (dn > 0) {
            double inv_s = 1.0 / sqrt((double)dn);
            w[i] = inv_s;
            chi0n += inv_s;
        }
    }

    chin_ctx_t ctx = {0};
    ctx.w = w;
    for (int i = 0; i < na; i++) {
        if (mol->atoms[i].element == ELEM_H || w[i] == 0.0) continue;
        ctx.path[0] = i;
        chin_extend(mol, &ctx, 0, w[i]);
    }
    out[0] = chi0n;
    out[1] = ctx.sum[1];
    out[2] = ctx.sum[2];
    out[3] = ctx.sum[3];
    out[4] = ctx.sum[4];

    if (w != stack_w) free(w);
}

/* ============================================================================
 * 3. NEON-Accelerated Bonchev-Trinajstic Ipc & AvgIpc via Characteristic Poly
 * ============================================================================ */

static void compute_ipc(const molecule_t* mol, double* out_ipc, double* out_avg_ipc) {
    *out_ipc = 0.0;
    *out_avg_ipc = 0.0;
    fast_graph_t* g = fast_graph_get(mol);
    if (!g || g->n <= 0) return;
    int n = g->n;
    if (n == 1) return;
    if (!fast_graph_ensure_adj_eig(g)) return;

    double stack_c[RKC_STACK_ATOMS + 1];
    double* c = (n <= RKC_STACK_ATOMS)
        ? stack_c
        : (double*)malloc((size_t)(n + 1) * sizeof(double));
    if (!c) return;

    /* Expand prod_{i=0..n-1} (x - lambda_i) in O(n^2) with ARM NEON FMA.
     * Maintain a power-of-2 log2 scale factor so huge molecules never overflow
     * for AvgIpc while keeping exact coefficients for Ipc when representable. */
    c[0] = 1.0;
    for (int k = 1; k <= n; k++) c[k] = 0.0;

    double log2_scale = 0.0;
    const double* eig = g->adj_eig;
    for (int i = 0; i < n; i++) {
        double lam = eig[i];
        int deg = i + 1;
        /* Update c[k] = c[k] - lam * c[k - 1] for k = deg down to 1 */
        int k = deg;
#if RKC_HAVE_NEON
        float64x2_t vlam = vdupq_n_f64(lam);
        for (; k >= 2; k -= 2) {
            /* Reads c[k-1], c[k] and c[k-2], c[k-1] before writing c[k-1], c[k] */
            float64x2_t vcur = vld1q_f64(c + (k - 1));
            float64x2_t vprv = vld1q_f64(c + (k - 2));
            float64x2_t vres = vfmsq_f64(vcur, vlam, vprv);
            vst1q_f64(c + (k - 1), vres);
        }
#endif
        for (; k >= 1; k--) {
            c[k] -= lam * c[k - 1];
        }

        /* Rescale by 2^-64 if any coefficient exceeds 1e150 to avoid Inf/NaN */
        double peak = 0.0;
        for (int j = 0; j <= deg; j++) {
            double a = fabs(c[j]);
            if (a > peak) peak = a;
        }
        if (peak > 1e150) {
            const double inv_s = ldexp(1.0, -64);
            int j = 0;
#if RKC_HAVE_NEON
            float64x2_t vs = vdupq_n_f64(inv_s);
            for (; j + 1 <= deg; j += 2) {
                vst1q_f64(c + j, vmulq_f64(vld1q_f64(c + j), vs));
            }
#endif
            for (; j <= deg; j++) c[j] *= inv_s;
            log2_scale += 64.0;
        }
    }

    /* Sum |c_k| (rounding exact integer coefficients when unscaled & <= 1e15) */
    double total = 0.0;
    for (int k = 0; k <= n; k++) {
        double a = fabs(c[k]);
        if (log2_scale == 0.0) {
            if (a < 1e-6) a = 0.0;
            else if (a < 1e15) a = floor(a + 0.5);
        } else if (a < 1e-12) {
            a = 0.0;
        }
        c[k] = a;
        total += a;
    }

    if (total > 0.0) {
        double avg_h = 0.0;
        double inv_tot = 1.0 / total;
        for (int k = 0; k <= n; k++) {
            if (c[k] > 0.0) {
                double p = c[k] * inv_tot;
                avg_h -= p * log2(p);
            }
        }
        *out_avg_ipc = isfinite(avg_h) ? avg_h : 0.0;
        double full_tot = (log2_scale == 0.0) ? total : ldexp(total, (int)log2_scale);
        double ipc = full_tot * (*out_avg_ipc);
        *out_ipc = isfinite(ipc) ? ipc : DBL_MAX * 0.5;
    }

    if (c != stack_c) free(c);
}

/* ============================================================================
 * 4. NEON-Accelerated Extrema (E-State & Partial Charges) + Scalar Counts
 * ============================================================================ */

static void neon_abs_extrema(const double* arr, int n, double* out_max_abs, double* out_min_abs) {
    if (n <= 0) {
        *out_max_abs = 0.0;
        *out_min_abs = 0.0;
        return;
    }
    double max_a = 0.0;
    double min_a = DBL_MAX;
    int i = 0;
#if RKC_HAVE_NEON
    float64x2_t vmax = vdupq_n_f64(0.0);
    float64x2_t vmin = vdupq_n_f64(DBL_MAX);
    for (; i + 1 < n; i += 2) {
        float64x2_t va = vabsq_f64(vld1q_f64(arr + i));
        vmax = vmaxq_f64(vmax, va);
        vmin = vminq_f64(vmin, va);
    }
    max_a = fmax(vgetq_lane_f64(vmax, 0), vgetq_lane_f64(vmax, 1));
    min_a = fmin(vgetq_lane_f64(vmin, 0), vgetq_lane_f64(vmin, 1));
#endif
    for (; i < n; i++) {
        double a = fabs(arr[i]);
        if (a > max_a) max_a = a;
        if (a < min_a) min_a = a;
    }
    *out_max_abs = max_a;
    *out_min_abs = (min_a < DBL_MAX * 0.5) ? min_a : 0.0;
}

static void neon_signed_extrema(const double* arr, int n, double* out_max, double* out_min) {
    if (n <= 0) {
        *out_max = 0.0;
        *out_min = 0.0;
        return;
    }
    double mx = -DBL_MAX;
    double mn = DBL_MAX;
    int i = 0;
#if RKC_HAVE_NEON
    float64x2_t vmax = vdupq_n_f64(-DBL_MAX);
    float64x2_t vmin = vdupq_n_f64(DBL_MAX);
    for (; i + 1 < n; i += 2) {
        float64x2_t v = vld1q_f64(arr + i);
        vmax = vmaxq_f64(vmax, v);
        vmin = vminq_f64(vmin, v);
    }
    mx = fmax(vgetq_lane_f64(vmax, 0), vgetq_lane_f64(vmax, 1));
    mn = fmin(vgetq_lane_f64(vmin, 0), vgetq_lane_f64(vmin, 1));
#endif
    for (; i < n; i++) {
        double v = arr[i];
        if (v > mx) mx = v;
        if (v < mn) mn = v;
    }
    *out_max = mx;
    *out_min = mn;
}

/* RDKit CalcNumAmideBonds: single bond between aliphatic C(=O) and aliphatic N */
static int count_rdkit_amide_bonds(const molecule_t* mol) {
    int count = 0;
    for (int b = 0; b < mol->num_bonds; b++) {
        const bond_t* bond = &mol->bonds[b];
        if (bond->aromatic || bond_base_type(bond->type) != BOND_SINGLE) continue;
        const atom_t* a1 = &mol->atoms[bond->atom1];
        const atom_t* a2 = &mol->atoms[bond->atom2];
        const atom_t* c = NULL;
        const atom_t* n = NULL;
        if (a1->element == ELEM_C && !a1->aromatic && a2->element == ELEM_N && !a2->aromatic) {
            c = a1; n = a2;
        } else if (a2->element == ELEM_C && !a2->aromatic && a1->element == ELEM_N && !a1->aromatic) {
            c = a2; n = a1;
        } else {
            continue;
        }
        (void)n;
        bool has_oxo = false;
        for (int j = 0; j < c->num_neighbors; j++) {
            const bond_t* cb = &mol->bonds[c->neighbor_bonds[j]];
            if (cb->aromatic || bond_base_type(cb->type) != BOND_DOUBLE) continue;
            const atom_t* o = &mol->atoms[c->neighbors[j]];
            if (o->element == ELEM_O && !o->aromatic) {
                has_oxo = true;
                break;
            }
        }
        if (has_oxo) count++;
    }
    return count;
}

/* ============================================================================
 * Unified Cached Batch Computation
 * ============================================================================ */

static int compute_rdkit_classic_all(const molecule_t* mol, descriptor_value_t* v) {
    if (!mol || !v) return -1;
    memset(v, 0, NUM_RDKIT_CLASSIC * sizeof(*v));

    int na = mol->num_atoms;
    int heavy = 0;
    int64_t nhoh = 0, no_cnt = 0;

    double stack_es[RKC_STACK_ATOMS];
    double stack_q[RKC_STACK_ATOMS];
    double* heavy_es = (na <= RKC_STACK_ATOMS) ? stack_es : (double*)malloc((size_t)(na > 0 ? na : 1) * sizeof(double));
    double* heavy_q  = (na <= RKC_STACK_ATOMS) ? stack_q  : (double*)malloc((size_t)(na > 0 ? na : 1) * sizeof(double));
    if (!heavy_es || !heavy_q) {
        if (heavy_es != stack_es) free(heavy_es);
        if (heavy_q  != stack_q)  free(heavy_q);
        return -1;
    }

    const distance_stats_t* stats = distance_stats(mol);
    const double* charges = gasteiger_charges(mol);

    int n_q = 0;
    for (int i = 0; i < na; i++) {
        const atom_t* a = &mol->atoms[i];
        if (a->element == ELEM_N || a->element == ELEM_O) {
            no_cnt++;
            nhoh += attached_h(mol, a);
        }
        if (a->element == ELEM_H) continue;
        if (stats) heavy_es[heavy] = stats->estate[i];
        if (charges && isfinite(charges[i])) heavy_q[n_q++] = charges[i];
        heavy++;
    }

    /* 1. E-State & Partial Charge absolute extrema (NEON) */
    if (stats && heavy > 0) {
        double max_aes = 0.0, min_aes = 0.0;
        neon_abs_extrema(heavy_es, heavy, &max_aes, &min_aes);
        v[RKC_MaxAbsEStateIndex].d = max_aes;
        v[RKC_MinAbsEStateIndex].d = min_aes;
    }
    if (charges && n_q > 0) {
        /* RDKit MaxAbsPartialCharge = max(|max_q|, |min_q|),
         *       MinAbsPartialCharge = min(|max_q|, |min_q|). */
        double max_q = 0.0, min_q = 0.0;
        neon_signed_extrema(heavy_q, n_q, &max_q, &min_q);
        double a1 = fabs(max_q), a2 = fabs(min_q);
        v[RKC_MaxAbsPartialCharge].d = fmax(a1, a2);
        v[RKC_MinAbsPartialCharge].d = fmin(a1, a2);
    }

    if (heavy_es != stack_es) free(heavy_es);
    if (heavy_q  != stack_q)  free(heavy_q);

    /* 2. Chi0n..Chi4n */
    double chin[5];
    compute_chin(mol, chin);
    v[RKC_Chi0n].d = chin[0];
    v[RKC_Chi1n].d = chin[1];
    v[RKC_Chi2n].d = chin[2];
    v[RKC_Chi3n].d = chin[3];
    v[RKC_Chi4n].d = chin[4];

    /* 3. FpDensityMorgan1, 2, 3 */
    if (heavy > 0 && mol->rings_computed) {
        int uniq_by_r[4] = {0, 0, 0, 0};
        if (compute_morgan_core(mol, 3, NULL, 0, uniq_by_r) >= 0) {
            double inv_h = 1.0 / (double)heavy;
            v[RKC_FpDensityMorgan1].d = (double)uniq_by_r[1] * inv_h;
            v[RKC_FpDensityMorgan2].d = (double)uniq_by_r[2] * inv_h;
            v[RKC_FpDensityMorgan3].d = (double)uniq_by_r[3] * inv_h;
        }
    }

    /* 4. Ipc & AvgIpc (NEON) */
    double ipc = 0.0, avg_ipc = 0.0;
    compute_ipc(mol, &ipc, &avg_ipc);
    v[RKC_Ipc].d = ipc;
    v[RKC_AvgIpc].d = avg_ipc;

    /* 5. Lipinski, Ring Subtypes, Amide, Stereo, Phi */
    v[RKC_NHOHCount].i = nhoh;
    v[RKC_NOCount].i = no_cnt;

    int64_t aliph_carbo = 0, aliph_het = 0, arom_carbo = 0;
    int64_t sat_carbo = 0, sat_het = 0;
    for (int r = 0; r < mol->num_rings; r++) {
        const ring_t* ring = &mol->rings[r];
        bool has_het = false;
        for (int k = 0; k < ring->size; k++) {
            if (mol->atoms[ring->atoms[k]].element != ELEM_C) {
                has_het = true;
                break;
            }
        }
        if (ring->aromatic) {
            if (!has_het) arom_carbo++;
        } else {
            if (has_het) aliph_het++;
            else aliph_carbo++;

            bool saturated = true;
            for (int k = 0; k < ring->size; k++) {
                int u = ring->atoms[k];
                int w = ring->atoms[(k + 1) % ring->size];
                const atom_t* au = &mol->atoms[u];
                for (int j = 0; j < au->num_neighbors; j++) {
                    if (au->neighbors[j] == w) {
                        const bond_t* b = &mol->bonds[au->neighbor_bonds[j]];
                        if (b->aromatic || bond_base_type(b->type) != BOND_SINGLE) {
                            saturated = false;
                        }
                        break;
                    }
                }
                if (!saturated) break;
            }
            if (saturated) {
                if (has_het) sat_het++;
                else sat_carbo++;
            }
        }
    }
    v[RKC_NumAliphaticCarbocycles].i = aliph_carbo;
    v[RKC_NumAliphaticHeterocycles].i = aliph_het;
    v[RKC_NumAromaticCarbocycles].i = arom_carbo;
    v[RKC_NumSaturatedCarbocycles].i = sat_carbo;
    v[RKC_NumSaturatedHeterocycles].i = sat_het;
    v[RKC_NumAmideBonds].i = count_rdkit_amide_bonds(mol);

    const stereo_counts_t* st = stereocenters(mol);
    if (st) {
        v[RKC_NumAtomStereoCenters].i = st->potential;
        int64_t unspec = (int64_t)st->potential - (int64_t)st->assigned;
        v[RKC_NumUnspecifiedAtomStereoCenters].i = unspec > 0 ? unspec : 0;
    }

    descriptor_value_t phi_val = {0};
    if (kier_flexibility(mol, &phi_val) == CCHEM_OK && isfinite(phi_val.d)) {
        v[RKC_Phi].d = phi_val.d;
    }

    return NUM_RDKIT_CLASSIC;
}

DEFINE_DESCRIPTOR_CACHE(compute_rdkit_classic_all, NUM_RDKIT_CLASSIC)

#define RKC_FN(col, type, text) \
static cchem_status_t rkc_desc_##col(const molecule_t* mol, descriptor_value_t* value) { \
    return cached_value(mol, RKC_##col, value); \
}
RDKIT_CLASSIC_COLUMNS(RKC_FN)
#undef RKC_FN

void descriptors_register_rdkit_classic(void) {
#define RKC_REG(col, type, text) do { \
    descriptor_def_t def = {0}; \
    strncpy(def.name, #col, MAX_DESCRIPTOR_NAME - 1); \
    strncpy(def.description, text, sizeof(def.description) - 1); \
    def.category = DESC_CATEGORY_PROPERTIES; \
    def.value_type = DESC_VALUE_##type; \
    def.compute = rkc_desc_##col; \
    descriptor_register(&def); \
} while (0);
    RDKIT_CLASSIC_COLUMNS(RKC_REG)
#undef RKC_REG
}
