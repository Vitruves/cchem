/**
 * @file rdkit_fragments.c
 * @brief All 85 classic published RDKit Fragment Descriptors (fr_*) with ARM NEON
 *
 * Implements the 85 functional-group and pharmacophore fragment counters defined
 * in RDKit's Data/FragmentDescriptors.csv (uniquified substructure match counts)
 * in a single cached O(V + E + R) pass with ARM NEON uint8x16_t vectorized
 * single-atom sweeps and compact per-atom structural pre-classification.
 *
 * All descriptors are strictly invariant to atom ordering, explicit/implicit H,
 * and Kekule/aromatic representation.
 */

#include "cchem/compat.h"
#include <stdbool.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

#include "cache.h"
#include "chemistry.h"
#include "cchem/utils/descriptors.h"

#if (defined(__ARM_NEON) || defined(__aarch64__)) && !defined(CCHEM_RDKIT_FRAGMENTS_DISABLE_NEON)
#include <arm_neon.h>
#define RKF_HAVE_NEON 1
#else
#define RKF_HAVE_NEON 0
#endif

#define RKF_STACK_ATOMS 256

#define RDKIT_FRAGMENT_COLUMNS(X) \
    X(fr_Al_COO, "Number of aliphatic carboxylic acids") \
    X(fr_Al_OH, "Number of aliphatic hydroxyl groups") \
    X(fr_Al_OH_noTert, "Number of aliphatic hydroxyl groups excluding tert-OH") \
    X(fr_ArN, "Number of N functional groups attached to aromatics") \
    X(fr_Ar_COO, "Number of aromatic carboxylic acids") \
    X(fr_Ar_N, "Number of aromatic nitrogens") \
    X(fr_Ar_NH, "Number of aromatic amines") \
    X(fr_Ar_OH, "Number of aromatic hydroxyl groups") \
    X(fr_COO, "Number of carboxylic acids") \
    X(fr_COO2, "Number of carboxylic acids (pattern 2)") \
    X(fr_C_O, "Number of carbonyl O") \
    X(fr_C_O_noCOO, "Number of carbonyl O, excluding COOH") \
    X(fr_C_S, "Number of thiocarbonyl") \
    X(fr_HOCCN, "Number of C(OH)CCN-Ctert-alkyl or C(OH)CCNcyclic") \
    X(fr_Imine, "Number of Imines") \
    X(fr_NH0, "Number of Tertiary amines") \
    X(fr_NH1, "Number of Secondary amines") \
    X(fr_NH2, "Number of Primary amines") \
    X(fr_N_O, "Number of hydroxylamine groups") \
    X(fr_Ndealkylation1, "Number of XCCNR groups") \
    X(fr_Ndealkylation2, "Number of tert-alicyclic amines") \
    X(fr_Nhpyrrole, "Number of H-pyrrole nitrogens") \
    X(fr_SH, "Number of thiol groups") \
    X(fr_aldehyde, "Number of aldehydes") \
    X(fr_alkyl_carbamate, "Number of alkyl carbamates") \
    X(fr_alkyl_halide, "Number of alkyl halides") \
    X(fr_allylic_oxid, "Number of allylic oxidation sites") \
    X(fr_amide, "Number of amides") \
    X(fr_amidine, "Number of amidine groups") \
    X(fr_aniline, "Number of anilines") \
    X(fr_aryl_methyl, "Number of aryl methyl sites for hydroxylation") \
    X(fr_azide, "Number of azide groups") \
    X(fr_azo, "Number of azo groups") \
    X(fr_barbitur, "Number of barbiturate groups") \
    X(fr_benzene, "Number of benzene rings") \
    X(fr_benzodiazepine, "Number of benzodiazepines") \
    X(fr_bicyclic, "Number of bicyclic ring junctions") \
    X(fr_diazo, "Number of diazo groups") \
    X(fr_dihydropyridine, "Number of dihydropyridines") \
    X(fr_epoxide, "Number of epoxide rings") \
    X(fr_ester, "Number of esters") \
    X(fr_ether, "Number of ether oxygens") \
    X(fr_furan, "Number of furan rings") \
    X(fr_guanido, "Number of guanidine groups") \
    X(fr_halogen, "Number of halogens") \
    X(fr_hdrzine, "Number of hydrazine groups") \
    X(fr_hdrzone, "Number of hydrazone groups") \
    X(fr_imidazole, "Number of imidazole rings") \
    X(fr_imide, "Number of imide groups") \
    X(fr_isocyan, "Number of isocyanates") \
    X(fr_isothiocyan, "Number of isothiocyanates") \
    X(fr_ketone, "Number of ketones") \
    X(fr_ketone_Topliss, "Number of Topliss ketones") \
    X(fr_lactam, "Number of beta lactams") \
    X(fr_lactone, "Number of cyclic esters (lactones)") \
    X(fr_methoxy, "Number of methoxy groups -OCH3") \
    X(fr_morpholine, "Number of morpholine rings") \
    X(fr_nitrile, "Number of nitriles") \
    X(fr_nitro, "Number of nitro groups") \
    X(fr_nitro_arom, "Number of nitro benzene ring substituents") \
    X(fr_nitro_arom_nonortho, "Number of non-ortho nitro benzene ring substituents") \
    X(fr_nitroso, "Number of nitroso groups, excluding NO2") \
    X(fr_oxazole, "Number of oxazole rings") \
    X(fr_oxime, "Number of oxime groups") \
    X(fr_para_hydroxylation, "Number of para-hydroxylation sites") \
    X(fr_phenol, "Number of phenols") \
    X(fr_phenol_noOrthoHbond, "Number of phenolic OH excluding ortho H-bond") \
    X(fr_phos_acid, "Number of phosphoric acid groups") \
    X(fr_phos_ester, "Number of phosphoric ester groups") \
    X(fr_piperdine, "Number of piperidine rings") \
    X(fr_piperzine, "Number of piperazine rings") \
    X(fr_priamide, "Number of primary amides") \
    X(fr_prisulfonamd, "Number of primary sulfonamides") \
    X(fr_pyridine, "Number of pyridine rings") \
    X(fr_quatN, "Number of quaternary nitrogens") \
    X(fr_sulfide, "Number of thioethers") \
    X(fr_sulfonamd, "Number of sulfonamides") \
    X(fr_sulfone, "Number of sulfone groups") \
    X(fr_term_acetylene, "Number of terminal acetylenes") \
    X(fr_tetrazole, "Number of tetrazole rings") \
    X(fr_thiazole, "Number of thiazole rings") \
    X(fr_thiocyan, "Number of thiocyanates") \
    X(fr_thiophene, "Number of thiophene rings") \
    X(fr_unbrch_alkane, "Number of unbranched alkane 4-chains") \
    X(fr_urea, "Number of urea groups")

enum {
#define RKF_ENUM(col, text) RKF_##col,
    RDKIT_FRAGMENT_COLUMNS(RKF_ENUM)
#undef RKF_ENUM
    NUM_RDKIT_FRAGMENTS
};

/* Per-atom precomputed attributes for fast O(1) SMARTS predicate tests */
typedef struct {
    int n;
    uint8_t* elem;
    uint8_t* arom;
    uint8_t* hcnt;
    uint8_t* hdeg;   /* RDKit D (heavy neighbors) */
    uint8_t* xdeg;   /* RDKit X (total connectivity = hdeg + hcnt) */
    uint8_t* val;    /* RDKit v (total valence) */
    uint8_t* rcnt;   /* RDKit R (SSSR ring count) */
    int8_t*  chg;
    uint8_t* has_double_o;  /* has =O (aliphatic O, non-aromatic double bond) */
    uint8_t* has_single_oh; /* has -OH (single bond to aliphatic O with H>=1) */
    uint8_t* is_nitro_n;    /* matches [$([NX3](=O)=O),$([NX3+](=O)[O-])] */
    uint8_t* in_benzene;    /* atom belongs to an aromatic 6-carbon ring */
    uint8_t* in_ring_size;  /* bitmask: bit s set if atom in ring of size s (3..8) */
} rkf_ctx_t;

static inline bool is_single(const bond_t* b) {
    return !b->aromatic && bond_base_type(b->type) == BOND_SINGLE;
}
static inline bool is_double(const bond_t* b) {
    return !b->aromatic && bond_base_type(b->type) == BOND_DOUBLE;
}
static inline bool is_triple(const bond_t* b) {
    return !b->aromatic && bond_base_type(b->type) == BOND_TRIPLE;
}
static inline bool is_arom_bond(const bond_t* b) {
    return b->aromatic || bond_base_type(b->type) == BOND_AROMATIC;
}
static inline bool is_aliph_c(const rkf_ctx_t* c, int i) { return c->elem[i] == ELEM_C && !c->arom[i]; }
static inline bool is_arom_c(const rkf_ctx_t* c, int i)  { return c->elem[i] == ELEM_C &&  c->arom[i]; }
static inline bool is_aliph_n(const rkf_ctx_t* c, int i) { return c->elem[i] == ELEM_N && !c->arom[i]; }
static inline bool is_aliph_o(const rkf_ctx_t* c, int i) { return c->elem[i] == ELEM_O && !c->arom[i]; }
static inline bool is_aliph_s(const rkf_ctx_t* c, int i) { return c->elem[i] == ELEM_S && !c->arom[i]; }

/* Does atom u have a bond to atom v? Return bond index or -1. */
static inline int find_bond(const molecule_t* mol, int u, int v) {
    const atom_t* a = &mol->atoms[u];
    for (int k = 0; k < a->num_neighbors; k++) {
        if (a->neighbors[k] == v) return a->neighbor_bonds[k];
    }
    return -1;
}

/* [O;H1,-] or [O;H,-1]: aliphatic O with hcnt==1 or charge==-1 */
static inline bool is_acid_o_h1_or_neg(const rkf_ctx_t* c, int i) {
    return is_aliph_o(c, i) && (c->hcnt[i] == 1 || c->chg[i] == -1);
}

/* [OX1H0-,OX2H1] */
static inline bool is_coo2_o(const rkf_ctx_t* c, int i) {
    if (!is_aliph_o(c, i)) return false;
    return (c->xdeg[i] == 1 && c->hcnt[i] == 0 && c->chg[i] == -1) ||
           (c->xdeg[i] == 2 && c->hcnt[i] == 1);
}

/* [OX1;+0,-1] connected by single or double bond */
static inline bool is_sulf_oxo(const rkf_ctx_t* c, const bond_t* b, int o) {
    if (!is_aliph_o(c, o)) return false;
    if (c->xdeg[o] != 1) return false;
    if (c->chg[o] != 0 && c->chg[o] != -1) return false;
    return is_double(b) || is_single(b);
}

/* Test whether atom i is a benzene ring atom with nitro substituent */
static bool atom_has_nitro(const molecule_t* mol, const rkf_ctx_t* c, int i) {
    const atom_t* a = &mol->atoms[i];
    for (int k = 0; k < a->num_neighbors; k++) {
        const bond_t* b = &mol->bonds[a->neighbor_bonds[k]];
        int nb = a->neighbors[k];
        if ((is_single(b) || is_arom_bond(b)) && c->is_nitro_n[nb]) return true;
    }
    return false;
}

/* Helper: check if atom c_idx has a non-aromatic single bond to another heavy atom
 * satisfying [CH2]-[OX2H], C(=O)[O;H1,-], or C(=O)-[NH2] (for fr_phenol_noOrthoHbond). */
static bool ortho_hbond_subst(const molecule_t* mol, const rkf_ctx_t* c, int ring_atom) {
    const atom_t* a = &mol->atoms[ring_atom];
    for (int k = 0; k < a->num_neighbors; k++) {
        const bond_t* b = &mol->bonds[a->neighbor_bonds[k]];
        if (!is_single(b)) continue; /* -!: means single non-aromatic */
        int x = a->neighbors[k];
        if (!is_aliph_c(c, x)) continue;
        /* Check [CH2]-[OX2H] */
        if (c->hcnt[x] == 2) {
            const atom_t* ax = &mol->atoms[x];
            for (int j = 0; j < ax->num_neighbors; j++) {
                int y = ax->neighbors[j];
                if (y == ring_atom) continue;
                const bond_t* bx = &mol->bonds[ax->neighbor_bonds[j]];
                if (is_single(bx) && is_aliph_o(c, y) && c->xdeg[y] == 2 && c->hcnt[y] == 1)
                    return true;
            }
        }
        /* Check C(=O)[O;H1,-] or C(=O)-[NH2] */
        if (c->has_double_o[x]) {
            const atom_t* ax = &mol->atoms[x];
            for (int j = 0; j < ax->num_neighbors; j++) {
                int y = ax->neighbors[j];
                if (y == ring_atom) continue;
                const bond_t* bx = &mol->bonds[ax->neighbor_bonds[j]];
                if (!is_single(bx)) continue;
                if (is_acid_o_h1_or_neg(c, y)) return true;
                if (is_aliph_n(c, y) && c->hcnt[y] == 2) return true;
            }
        }
    }
    return false;
}

/* Check if ring_atom has ANY non-aromatic bond to any heavy atom (!:*) */
static bool has_non_arom_subst(const molecule_t* mol, int ring_atom) {
    const atom_t* a = &mol->atoms[ring_atom];
    for (int k = 0; k < a->num_neighbors; k++) {
        int y = a->neighbors[k];
        if (mol->atoms[y].element == ELEM_H) continue;
        const bond_t* b = &mol->bonds[a->neighbor_bonds[k]];
        if (!is_arom_bond(b)) return true;
    }
    return false;
}

/* Phosphoric acid ligand test: [$([OX2H]),$([OX1-]),$([OX2]P)]
 * Note: in RDKit's SMARTS, [OX2]P matches any single-bonded [OX2] attached to P. */
static bool is_phos_acid_o(const molecule_t* mol, const rkf_ctx_t* c, int o, int p_idx) {
    (void)mol; (void)p_idx;
    if (!is_aliph_o(c, o)) return false;
    if (c->xdeg[o] == 2) return true; /* matches both [OX2H] and [OX2]P (since o is bonded to p_idx) */
    if (c->xdeg[o] == 1 && c->chg[o] == -1) return true;
    return false;
}

/* [OX2][#6] */
static bool is_phos_ester_o(const molecule_t* mol, const rkf_ctx_t* c, int o, int p_idx) {
    if (!is_aliph_o(c, o) || c->xdeg[o] != 2) return false;
    const atom_t* ao = &mol->atoms[o];
    for (int k = 0; k < ao->num_neighbors; k++) {
        int nb = ao->neighbors[k];
        if (nb != p_idx && c->elem[nb] == ELEM_C &&
            is_single(&mol->bonds[ao->neighbor_bonds[k]])) return true;
    }
    return false;
}

/* NEON-accelerated single-atom fragment counters */
static void neon_single_atom_counts(const rkf_ctx_t* c, int64_t out[NUM_RDKIT_FRAGMENTS]) {
    int n = c->n;
    int64_t hal = 0, nh2 = 0, nh1 = 0, nh0 = 0, ar_n = 0, ar_nh = 0, sh = 0;
    int i = 0;
#if RKF_HAVE_NEON
    uint8x16_t vF  = vdupq_n_u8(ELEM_F);
    uint8x16_t vCl = vdupq_n_u8(ELEM_Cl);
    uint8x16_t vBr = vdupq_n_u8(ELEM_Br);
    uint8x16_t vI  = vdupq_n_u8(ELEM_I);
    uint8x16_t vN  = vdupq_n_u8(ELEM_N);
    uint8x16_t vS  = vdupq_n_u8(ELEM_S);
    uint8x16_t v0  = vdupq_n_u8(0);
    uint8x16_t v1  = vdupq_n_u8(1);
    uint8x16_t v2  = vdupq_n_u8(2);

    for (; i + 15 < n; i += 16) {
        uint8x16_t el = vld1q_u8(c->elem + i);
        uint8x16_t ar = vld1q_u8(c->arom + i);
        uint8x16_t hc = vld1q_u8(c->hcnt + i);

        uint8x16_t m_hal = vorrq_u8(vorrq_u8(vceqq_u8(el, vF), vceqq_u8(el, vCl)),
                                    vorrq_u8(vceqq_u8(el, vBr), vceqq_u8(el, vI)));
        hal += vaddlvq_u8(vandq_u8(m_hal, v1));

        uint8x16_t m_n = vceqq_u8(el, vN);
        uint8x16_t m_arn = vandq_u8(m_n, vceqq_u8(ar, v1));
        ar_n  += vaddlvq_u8(vandq_u8(m_arn, v1));
        ar_nh += vaddlvq_u8(vandq_u8(vandq_u8(m_arn, vceqq_u8(hc, v1)), v1));
        nh2   += vaddlvq_u8(vandq_u8(vandq_u8(m_n, vceqq_u8(hc, v2)), v1));
        nh1   += vaddlvq_u8(vandq_u8(vandq_u8(m_n, vceqq_u8(hc, v1)), v1));
        nh0   += vaddlvq_u8(vandq_u8(vandq_u8(m_n, vceqq_u8(hc, v0)), v1));

        /* [SH]: aliphatic S with hcnt == 1 */
        uint8x16_t m_sh = vandq_u8(vandq_u8(vceqq_u8(el, vS), vceqq_u8(ar, v0)),
                                   vceqq_u8(hc, v1));
        sh += vaddlvq_u8(vandq_u8(m_sh, v1));
    }
#endif
    for (; i < n; i++) {
        uint8_t e = c->elem[i];
        uint8_t ar = c->arom[i];
        uint8_t h = c->hcnt[i];
        if (e == ELEM_F || e == ELEM_Cl || e == ELEM_Br || e == ELEM_I) hal++;
        if (e == ELEM_N) {
            if (ar) {
                ar_n++;
                if (h == 1) ar_nh++;
            }
            if (h == 2) nh2++;
            else if (h == 1) nh1++;
            else if (h == 0) nh0++;
        }
        if (e == ELEM_S && !ar && h == 1) sh++;
    }
    out[RKF_fr_halogen]   = hal;
    out[RKF_fr_NH2]       = nh2;
    out[RKF_fr_NH1]       = nh1;
    out[RKF_fr_NH0]       = nh0;
    out[RKF_fr_Ar_N]      = ar_n;
    out[RKF_fr_Ar_NH]     = ar_nh;
    out[RKF_fr_Nhpyrrole] = ar_nh;
    out[RKF_fr_SH]        = sh;
}

/* ============================================================================
 * Main Single-Pass Fragment Matcher
 * ============================================================================ */

static int compute_rdkit_fragments_all(const molecule_t* mol, descriptor_value_t* v) {
    if (!mol || !v) return -1;
    int64_t cnt[NUM_RDKIT_FRAGMENTS];
    memset(cnt, 0, sizeof(cnt));

    int n = mol->num_atoms;
    if (n <= 0) {
        for (int i = 0; i < NUM_RDKIT_FRAGMENTS; i++) v[i].i = 0;
        return NUM_RDKIT_FRAGMENTS;
    }

    uint8_t st_elem[RKF_STACK_ATOMS], st_arom[RKF_STACK_ATOMS];
    uint8_t st_hcnt[RKF_STACK_ATOMS], st_hdeg[RKF_STACK_ATOMS];
    uint8_t st_xdeg[RKF_STACK_ATOMS], st_val[RKF_STACK_ATOMS];
    uint8_t st_rcnt[RKF_STACK_ATOMS], st_do[RKF_STACK_ATOMS];
    uint8_t st_soh[RKF_STACK_ATOMS], st_nitro[RKF_STACK_ATOMS];
    uint8_t st_benz[RKF_STACK_ATOMS], st_rsz[RKF_STACK_ATOMS];
    int8_t  st_chg[RKF_STACK_ATOMS];

    rkf_ctx_t c = {0};
    c.n = n;
    bool heap = (n > RKF_STACK_ATOMS);
    if (!heap) {
        c.elem = st_elem; c.arom = st_arom; c.hcnt = st_hcnt; c.hdeg = st_hdeg;
        c.xdeg = st_xdeg; c.val  = st_val;  c.rcnt = st_rcnt; c.chg  = st_chg;
        c.has_double_o = st_do; c.has_single_oh = st_soh; c.is_nitro_n = st_nitro;
        c.in_benzene = st_benz; c.in_ring_size = st_rsz;
    } else {
        c.elem = (uint8_t*)malloc((size_t)n);
        c.arom = (uint8_t*)malloc((size_t)n);
        c.hcnt = (uint8_t*)malloc((size_t)n);
        c.hdeg = (uint8_t*)malloc((size_t)n);
        c.xdeg = (uint8_t*)malloc((size_t)n);
        c.val  = (uint8_t*)malloc((size_t)n);
        c.rcnt = (uint8_t*)malloc((size_t)n);
        c.chg  = (int8_t*)malloc((size_t)n);
        c.has_double_o  = (uint8_t*)malloc((size_t)n);
        c.has_single_oh = (uint8_t*)malloc((size_t)n);
        c.is_nitro_n    = (uint8_t*)malloc((size_t)n);
        c.in_benzene    = (uint8_t*)malloc((size_t)n);
        c.in_ring_size  = (uint8_t*)malloc((size_t)n);
        if (!c.elem || !c.arom || !c.hcnt || !c.hdeg || !c.xdeg || !c.val ||
            !c.rcnt || !c.chg || !c.has_double_o || !c.has_single_oh ||
            !c.is_nitro_n || !c.in_benzene || !c.in_ring_size) {
            free(c.elem); free(c.arom); free(c.hcnt); free(c.hdeg);
            free(c.xdeg); free(c.val);  free(c.rcnt); free(c.chg);
            free(c.has_double_o); free(c.has_single_oh); free(c.is_nitro_n);
            free(c.in_benzene); free(c.in_ring_size);
            return -1;
        }
    }

    memset(c.has_double_o,  0, (size_t)n);
    memset(c.has_single_oh, 0, (size_t)n);
    memset(c.is_nitro_n,    0, (size_t)n);
    memset(c.in_benzene,    0, (size_t)n);
    memset(c.in_ring_size,  0, (size_t)n);

    /* Fill per-atom tables */
    for (int i = 0; i < n; i++) {
        const atom_t* a = &mol->atoms[i];
        c.elem[i] = (uint8_t)a->element;
        c.arom[i] = a->aromatic ? 1 : 0;
        int h = attached_h(mol, a);
        int hd = heavy_degree(mol, a);
        int bv = atom_bond_valence(a, mol) + a->implicit_h_count;
        c.hcnt[i] = (uint8_t)(h > 255 ? 255 : h);
        c.hdeg[i] = (uint8_t)(hd > 255 ? 255 : hd);
        c.xdeg[i] = (uint8_t)(hd + h > 255 ? 255 : hd + h);
        c.val[i]  = (uint8_t)(bv > 255 ? 255 : bv);
        c.rcnt[i] = (uint8_t)(a->ring_count > 255 ? 255 : a->ring_count);
        c.chg[i]  = (int8_t)a->charge;
    }

    /* Precompute local flags: has_double_o, has_single_oh, is_nitro_n */
    for (int i = 0; i < n; i++) {
        const atom_t* a = &mol->atoms[i];
        int do_cnt = 0, om_cnt = 0;
        for (int k = 0; k < a->num_neighbors; k++) {
            int nb = a->neighbors[k];
            const bond_t* b = &mol->bonds[a->neighbor_bonds[k]];
            if (is_double(b) && is_aliph_o(&c, nb)) {
                c.has_double_o[i] = 1;
                do_cnt++;
            }
            if (is_single(b) && is_aliph_o(&c, nb)) {
                if (c.hcnt[nb] >= 1) c.has_single_oh[i] = 1;
                if (c.chg[nb] == -1) om_cnt++;
            }
        }
        /* [$([NX3](=O)=O),$([NX3+](=O)[O-])] */
        if (is_aliph_n(&c, i) && c.xdeg[i] == 3) {
            if ((c.chg[i] == 0 && do_cnt >= 2) ||
                (c.chg[i] == 1 && do_cnt >= 1 && om_cnt >= 1)) {
                c.is_nitro_n[i] = 1;
            }
        }
    }

    /* Ring size masks & benzene membership */
    for (int r = 0; r < mol->num_rings; r++) {
        const ring_t* ring = &mol->rings[r];
        int sz = ring->size;
        if (sz >= 3 && sz <= 8) {
            uint8_t bit = (uint8_t)(1u << (sz - 3));
            for (int k = 0; k < sz; k++) c.in_ring_size[ring->atoms[k]] |= bit;
        }
        if (sz == 6 && ring->aromatic) {
            bool all_c = true;
            for (int k = 0; k < 6; k++) {
                if (!is_arom_c(&c, ring->atoms[k])) { all_c = false; break; }
            }
            if (all_c) {
                cnt[RKF_fr_benzene]++;
                for (int k = 0; k < 6; k++) c.in_benzene[ring->atoms[k]] = 1;
            }
        }
    }

    /* 1. NEON single-atom counts (8 descriptors) */
    neon_single_atom_counts(&c, cnt);

    /* 2. Ring-based fragment descriptors */
    for (int r = 0; r < mol->num_rings; r++) {
        const ring_t* ring = &mol->rings[r];
        int sz = ring->size;
        if (sz == 3 && !ring->aromatic) {
            /* fr_epoxide: O1CC1 (aliphatic 3-ring with 1 O, 2 C, all single bonds) */
            int nO = 0, nC = 0;
            bool all_s = true;
            for (int k = 0; k < 3; k++) {
                int u = ring->atoms[k], w = ring->atoms[(k + 1) % 3];
                if (is_aliph_o(&c, u)) nO++;
                else if (is_aliph_c(&c, u)) nC++;
                int bi = find_bond(mol, u, w);
                if (bi < 0 || !is_single(&mol->bonds[bi])) all_s = false;
            }
            if (nO == 1 && nC == 2 && all_s) cnt[RKF_fr_epoxide]++;
        } else if (sz == 4 && !ring->aromatic) {
            /* fr_lactam: N1C(=O)CC1 (beta lactam) */
            int nN = 0, nC = 0, n_idx = -1;
            bool all_s = true;
            for (int k = 0; k < 4; k++) {
                int u = ring->atoms[k], w = ring->atoms[(k + 1) % 4];
                if (is_aliph_n(&c, u)) { nN++; n_idx = k; }
                else if (is_aliph_c(&c, u)) nC++;
                int bi = find_bond(mol, u, w);
                if (bi < 0 || !is_single(&mol->bonds[bi])) all_s = false;
            }
            if (nN == 1 && nC == 3 && all_s) {
                int c_prev = ring->atoms[(n_idx + 3) % 4];
                int c_next = ring->atoms[(n_idx + 1) % 4];
                if (c.has_double_o[c_prev]) cnt[RKF_fr_lactam]++;
                if (c.has_double_o[c_next]) cnt[RKF_fr_lactam]++;
            }
        } else if (sz == 5 && ring->aromatic) {
            /* fr_furan (o1cccc1), fr_thiophene (s1cccc1), fr_imidazole (n1cncc1),
             * fr_thiazole (c1scnc1), fr_oxazole (c1ocnc1), fr_tetrazole (c1nnnn1) */
            int nC = 0, nN = 0, nO = 0, nS = 0;
            for (int k = 0; k < 5; k++) {
                uint8_t e = c.elem[ring->atoms[k]];
                if (e == ELEM_C) nC++;
                else if (e == ELEM_N) nN++;
                else if (e == ELEM_O) nO++;
                else if (e == ELEM_S) nS++;
            }
            if (nO == 1 && nC == 4) cnt[RKF_fr_furan]++;
            else if (nS == 1 && nC == 4) cnt[RKF_fr_thiophene]++;
            else if (nN == 4 && nC == 1) cnt[RKF_fr_tetrazole]++;
            else if (nN == 2 && nC == 3) {
                /* 1,3-diazole (imidazole): the two N are non-adjacent */
                bool adj_nn = false;
                for (int k = 0; k < 5; k++) {
                    if (c.elem[ring->atoms[k]] == ELEM_N &&
                        c.elem[ring->atoms[(k + 1) % 5]] == ELEM_N) adj_nn = true;
                }
                if (!adj_nn) cnt[RKF_fr_imidazole]++;
            } else if (nN == 1 && nS == 1 && nC == 3) {
                /* 1,3-thiazole: S and N non-adjacent */
                bool adj_sn = false;
                for (int k = 0; k < 5; k++) {
                    uint8_t e1 = c.elem[ring->atoms[k]], e2 = c.elem[ring->atoms[(k + 1) % 5]];
                    if ((e1 == ELEM_S && e2 == ELEM_N) || (e1 == ELEM_N && e2 == ELEM_S)) adj_sn = true;
                }
                if (!adj_sn) cnt[RKF_fr_thiazole]++;
            } else if (nN == 1 && nO == 1 && nC == 3) {
                /* 1,3-oxazole: O and N non-adjacent */
                bool adj_on = false;
                for (int k = 0; k < 5; k++) {
                    uint8_t e1 = c.elem[ring->atoms[k]], e2 = c.elem[ring->atoms[(k + 1) % 5]];
                    if ((e1 == ELEM_O && e2 == ELEM_N) || (e1 == ELEM_N && e2 == ELEM_O)) adj_on = true;
                }
                if (!adj_on) cnt[RKF_fr_oxazole]++;
            }
        } else if (sz == 6) {
            if (ring->aromatic) {
                /* fr_pyridine: n1ccccc1 */
                int nC = 0, nN = 0;
                for (int k = 0; k < 6; k++) {
                    if (c.elem[ring->atoms[k]] == ELEM_C) nC++;
                    else if (c.elem[ring->atoms[k]] == ELEM_N) nN++;
                }
                if (nN == 1 && nC == 5) cnt[RKF_fr_pyridine]++;
            } else {
                int nC = 0, nN = 0, nO = 0, n_pos[2] = {-1, -1}, o_pos = -1;
                int n_double = 0, n_single = 0;
                int btype[6];
                for (int k = 0; k < 6; k++) {
                    int u = ring->atoms[k], w = ring->atoms[(k + 1) % 6];
                    if (is_aliph_c(&c, u)) nC++;
                    else if (is_aliph_n(&c, u)) { if (nN < 2) n_pos[nN] = k; nN++; }
                    else if (is_aliph_o(&c, u)) { o_pos = k; nO++; }
                    int bi = find_bond(mol, u, w);
                    if (bi >= 0 && is_single(&mol->bonds[bi])) { btype[k] = 1; n_single++; }
                    else if (bi >= 0 && is_double(&mol->bonds[bi])) { btype[k] = 2; n_double++; }
                    else btype[k] = 0;
                }
                if (n_single == 6) {
                    if (nN == 1 && nC == 5) cnt[RKF_fr_piperdine]++;
                    else if (nN == 2 && nC == 4 && ((n_pos[1] - n_pos[0]) % 6 == 3)) cnt[RKF_fr_piperzine]++;
                    else if (nN == 1 && nO == 1 && nC == 4 && ((abs(o_pos - n_pos[0]) == 3))) cnt[RKF_fr_morpholine]++;
                    /* fr_barbitur: C1C(=O)NC(=O)NC1=O (2 N at 1,3 + 4 C with 3 C=O at positions adjacent to N) */
                    if (nN == 2 && nC == 4 && (n_pos[1] - n_pos[0] == 2 || n_pos[1] - n_pos[0] == 4)) {
                        int mid = (n_pos[1] - n_pos[0] == 2) ? (n_pos[0] + 1) : ((n_pos[1] + 1) % 6);
                        int opp = (mid + 3) % 6;
                        int fl1 = (opp + 5) % 6;
                        int fl2 = (opp + 1) % 6;
                        if (c.has_double_o[ring->atoms[mid]] &&
                            c.has_double_o[ring->atoms[fl1]] &&
                            c.has_double_o[ring->atoms[fl2]]) {
                            cnt[RKF_fr_barbitur]++;
                        }
                    }
                } else if (nN == 1 && nC == 5 && n_double == 2 && n_single == 4) {
                    /* fr_dihydropyridine: 1,4-DHP, 1,2-DHP, 2,3-DHP, 3,4-DHP */
                    int np = n_pos[0];
                    int n_atom = ring->atoms[np];
                    int b0 = btype[np], b1 = btype[(np+1)%6], b2 = btype[(np+2)%6];
                    int b3 = btype[(np+3)%6], b4 = btype[(np+4)%6], b5 = btype[(np+5)%6];
                    bool dhp = false;
                    /* 1) [NX3H1]1-C=C-C-C=C1 -> b0=1,b1=2,b2=1,b3=1,b4=2,b5=1 */
                    if (c.xdeg[n_atom] == 3 && c.hcnt[n_atom] == 1 &&
                        b0 == 1 && b1 == 2 && b2 == 1 && b3 == 1 && b4 == 2 && b5 == 1) dhp = true;
                    /* 4) [NX3H1]1-C-C=C-C=C1 (or mirrored) -> b0=1,b1=1,b2=2,b3=1,b4=2,b5=1 or b0=1,b1=2,b2=1,b3=2,b4=1,b5=1 */
                    if (c.xdeg[n_atom] == 3 && c.hcnt[n_atom] == 1 &&
                        ((b0 == 1 && b1 == 1 && b2 == 2 && b3 == 1 && b4 == 2 && b5 == 1) ||
                         (b0 == 1 && b1 == 2 && b2 == 1 && b3 == 2 && b4 == 1 && b5 == 1))) dhp = true;
                    /* 2,3) [Nv3]1=C-C-C=C-C1 or [Nv3]1=C-C=C-C-C1 (both orientations) */
                    if (c.val[n_atom] == 3) {
                        if ((b0 == 2 && b1 == 1 && b2 == 1 && b3 == 2 && b4 == 1 && b5 == 1) ||
                            (b5 == 2 && b4 == 1 && b3 == 1 && b2 == 2 && b1 == 1 && b0 == 1) ||
                            (b0 == 2 && b1 == 1 && b2 == 2 && b3 == 1 && b4 == 1 && b5 == 1) ||
                            (b5 == 2 && b4 == 1 && b3 == 2 && b2 == 1 && b1 == 1 && b0 == 1))
                            dhp = true;
                    }
                    if (dhp) cnt[RKF_fr_dihydropyridine]++;
                }
            }
        } else if (sz == 7 && !ring->aromatic) {
            /* fr_benzodiazepine:
             * [c&R2]12[c&R1][c&R1][c&R1][c&R1][c&R2]1[N&R1][C&R1][C&R1][N&R1]=[C&R1]2 */
            int c_ar_cnt = 0;
            for (int k = 0; k < 7; k++) {
                if (is_arom_c(&c, ring->atoms[k]) && c.rcnt[ring->atoms[k]] == 2) c_ar_cnt++;
            }
            if (c_ar_cnt == 2) {
                /* Find the two adjacent aromatic R2 fusion carbons */
                for (int k = 0; k < 7; k++) {
                    int a0 = ring->atoms[k];
                    int a1 = ring->atoms[(k + 1) % 7];
                    if (!(is_arom_c(&c, a0) && c.rcnt[a0] == 2 &&
                          is_arom_c(&c, a1) && c.rcnt[a1] == 2)) continue;
                    /* Check both traversal directions around the 7-ring */
                    for (int dir = 0; dir < 2; dir++) {
                        int s[7];
                        if (dir == 0) {
                            for (int m = 0; m < 7; m++) s[m] = ring->atoms[(k + m) % 7];
                        } else {
                            for (int m = 0; m < 7; m++) s[m] = ring->atoms[(k + 1 - m + 7) % 7];
                        }
                        /* s[0]=c1(R2), s[1]=c2(R2), s[2]=N(R1), s[3]=C(R1), s[4]=C(R1), s[5]=N(R1), s[6]=C(R1),
                         * with s[5]=s[6] double bond and all others single */
                        if (is_aliph_n(&c, s[2]) && c.rcnt[s[2]] == 1 &&
                            is_aliph_c(&c, s[3]) && c.rcnt[s[3]] == 1 &&
                            is_aliph_c(&c, s[4]) && c.rcnt[s[4]] == 1 &&
                            is_aliph_n(&c, s[5]) && c.rcnt[s[5]] == 1 &&
                            is_aliph_c(&c, s[6]) && c.rcnt[s[6]] == 1) {
                            int b12 = find_bond(mol, s[1], s[2]);
                            int b23 = find_bond(mol, s[2], s[3]);
                            int b34 = find_bond(mol, s[3], s[4]);
                            int b45 = find_bond(mol, s[4], s[5]);
                            int b56 = find_bond(mol, s[5], s[6]);
                            int b60 = find_bond(mol, s[6], s[0]);
                            if (b12 >= 0 && is_single(&mol->bonds[b12]) &&
                                b23 >= 0 && is_single(&mol->bonds[b23]) &&
                                b34 >= 0 && is_single(&mol->bonds[b34]) &&
                                b45 >= 0 && is_single(&mol->bonds[b45]) &&
                                b56 >= 0 && is_double(&mol->bonds[b56]) &&
                                b60 >= 0 && is_single(&mol->bonds[b60])) {
                                /* Verify fused benzene ring has 4 [c&R1] atoms */
                                for (int r2 = 0; r2 < mol->num_rings; r2++) {
                                    const ring_t* br = &mol->rings[r2];
                                    if (br->size != 6 || !br->aromatic) continue;
                                    bool has0 = false, has1 = false;
                                    int r1c = 0;
                                    for (int q = 0; q < 6; q++) {
                                        int qa = br->atoms[q];
                                        if (qa == s[0]) has0 = true;
                                        else if (qa == s[1]) has1 = true;
                                        else if (is_arom_c(&c, qa) && c.rcnt[qa] == 1) r1c++;
                                    }
                                    if (has0 && has1 && r1c == 4) {
                                        cnt[RKF_fr_benzodiazepine]++;
                                        break;
                                    }
                                }
                            }
                        }
                    }
                    break;
                }
            }
        }
    }

    /* Benzene-ring-based substituent descriptors:
     * fr_nitro_arom, fr_nitro_arom_nonortho, fr_phenol_noOrthoHbond, fr_para_hydroxylation */
    for (int i = 0; i < n; i++) {
        if (!c.in_benzene[i]) continue;
        /* Check each benzene ring containing atom i for exact ring-positional predicates */
        bool is_nitro_c = atom_has_nitro(mol, &c, i);
        bool is_phenol_c = false;
        const atom_t* ai = &mol->atoms[i];
        for (int k = 0; k < ai->num_neighbors; k++) {
            int nb = ai->neighbors[k];
            const bond_t* b = &mol->bonds[ai->neighbor_bonds[k]];
            if (is_single(b) && is_aliph_o(&c, nb) && c.xdeg[nb] == 2 && c.hcnt[nb] == 1) {
                is_phenol_c = true;
                cnt[RKF_fr_phenol]++;
            }
        }
        if (is_nitro_c) {
            cnt[RKF_fr_nitro_arom]++;
            /* fr_nitro_arom_nonortho: !$(cc-!:*) */
            bool has_ortho = false;
            for (int k = 0; k < ai->num_neighbors; k++) {
                int nb = ai->neighbors[k];
                if (is_arom_c(&c, nb) && is_arom_bond(&mol->bonds[ai->neighbor_bonds[k]]) &&
                    has_non_arom_subst(mol, nb)) {
                    has_ortho = true;
                    break;
                }
            }
            if (!has_ortho) cnt[RKF_fr_nitro_arom_nonortho]++;
        }
        if (is_phenol_c) {
            /* fr_phenol_noOrthoHbond: !$(cc-!:[CH2]-[OX2H]);!$(cc-!:C(=O)[O;H1,-]);!$(cc-!:C(=O)-[NH2]) */
            bool has_ortho_hb = false;
            for (int k = 0; k < ai->num_neighbors; k++) {
                int nb = ai->neighbors[k];
                if (is_arom_c(&c, nb) && is_arom_bond(&mol->bonds[ai->neighbor_bonds[k]]) &&
                    ortho_hbond_subst(mol, &c, nb)) {
                    has_ortho_hb = true;
                    break;
                }
            }
            if (!has_ortho_hb) cnt[RKF_fr_phenol_noOrthoHbond]++;
        }
    }

    /* fr_para_hydroxylation: unsubstituted [cH] para to O, NX3, or NH-C=O on a benzene ring */
    for (int r = 0; r < mol->num_rings; r++) {
        const ring_t* ring = &mol->rings[r];
        if (ring->size != 6 || !ring->aromatic) continue;
        bool all_c = true;
        for (int k = 0; k < 6; k++) {
            if (!is_arom_c(&c, ring->atoms[k])) { all_c = false; break; }
        }
        if (!all_c) continue;
        for (int k = 0; k < 6; k++) {
            int p_atom = ring->atoms[k];
            int o1 = ring->atoms[(k + 1) % 6];
            int o2 = ring->atoms[(k + 5) % 6];
            int para = ring->atoms[(k + 3) % 6];
            /* [cH]1[cH]cc(c[cH]1) -> p_atom, o1, o2 all have hcnt >= 1 */
            if (c.hcnt[p_atom] < 1 || c.hcnt[o1] < 1 || c.hcnt[o2] < 1) continue;
            const atom_t* ap = &mol->atoms[para];
            bool activates = false;
            for (int j = 0; j < ap->num_neighbors; j++) {
                int s = ap->neighbors[j];
                if (c.elem[s] == ELEM_H) continue;
                /* Must be exocyclic substituent on para carbon */
                bool in_this_ring = false;
                for (int q = 0; q < 6; q++) if (ring->atoms[q] == s) { in_this_ring = true; break; }
                if (in_this_ring) continue;
                const bond_t* bs = &mol->bonds[ap->neighbor_bonds[j]];
                if (c.elem[s] == ELEM_O) {
                    /* [#8,$([#8]~[H,c,C])] -> any O attached to para */
                    activates = true;
                } else if (c.elem[s] == ELEM_N) {
                    /* [#7X3], [#7](~[H,c,C])~[H,c,C], or -!:[NX3H] / -!:NC(=O)[H,c,C] */
                    if (c.xdeg[s] == 3) {
                        activates = true;
                    } else {
                        int hc_nb = c.hcnt[s];
                        const atom_t* as = &mol->atoms[s];
                        for (int m = 0; m < as->num_neighbors; m++) {
                            int y = as->neighbors[m];
                            if (c.elem[y] == ELEM_C) hc_nb++;
                        }
                        if (hc_nb >= 2) activates = true;
                        else if (is_single(bs) && is_aliph_n(&c, s)) {
                            for (int m = 0; m < as->num_neighbors; m++) {
                                int y = as->neighbors[m];
                                if (y == para) continue;
                                if (is_aliph_c(&c, y) && c.has_double_o[y]) { activates = true; break; }
                            }
                        }
                    }
                }
                if (activates) break;
            }
            if (activates) cnt[RKF_fr_para_hydroxylation]++;
        }
    }

    /* 3. Bond-centered and atom-centered multi-atom patterns */

    /* Bond-level symmetric / directed patterns */
    for (int b_idx = 0; b_idx < mol->num_bonds; b_idx++) {
        const bond_t* b = &mol->bonds[b_idx];
        int u = b->atom1, w = b->atom2;
        if (c.elem[u] == ELEM_H || c.elem[w] == ELEM_H) continue;

        /* fr_bicyclic: [R2][R2] (any bond between two atoms each in exactly 2 rings) */
        if (c.rcnt[u] == 2 && c.rcnt[w] == 2) cnt[RKF_fr_bicyclic]++;

        /* fr_hdrzine: [NX3]-[NX3] */
        if (is_single(b) && is_aliph_n(&c, u) && c.xdeg[u] == 3 &&
            is_aliph_n(&c, w) && c.xdeg[w] == 3) {
            cnt[RKF_fr_hdrzine]++;
        }

        /* fr_azo: [#6]-N=N-[#6] (counted per N=N double bond) */
        if (is_double(b) && is_aliph_n(&c, u) && is_aliph_n(&c, w)) {
            int cu = 0, cw = 0;
            const atom_t* au = &mol->atoms[u];
            const atom_t* aw = &mol->atoms[w];
            for (int k = 0; k < au->num_neighbors; k++)
                if (au->neighbors[k] != w && c.elem[au->neighbors[k]] == ELEM_C &&
                    is_single(&mol->bonds[au->neighbor_bonds[k]])) cu++;
            for (int k = 0; k < aw->num_neighbors; k++)
                if (aw->neighbors[k] != u && c.elem[aw->neighbors[k]] == ELEM_C &&
                    is_single(&mol->bonds[aw->neighbor_bonds[k]])) cw++;
            cnt[RKF_fr_azo] += (int64_t)cu * (int64_t)cw;
        }

        /* fr_diazo: [N+]#N */
        if (is_triple(b) && is_aliph_n(&c, u) && is_aliph_n(&c, w)) {
            if (c.chg[u] == 1 || c.chg[w] == 1) cnt[RKF_fr_diazo]++;
        }

        /* fr_nitrile: [NX1]#[CX2] */
        if (is_triple(b)) {
            if ((is_aliph_n(&c, u) && c.xdeg[u] == 1 && is_aliph_c(&c, w) && c.xdeg[w] == 2) ||
                (is_aliph_n(&c, w) && c.xdeg[w] == 1 && is_aliph_c(&c, u) && c.xdeg[u] == 2))
                cnt[RKF_fr_nitrile]++;
        }

        /* fr_term_acetylene: C#[CH] (uniquified pair count) */
        if (is_triple(b) && is_aliph_c(&c, u) && is_aliph_c(&c, w)) {
            if (c.hcnt[u] == 1 || c.hcnt[w] == 1) cnt[RKF_fr_term_acetylene]++;
        }

        /* fr_C_O: [CX3]=[OX1], fr_C_O_noCOO: [C!$(C-[OH])]=O */
        if (is_double(b)) {
            int ci = -1, oi = -1;
            if (is_aliph_c(&c, u) && is_aliph_o(&c, w)) { ci = u; oi = w; }
            else if (is_aliph_c(&c, w) && is_aliph_o(&c, u)) { ci = w; oi = u; }
            if (ci >= 0) {
                if (c.xdeg[ci] == 3 && c.xdeg[oi] == 1) cnt[RKF_fr_C_O]++;
                if (!c.has_single_oh[ci]) cnt[RKF_fr_C_O_noCOO]++;
            }
            /* fr_C_S: C=[SX1] */
            if ((is_aliph_c(&c, u) && is_aliph_s(&c, w) && c.xdeg[w] == 1) ||
                (is_aliph_c(&c, w) && is_aliph_s(&c, u) && c.xdeg[u] == 1))
                cnt[RKF_fr_C_S]++;
            /* fr_nitroso: [N!$(N-O)]=O */
            int ni = -1;
            if (is_aliph_n(&c, u) && is_aliph_o(&c, w)) ni = u;
            else if (is_aliph_n(&c, w) && is_aliph_o(&c, u)) ni = w;
            if (ni >= 0) {
                bool has_so = false;
                const atom_t* an = &mol->atoms[ni];
                for (int k = 0; k < an->num_neighbors; k++) {
                    if (is_aliph_o(&c, an->neighbors[k]) && is_single(&mol->bonds[an->neighbor_bonds[k]]))
                        has_so = true;
                }
                if (!has_so) cnt[RKF_fr_nitroso]++;
            }
        }

        /* fr_Ar_OH: c[OH1] */
        if (is_single(b)) {
            if ((is_arom_c(&c, u) && is_aliph_o(&c, w) && c.hcnt[w] == 1) ||
                (is_arom_c(&c, w) && is_aliph_o(&c, u) && c.hcnt[u] == 1))
                cnt[RKF_fr_Ar_OH]++;
            /* fr_Al_OH: [C!$(C=O)]-[OH] */
            int ci = -1;
            if (is_aliph_c(&c, u) && is_aliph_o(&c, w) && c.hcnt[w] >= 1) ci = u;
            else if (is_aliph_c(&c, w) && is_aliph_o(&c, u) && c.hcnt[u] >= 1) ci = w;
            if (ci >= 0 && !c.has_double_o[ci]) cnt[RKF_fr_Al_OH]++;
            /* fr_alkyl_halide: [CX4]-[Cl,Br,I,F] */
            int cx = -1, hx = -1;
            if (is_aliph_c(&c, u) && c.xdeg[u] == 4) { cx = u; hx = w; }
            else if (is_aliph_c(&c, w) && c.xdeg[w] == 4) { cx = w; hx = u; }
            if (cx >= 0 && (c.elem[hx] == ELEM_F || c.elem[hx] == ELEM_Cl ||
                            c.elem[hx] == ELEM_Br || c.elem[hx] == ELEM_I))
                cnt[RKF_fr_alkyl_halide]++;
            /* fr_aniline: c-[NX3;!$(N=*)] */
            int ac = -1, an = -1;
            if (is_arom_c(&c, u) && is_aliph_n(&c, w) && c.xdeg[w] == 3) { ac = u; an = w; }
            else if (is_arom_c(&c, w) && is_aliph_n(&c, u) && c.xdeg[u] == 3) { ac = w; an = u; }
            if (ac >= 0) {
                bool has_dbl = false;
                const atom_t* nn = &mol->atoms[an];
                for (int k = 0; k < nn->num_neighbors; k++)
                    if (is_double(&mol->bonds[nn->neighbor_bonds[k]])) has_dbl = true;
                if (!has_dbl) cnt[RKF_fr_aniline]++;
            }
        }

        /* fr_unbrch_alkane: [CR0;D2,D1][CR0;D2][CR0;D2][CR0;D2,D1] (4-chain centered on middle bond u-w) */
        if (is_single(b) && is_aliph_c(&c, u) && c.rcnt[u] == 0 && c.hdeg[u] == 2 &&
            is_aliph_c(&c, w) && c.rcnt[w] == 0 && c.hdeg[w] == 2) {
            int eu = -1, ew = -1;
            const atom_t* au = &mol->atoms[u];
            const atom_t* aw = &mol->atoms[w];
            for (int k = 0; k < au->num_neighbors; k++) {
                int nb = au->neighbors[k];
                if (nb != w && c.elem[nb] != ELEM_H && is_single(&mol->bonds[au->neighbor_bonds[k]])) eu = nb;
            }
            for (int k = 0; k < aw->num_neighbors; k++) {
                int nb = aw->neighbors[k];
                if (nb != u && c.elem[nb] != ELEM_H && is_single(&mol->bonds[aw->neighbor_bonds[k]])) ew = nb;
            }
            if (eu >= 0 && ew >= 0 && eu != ew &&
                is_aliph_c(&c, eu) && c.rcnt[eu] == 0 && (c.hdeg[eu] == 1 || c.hdeg[eu] == 2) &&
                is_aliph_c(&c, ew) && c.rcnt[ew] == 0 && (c.hdeg[ew] == 1 || c.hdeg[ew] == 2)) {
                cnt[RKF_fr_unbrch_alkane]++;
            }
        }
    }

    /* Atom-centered patterns */
    for (int i = 0; i < n; i++) {
        const atom_t* a = &mol->atoms[i];
        uint8_t e = c.elem[i];
        if (e == ELEM_H) continue;

        /* --- CARBON-centered patterns --- */
        if (e == ELEM_C && !c.arom[i]) {
            /* fr_Al_OH_noTert: [$(C-[OX2H]);!$([CX3](-[OX2H])=[OX1]);!$([CD4]-[OX2H])] */
            if (c.hdeg[i] != 4) {
                bool has_ox2h = false;
                for (int k = 0; k < a->num_neighbors; k++) {
                    int nb = a->neighbors[k];
                    if (is_single(&mol->bonds[a->neighbor_bonds[k]]) &&
                        is_aliph_o(&c, nb) && c.xdeg[nb] == 2 && c.hcnt[nb] == 1) {
                        has_ox2h = true;
                        break;
                    }
                }
                if (has_ox2h && !(c.xdeg[i] == 3 && c.has_double_o[i])) {
                    cnt[RKF_fr_Al_OH_noTert]++;
                }
            }

            /* Carbonyl-centered patterns */
            int oxo_cnt = 0;
            for (int k = 0; k < a->num_neighbors; k++) {
                int nb = a->neighbors[k];
                if (is_double(&mol->bonds[a->neighbor_bonds[k]]) && is_aliph_o(&c, nb)) oxo_cnt++;
            }
            if (oxo_cnt > 0) {
                int aliph_c_nb = 0, arom_c_nb = 0, any_c_nb = 0;
                int acid_o_nb = 0, coo2_o_nb = 0, ester_o_nb = 0;
                int aliph_n_nb = 0, pri_n_nb = 0;
                bool has_het_alpha_or_dienone = false;
                int nb_c_list[MAX_NEIGHBORS];
                int n_c_list = 0;

                for (int k = 0; k < a->num_neighbors; k++) {
                    const bond_t* b = &mol->bonds[a->neighbor_bonds[k]];
                    int nb = a->neighbors[k];
                    if (!is_single(b)) continue;
                    if (c.elem[nb] == ELEM_C) {
                        any_c_nb++;
                        nb_c_list[n_c_list++] = nb;
                        if (c.arom[nb]) arom_c_nb++; else aliph_c_nb++;
                    }
                    if (is_acid_o_h1_or_neg(&c, nb)) acid_o_nb++;
                    if (is_coo2_o(&c, nb)) coo2_o_nb++;
                    if (is_aliph_o(&c, nb) && c.xdeg[nb] == 2 && c.hcnt[nb] == 0) {
                        /* Check if O is bonded to another [#6] */
                        const atom_t* ao = &mol->atoms[nb];
                        for (int j = 0; j < ao->num_neighbors; j++) {
                            int y = ao->neighbors[j];
                            if (y != i && c.elem[y] == ELEM_C && is_single(&mol->bonds[ao->neighbor_bonds[j]])) {
                                ester_o_nb++;
                                /* fr_lactone: [C&R1](=O)[O&R1][C&R1] */
                                if (c.rcnt[i] == 1 && c.rcnt[nb] == 1 && c.rcnt[y] == 1 && !c.arom[y]) {
                                    cnt[RKF_fr_lactone]++;
                                }
                                break;
                            }
                        }
                    }
                    if (is_aliph_n(&c, nb)) {
                        aliph_n_nb++;
                        if (c.hcnt[nb] == 2) pri_n_nb++;
                    }
                }

                /* fr_aldehyde: [CX3H1](=O)[#6] */
                if (c.xdeg[i] == 3 && c.hcnt[i] == 1 && any_c_nb >= 1)
                    cnt[RKF_fr_aldehyde] += (int64_t)oxo_cnt * any_c_nb;
                /* fr_ketone: [#6][CX3](=O)[#6] */
                if (c.xdeg[i] == 3 && any_c_nb >= 2)
                    cnt[RKF_fr_ketone] += (int64_t)oxo_cnt * (any_c_nb * (any_c_nb - 1) / 2);
                /* fr_ketone_Topliss: [$([CX3](=[OX1])(C)([c,C]));!$([CX3](=[OX1])([CH1]=C)[c,C])] */
                if (c.xdeg[i] == 3 && aliph_c_nb >= 1 && any_c_nb >= 2) {
                    /* Check OX1 and !$([CH1]=C) */
                    bool has_ox1 = false;
                    for (int k = 0; k < a->num_neighbors; k++) {
                        int nb = a->neighbors[k];
                        if (is_double(&mol->bonds[a->neighbor_bonds[k]]) &&
                            is_aliph_o(&c, nb) && c.xdeg[nb] == 1) has_ox1 = true;
                    }
                    if (has_ox1) {
                        for (int q = 0; q < n_c_list; q++) {
                            int ca = nb_c_list[q];
                            if (!c.arom[ca] && c.hcnt[ca] == 1) {
                                const atom_t* aca = &mol->atoms[ca];
                                for (int m = 0; m < aca->num_neighbors; m++) {
                                    if (is_double(&mol->bonds[aca->neighbor_bonds[m]]) &&
                                        is_aliph_c(&c, aca->neighbors[m])) {
                                        has_het_alpha_or_dienone = true;
                                        break;
                                    }
                                }
                            }
                        }
                        if (!has_het_alpha_or_dienone) cnt[RKF_fr_ketone_Topliss]++;
                    }
                }
                /* fr_ester: [#6][CX3](=O)[OX2H0][#6] */
                if (c.xdeg[i] == 3 && any_c_nb >= 1 && ester_o_nb >= 1)
                    cnt[RKF_fr_ester] += (int64_t)oxo_cnt * any_c_nb * ester_o_nb;
                /* fr_COO, fr_Al_COO, fr_Ar_COO, fr_COO2 */
                if (acid_o_nb >= 1) {
                    cnt[RKF_fr_COO]    += (int64_t)oxo_cnt * any_c_nb * acid_o_nb;
                    cnt[RKF_fr_Al_COO] += (int64_t)oxo_cnt * aliph_c_nb * acid_o_nb;
                    cnt[RKF_fr_Ar_COO] += (int64_t)oxo_cnt * arom_c_nb * acid_o_nb;
                }
                if (c.xdeg[i] == 3 && coo2_o_nb >= 1)
                    cnt[RKF_fr_COO2] += (int64_t)oxo_cnt * coo2_o_nb;
                /* fr_amide: C(=O)-N */
                cnt[RKF_fr_amide] += (int64_t)oxo_cnt * aliph_n_nb;
                /* fr_priamide: C(=O)-[NH2] */
                cnt[RKF_fr_priamide] += (int64_t)oxo_cnt * pri_n_nb;
                /* fr_urea: C(=O)(-N)-N */
                if (aliph_n_nb >= 2)
                    cnt[RKF_fr_urea] += (int64_t)oxo_cnt * (aliph_n_nb * (aliph_n_nb - 1) / 2);

                /* fr_alkyl_carbamate: C[NH1]C(=O)OC */
                for (int k = 0; k < a->num_neighbors; k++) {
                    int n1 = a->neighbors[k];
                    if (!is_single(&mol->bonds[a->neighbor_bonds[k]]) ||
                        !is_aliph_n(&c, n1) || c.hcnt[n1] != 1) continue;
                    int cn = 0;
                    const atom_t* an1 = &mol->atoms[n1];
                    for (int j = 0; j < an1->num_neighbors; j++) {
                        int y = an1->neighbors[j];
                        if (y != i && is_aliph_c(&c, y) && is_single(&mol->bonds[an1->neighbor_bonds[j]])) cn++;
                    }
                    if (!cn) continue;
                    for (int m = 0; m < a->num_neighbors; m++) {
                        int o1 = a->neighbors[m];
                        if (!is_single(&mol->bonds[a->neighbor_bonds[m]]) || !is_aliph_o(&c, o1)) continue;
                        const atom_t* ao1 = &mol->atoms[o1];
                        for (int j = 0; j < ao1->num_neighbors; j++) {
                            int y = ao1->neighbors[j];
                            if (y != i && is_aliph_c(&c, y) && is_single(&mol->bonds[ao1->neighbor_bonds[j]]))
                                cnt[RKF_fr_alkyl_carbamate] += cn;
                        }
                    }
                }
            }

            /* Imine/oxime/hydrazone/amidine/guanido/isocyan/isothiocyan/thiocyan on C */
            int dbl_n = 0, sgl_n = 0, sgl_non_n = 0, dbl_o = oxo_cnt, dbl_s = 0;
            for (int k = 0; k < a->num_neighbors; k++) {
                const bond_t* b = &mol->bonds[a->neighbor_bonds[k]];
                int nb = a->neighbors[k];
                if (c.elem[nb] == ELEM_H) continue;
                if (is_double(b)) {
                    if (is_aliph_n(&c, nb)) {
                        dbl_n++;
                        /* fr_oxime: [CX3]=[NX2]-[OX2] */
                        if (c.xdeg[i] == 3 && c.xdeg[nb] == 2) {
                            const atom_t* an = &mol->atoms[nb];
                            for (int j = 0; j < an->num_neighbors; j++) {
                                int y = an->neighbors[j];
                                if (y != i && is_aliph_o(&c, y) && c.xdeg[y] == 2 &&
                                    is_single(&mol->bonds[an->neighbor_bonds[j]]))
                                    cnt[RKF_fr_oxime]++;
                            }
                        }
                        /* fr_hdrzone: C=N-[NX3] */
                        {
                            const atom_t* an = &mol->atoms[nb];
                            for (int j = 0; j < an->num_neighbors; j++) {
                                int y = an->neighbors[j];
                                if (y != i && is_aliph_n(&c, y) && c.xdeg[y] == 3 &&
                                    is_single(&mol->bonds[an->neighbor_bonds[j]]))
                                    cnt[RKF_fr_hdrzone]++;
                            }
                        }
                        /* fr_Imine: [Nv3](=C)-[#6] */
                        if (c.val[nb] == 3) {
                            const atom_t* an = &mol->atoms[nb];
                            for (int j = 0; j < an->num_neighbors; j++) {
                                int y = an->neighbors[j];
                                if (y != i && c.elem[y] == ELEM_C &&
                                    is_single(&mol->bonds[an->neighbor_bonds[j]]))
                                    cnt[RKF_fr_Imine]++;
                            }
                        }
                    } else if (is_aliph_s(&c, nb)) {
                        dbl_s++;
                    }
                } else if (is_single(b)) {
                    if (is_aliph_n(&c, nb)) sgl_n++;
                    else if (c.elem[nb] != ELEM_N) sgl_non_n++;
                }
            }
            /* fr_amidine: C(=N)(-N)-[!#7] */
            if (dbl_n >= 1 && sgl_n >= 1 && sgl_non_n >= 1)
                cnt[RKF_fr_amidine] += (int64_t)dbl_n * sgl_n * sgl_non_n;
            /* fr_guanido: C(=N)(N)N */
            if (dbl_n >= 1 && sgl_n >= 2)
                cnt[RKF_fr_guanido] += (int64_t)dbl_n * (sgl_n * (sgl_n - 1) / 2);
            /* fr_isocyan: N=C=O, fr_isothiocyan: N=C=S */
            if (dbl_n >= 1 && dbl_o >= 1) cnt[RKF_fr_isocyan] += (int64_t)dbl_n * dbl_o;
            if (dbl_n >= 1 && dbl_s >= 1) cnt[RKF_fr_isothiocyan] += (int64_t)dbl_n * dbl_s;
            /* fr_thiocyan: S-C#N */
            {
                int s_nb = 0, tn_nb = 0;
                for (int k = 0; k < a->num_neighbors; k++) {
                    const bond_t* b = &mol->bonds[a->neighbor_bonds[k]];
                    int nb = a->neighbors[k];
                    if (is_single(b) && is_aliph_s(&c, nb)) s_nb++;
                    if (is_triple(b) && is_aliph_n(&c, nb)) tn_nb++;
                }
                if (s_nb && tn_nb) cnt[RKF_fr_thiocyan] += (int64_t)s_nb * tn_nb;
            }

            /* fr_allylic_oxid: [$(C=C-C);!$(C=C-C-[N,O,S]);!$(C=C-C-C-[N,O])]
             * Atom i is the first C of C=C-C (match is single-atom recursive SMARTS on i). */
            {
                bool match_allyl = false;
                bool excl = false;
                for (int k = 0; k < a->num_neighbors; k++) {
                    if (!is_double(&mol->bonds[a->neighbor_bonds[k]])) continue;
                    int c2 = a->neighbors[k];
                    if (!is_aliph_c(&c, c2)) continue;
                    const atom_t* ac2 = &mol->atoms[c2];
                    for (int j = 0; j < ac2->num_neighbors; j++) {
                        int c3 = ac2->neighbors[j];
                        if (c3 == i || !is_single(&mol->bonds[ac2->neighbor_bonds[j]]) || !is_aliph_c(&c, c3))
                            continue;
                        match_allyl = true;
                        const atom_t* ac3 = &mol->atoms[c3];
                        for (int m = 0; m < ac3->num_neighbors; m++) {
                            int y = ac3->neighbors[m];
                            if (y == c2 || !is_single(&mol->bonds[ac3->neighbor_bonds[m]])) continue;
                            if (is_aliph_n(&c, y) || is_aliph_o(&c, y) || is_aliph_s(&c, y)) excl = true;
                            if (is_aliph_c(&c, y)) {
                                const atom_t* ay = &mol->atoms[y];
                                for (int q = 0; q < ay->num_neighbors; q++) {
                                    int z = ay->neighbors[q];
                                    if (z != c3 && is_single(&mol->bonds[ay->neighbor_bonds[q]]) &&
                                        (is_aliph_n(&c, z) || is_aliph_o(&c, z)))
                                        excl = true;
                                }
                            }
                        }
                    }
                }
                if (match_allyl && !excl) cnt[RKF_fr_allylic_oxid]++;
            }
        }

        /* --- AROMATIC atom-centered patterns (fr_aryl_methyl, fr_ArN) --- */
        if (c.arom[i]) {
            /* fr_aryl_methyl: [$(a-[CH3]),$(a-[CH2]-[CH3]),$(a-[CH2]-[CH2]~[!N;!O]);!$(a(:a!:*):a!:*)] */
            bool has_ar_me = false;
            for (int k = 0; k < a->num_neighbors; k++) {
                if (!is_single(&mol->bonds[a->neighbor_bonds[k]])) continue;
                int x = a->neighbors[k];
                if (!is_aliph_c(&c, x)) continue;
                if (c.hcnt[x] == 3) { has_ar_me = true; break; }
                if (c.hcnt[x] == 2) {
                    const atom_t* ax = &mol->atoms[x];
                    for (int j = 0; j < ax->num_neighbors; j++) {
                        int y = ax->neighbors[j];
                        if (y == i || !is_single(&mol->bonds[ax->neighbor_bonds[j]]) || !is_aliph_c(&c, y))
                            continue;
                        if (c.hcnt[y] == 3) { has_ar_me = true; break; }
                        if (c.hcnt[y] == 2) {
                            const atom_t* ay = &mol->atoms[y];
                            for (int m = 0; m < ay->num_neighbors; m++) {
                                int z = ay->neighbors[m];
                                if (z == x || c.elem[z] == ELEM_H) continue;
                                if (!is_aliph_n(&c, z) && !is_aliph_o(&c, z)) { has_ar_me = true; break; }
                            }
                        }
                    }
                }
                if (has_ar_me) break;
            }
            if (has_ar_me) {
                /* Check !$(a(:a!:*):a!:*) -> not flanked by two substituted aromatic neighbors */
                int ortho_subst = 0;
                for (int k = 0; k < a->num_neighbors; k++) {
                    int nb = a->neighbors[k];
                    if (c.arom[nb] && is_arom_bond(&mol->bonds[a->neighbor_bonds[k]]) &&
                        has_non_arom_subst(mol, nb)) {
                        ortho_subst++;
                    }
                }
                if (ortho_subst < 2) cnt[RKF_fr_aryl_methyl]++;
            }

            /* fr_ArN: [$(a-[NX3H2]),$(a-[NH1][NH2]),$(a-C(=[OX1])[NH1][NH2]),$(a-C(=[NH])[NH2])] */
            bool has_arn = false;
            for (int k = 0; k < a->num_neighbors; k++) {
                if (!is_single(&mol->bonds[a->neighbor_bonds[k]])) continue;
                int x = a->neighbors[k];
                if (is_aliph_n(&c, x)) {
                    if (c.xdeg[x] == 3 && c.hcnt[x] == 2) { has_arn = true; break; }
                    if (c.hcnt[x] == 1) {
                        const atom_t* ax = &mol->atoms[x];
                        for (int j = 0; j < ax->num_neighbors; j++) {
                            int y = ax->neighbors[j];
                            if (y != i && is_aliph_n(&c, y) && c.hcnt[y] == 2 &&
                                is_single(&mol->bonds[ax->neighbor_bonds[j]])) { has_arn = true; break; }
                        }
                    }
                } else if (is_aliph_c(&c, x)) {
                    const atom_t* ax = &mol->atoms[x];
                    bool has_ox1 = false, has_dnh = false;
                    bool has_nh_nh2 = false, has_nh2 = false;
                    for (int j = 0; j < ax->num_neighbors; j++) {
                        int y = ax->neighbors[j];
                        if (y == i) continue;
                        const bond_t* bx = &mol->bonds[ax->neighbor_bonds[j]];
                        if (is_double(bx) && is_aliph_o(&c, y) && c.xdeg[y] == 1) has_ox1 = true;
                        if (is_double(bx) && is_aliph_n(&c, y) && c.hcnt[y] == 1) has_dnh = true;
                        if (is_single(bx) && is_aliph_n(&c, y)) {
                            if (c.hcnt[y] == 2) has_nh2 = true;
                            if (c.hcnt[y] == 1) {
                                const atom_t* ay = &mol->atoms[y];
                                for (int m = 0; m < ay->num_neighbors; m++) {
                                    int z = ay->neighbors[m];
                                    if (z != x && is_aliph_n(&c, z) && c.hcnt[z] == 2 &&
                                        is_single(&mol->bonds[ay->neighbor_bonds[m]]))
                                        has_nh_nh2 = true;
                                }
                            }
                        }
                    }
                    if ((has_ox1 && has_nh_nh2) || (has_dnh && has_nh2)) { has_arn = true; break; }
                }
                if (has_arn) break;
            }
            if (has_arn) cnt[RKF_fr_ArN]++;
        }

        /* --- OXYGEN-centered patterns --- */
        if (e == ELEM_O && !c.arom[i]) {
            /* fr_ether: [OD2]([#6])[#6] */
            if (c.hdeg[i] == 2) {
                int c_nb = 0;
                for (int k = 0; k < a->num_neighbors; k++) {
                    if (c.elem[a->neighbors[k]] == ELEM_C && is_single(&mol->bonds[a->neighbor_bonds[k]]))
                        c_nb++;
                }
                if (c_nb == 2) cnt[RKF_fr_ether]++;
            }
            /* fr_methoxy: [OX2](-[#6])-[CH3] */
            if (c.xdeg[i] == 2) {
                int me = 0, any_c = 0;
                for (int k = 0; k < a->num_neighbors; k++) {
                    int nb = a->neighbors[k];
                    if (c.elem[nb] == ELEM_C && is_single(&mol->bonds[a->neighbor_bonds[k]])) {
                        any_c++;
                        if (!c.arom[nb] && c.hcnt[nb] == 3) me++;
                    }
                }
                if (me >= 1 && any_c >= 2) cnt[RKF_fr_methoxy]++;
            }
            /* fr_HOCCN: [$([OX2H1][CX4][CX4H2][NX3&R1]),$([OH1][CX4][CX4H2][NX3][CX4](C)(C)C)] */
            if (c.hcnt[i] == 1 && c.xdeg[i] == 2) {
                bool hoccn = false;
                for (int k = 0; k < a->num_neighbors; k++) {
                    int c1 = a->neighbors[k];
                    if (!is_single(&mol->bonds[a->neighbor_bonds[k]]) ||
                        !is_aliph_c(&c, c1) || c.xdeg[c1] != 4) continue;
                    const atom_t* ac1 = &mol->atoms[c1];
                    for (int j = 0; j < ac1->num_neighbors; j++) {
                        int c2 = ac1->neighbors[j];
                        if (c2 == i || !is_single(&mol->bonds[ac1->neighbor_bonds[j]]) ||
                            !is_aliph_c(&c, c2) || c.xdeg[c2] != 4 || c.hcnt[c2] != 2) continue;
                        const atom_t* ac2 = &mol->atoms[c2];
                        for (int m = 0; m < ac2->num_neighbors; m++) {
                            int nn = ac2->neighbors[m];
                            if (nn == c1 || !is_single(&mol->bonds[ac2->neighbor_bonds[m]]) ||
                                !is_aliph_n(&c, nn) || c.xdeg[nn] != 3) continue;
                            if (c.rcnt[nn] == 1) { hoccn = true; break; }
                            const atom_t* ann = &mol->atoms[nn];
                            for (int q = 0; q < ann->num_neighbors; q++) {
                                int ct = ann->neighbors[q];
                                if (ct == c2 || !is_single(&mol->bonds[ann->neighbor_bonds[q]]) ||
                                    !is_aliph_c(&c, ct) || c.xdeg[ct] != 4) continue;
                                int c_cnt = 0;
                                const atom_t* act = &mol->atoms[ct];
                                for (int p = 0; p < act->num_neighbors; p++) {
                                    int cc = act->neighbors[p];
                                    if (cc != nn && is_aliph_c(&c, cc) &&
                                        is_single(&mol->bonds[act->neighbor_bonds[p]])) c_cnt++;
                                }
                                if (c_cnt >= 3) { hoccn = true; break; }
                            }
                        }
                        if (hoccn) break;
                    }
                    if (hoccn) break;
                }
                if (hoccn) cnt[RKF_fr_HOCCN]++;
            }
        }

        /* --- NITROGEN-centered patterns --- */
        if (e == ELEM_N && !c.arom[i]) {
            /* fr_quatN: [$([NX4+]),$([NX4]=*)] */
            if (c.xdeg[i] == 4) {
                bool has_dbl = false;
                for (int k = 0; k < a->num_neighbors; k++)
                    if (is_double(&mol->bonds[a->neighbor_bonds[k]])) has_dbl = true;
                if (c.chg[i] == 1 || has_dbl) cnt[RKF_fr_quatN]++;
            }
            /* fr_nitro: [$([NX3](=O)=O),$([NX3+](=O)[O-])][!#8] */
            if (c.is_nitro_n[i]) {
                for (int k = 0; k < a->num_neighbors; k++) {
                    int nb = a->neighbors[k];
                    if (c.elem[nb] != ELEM_H && c.elem[nb] != ELEM_O &&
                        is_single(&mol->bonds[a->neighbor_bonds[k]]))
                        cnt[RKF_fr_nitro]++;
                }
            }
            /* fr_N_O: [N!$(N=O)](-O)-C */
            if (!c.has_double_o[i]) {
                int so = 0, sc = 0;
                for (int k = 0; k < a->num_neighbors; k++) {
                    if (!is_single(&mol->bonds[a->neighbor_bonds[k]])) continue;
                    int nb = a->neighbors[k];
                    if (is_aliph_o(&c, nb)) so++;
                    if (is_aliph_c(&c, nb)) sc++;
                }
                cnt[RKF_fr_N_O] += (int64_t)so * sc;
            }
            /* fr_imide: N(-C(=O))-C=O */
            {
                int acyl = 0;
                for (int k = 0; k < a->num_neighbors; k++) {
                    int nb = a->neighbors[k];
                    if (is_single(&mol->bonds[a->neighbor_bonds[k]]) &&
                        is_aliph_c(&c, nb) && c.has_double_o[nb]) acyl++;
                }
                if (acyl >= 2) cnt[RKF_fr_imide] += (int64_t)(acyl * (acyl - 1) / 2);
            }
            /* fr_azide: [$(*-[NX2-]-[NX2+]#[NX1]),$(*-[NX2]=[NX2+]=[NX1-])] (match middle N+) */
            if (c.xdeg[i] == 2 && c.chg[i] == 1) {
                bool form1_l = false, form1_r = false;
                bool form2_l = false, form2_r = false;
                for (int k = 0; k < a->num_neighbors; k++) {
                    int nb = a->neighbors[k];
                    const bond_t* b = &mol->bonds[a->neighbor_bonds[k]];
                    if (!is_aliph_n(&c, nb)) continue;
                    if (is_single(b) && c.xdeg[nb] == 2 && c.chg[nb] == -1 && c.hdeg[nb] == 2) form1_l = true;
                    if (is_triple(b) && c.xdeg[nb] == 1 && c.chg[nb] == 0) form1_r = true;
                    if (is_double(b) && c.xdeg[nb] == 2 && c.chg[nb] == 0 && c.hdeg[nb] == 2) form2_l = true;
                    if (is_double(b) && c.xdeg[nb] == 1 && c.chg[nb] == -1) form2_r = true;
                }
                if ((form1_l && form1_r) || (form2_l && form2_r)) cnt[RKF_fr_azide]++;
            }
            /* fr_Ndealkylation1: N(-Me or -Et)-C-[$(C~O),$(C-a),$(C-N),$(C=C)]
             * Requires two DISTINCT single-bonded carbon neighbors on N:
             * (1) Me ([CH3]) or Et ([CH2]-[CH3]), and
             * (2) C bonded to a second aliphatic C that is bonded to O, aromatic a, N, or =C. */
            {
                bool matched_nd1 = false;
                for (int k = 0; k < a->num_neighbors && !matched_nd1; k++) {
                    if (!is_single(&mol->bonds[a->neighbor_bonds[k]])) continue;
                    int x1 = a->neighbors[k];
                    if (!is_aliph_c(&c, x1)) continue;
                    bool is_me_et = (c.hcnt[x1] == 3);
                    if (!is_me_et && c.hcnt[x1] == 2) {
                        const atom_t* ax1 = &mol->atoms[x1];
                        for (int j = 0; j < ax1->num_neighbors; j++) {
                            int y = ax1->neighbors[j];
                            if (y != i && is_aliph_c(&c, y) && c.hcnt[y] == 3 &&
                                is_single(&mol->bonds[ax1->neighbor_bonds[j]])) { is_me_et = true; break; }
                        }
                    }
                    if (!is_me_et) continue;
                    for (int m = 0; m < a->num_neighbors && !matched_nd1; m++) {
                        if (m == k || !is_single(&mol->bonds[a->neighbor_bonds[m]])) continue;
                        int x2 = a->neighbors[m];
                        if (!is_aliph_c(&c, x2)) continue;
                        const atom_t* ax2 = &mol->atoms[x2];
                        for (int j = 0; j < ax2->num_neighbors && !matched_nd1; j++) {
                            int y = ax2->neighbors[j];
                            if (y == i || !is_single(&mol->bonds[ax2->neighbor_bonds[j]])) continue;
                            if (!is_aliph_c(&c, y)) continue;
                            const atom_t* ay = &mol->atoms[y];
                            for (int q = 0; q < ay->num_neighbors; q++) {
                                int z = ay->neighbors[q];
                                if (z == x2 || c.elem[z] == ELEM_H) continue;
                                const bond_t* bz = &mol->bonds[ay->neighbor_bonds[q]];
                                if (is_aliph_o(&c, z) || (is_single(bz) && c.arom[z]) ||
                                    (is_single(bz) && is_aliph_n(&c, z)) ||
                                    (is_double(bz) && is_aliph_c(&c, z))) {
                                    matched_nd1 = true;
                                    break;
                                }
                            }
                        }
                    }
                }
                if (matched_nd1) cnt[RKF_fr_Ndealkylation1]++;
            }
            /* fr_Ndealkylation2: [N&R1]1(-C)CCC..C1 (ring size 4..8, all C except N, single bonds, exocyclic -C) */
            if (c.rcnt[i] == 1) {
                bool has_exo_c = false;
                for (int k = 0; k < a->num_neighbors; k++) {
                    const bond_t* b = &mol->bonds[a->neighbor_bonds[k]];
                    int nb = a->neighbors[k];
                    if (!b->in_ring && is_single(b) && is_aliph_c(&c, nb)) { has_exo_c = true; break; }
                }
                if (has_exo_c) {
                    for (int r = 0; r < mol->num_rings; r++) {
                        const ring_t* ring = &mol->rings[r];
                        if (ring->aromatic || ring->size < 4 || ring->size > 8) continue;
                        bool has_i = false, ok = true;
                        for (int q = 0; q < ring->size; q++) {
                            int ra = ring->atoms[q];
                            if (ra == i) has_i = true;
                            else if (!is_aliph_c(&c, ra)) { ok = false; break; }
                            int bi = find_bond(mol, ra, ring->atoms[(q + 1) % ring->size]);
                            if (bi < 0 || !is_single(&mol->bonds[bi])) { ok = false; break; }
                        }
                        if (has_i && ok) { cnt[RKF_fr_Ndealkylation2]++; break; }
                    }
                }
            }
        }

        /* --- SULFUR-centered patterns --- */
        if (e == ELEM_S && !c.arom[i]) {
            /* fr_sulfide: [SX2](-[#6])-C */
            if (c.xdeg[i] == 2) {
                int aliph_c = 0, any_c = 0;
                for (int k = 0; k < a->num_neighbors; k++) {
                    if (!is_single(&mol->bonds[a->neighbor_bonds[k]])) continue;
                    int nb = a->neighbors[k];
                    if (c.elem[nb] == ELEM_C) {
                        any_c++;
                        if (!c.arom[nb]) aliph_c++;
                    }
                }
                if (aliph_c >= 1 && any_c >= 2) cnt[RKF_fr_sulfide]++;
            }
            /* fr_sulfone, fr_sulfonamd, fr_prisulfonamd */
            int soxo = 0, sc = 0, sn = 0, snh2 = 0;
            for (int k = 0; k < a->num_neighbors; k++) {
                const bond_t* b = &mol->bonds[a->neighbor_bonds[k]];
                int nb = a->neighbors[k];
                if (is_sulf_oxo(&c, b, nb)) soxo++;
                else if (is_single(b)) {
                    if (c.elem[nb] == ELEM_C) sc++;
                    else if (is_aliph_n(&c, nb)) {
                        sn++;
                        if (c.hcnt[nb] == 2) snh2++;
                    }
                }
            }
            if (soxo >= 2) {
                int64_t oxo_pairs = (int64_t)(soxo * (soxo - 1) / 2);
                if (sc >= 2) cnt[RKF_fr_sulfone] += oxo_pairs * (sc * (sc - 1) / 2);
                if (sc >= 1 && sn >= 1) cnt[RKF_fr_sulfonamd] += oxo_pairs * sc * sn;
                if (sc >= 1 && snh2 >= 1) cnt[RKF_fr_prisulfonamd] += oxo_pairs * sc * snh2;
            }
        }

        /* --- PHOSPHORUS-centered patterns --- */
        if (e == ELEM_P && !c.arom[i]) {
            int p_oxo = 0, p_acid_o = 0, p_ester_o = 0;
            for (int k = 0; k < a->num_neighbors; k++) {
                const bond_t* b = &mol->bonds[a->neighbor_bonds[k]];
                int nb = a->neighbors[k];
                if (c.chg[i] == 0 && is_double(b) && is_aliph_o(&c, nb) && c.xdeg[nb] == 1) p_oxo++;
                else if (c.chg[i] == 1 && is_single(b) && is_aliph_o(&c, nb) && c.xdeg[nb] == 1 && c.chg[nb] == -1) p_oxo++;
                else if (is_single(b)) {
                    if (is_phos_acid_o(mol, &c, nb, i)) p_acid_o++;
                    if (is_phos_ester_o(mol, &c, nb, i)) p_ester_o++;
                }
            }
            if (p_oxo >= 1) {
                if (p_acid_o >= 3) cnt[RKF_fr_phos_acid]++;
                if (p_ester_o >= 1 && (p_acid_o + p_ester_o) >= 3) cnt[RKF_fr_phos_ester]++;
            }
        }
    }

    for (int i = 0; i < NUM_RDKIT_FRAGMENTS; i++) v[i].i = cnt[i];

    if (heap) {
        free(c.elem); free(c.arom); free(c.hcnt); free(c.hdeg);
        free(c.xdeg); free(c.val);  free(c.rcnt); free(c.chg);
        free(c.has_double_o); free(c.has_single_oh); free(c.is_nitro_n);
        free(c.in_benzene); free(c.in_ring_size);
    }
    return NUM_RDKIT_FRAGMENTS;
}

DEFINE_DESCRIPTOR_CACHE(compute_rdkit_fragments_all, NUM_RDKIT_FRAGMENTS)

#define RKF_FN(col, text) \
static cchem_status_t rkf_desc_##col(const molecule_t* mol, descriptor_value_t* value) { \
    return cached_value(mol, RKF_##col, value); \
}
RDKIT_FRAGMENT_COLUMNS(RKF_FN)
#undef RKF_FN

void descriptors_register_rdkit_fragments(void) {
#define RKF_REG(col, text) do { \
    descriptor_def_t def = {0}; \
    strncpy(def.name, #col, MAX_DESCRIPTOR_NAME - 1); \
    strncpy(def.description, text, sizeof(def.description) - 1); \
    def.category = DESC_CATEGORY_COUNTS; \
    def.value_type = DESC_VALUE_INT; \
    def.compute = rkf_desc_##col; \
    descriptor_register(&def); \
} while (0);
    RDKIT_FRAGMENT_COLUMNS(RKF_REG)
#undef RKF_REG
}
