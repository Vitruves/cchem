/**
 * @file mmff94_energy.c
 * @brief MMFF94 force field energy and gradient calculations
 *        (Precomputed SoA interaction cache + ARM NEON SIMD kernels)
 *
 * Implements all seven MMFF94 energy terms:
 * 1. Bond stretching (quartic) — ARM NEON vectorized
 * 2. Angle bending (cubic)
 * 3. Stretch-bend coupling
 * 4. Out-of-plane bending (Wilson angle)
 * 5. Torsion (3-term Fourier, Blondel-Karplus gradient)
 * 6. Van der Waals (buffered 14-7) — combined ARM NEON vectorized
 * 7. Electrostatics (buffered Coulomb) — combined ARM NEON vectorized
 */

#include "cchem/depictor/mmff94_types.h"
#include "cchem/depictor/mmff94_params.h"
#include "cchem/depictor/types.h"
#include "depictor_simd.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* ============================================================================
 * Precomputed SoA Interaction Cache
 * ============================================================================ */

typedef struct mmff94_cache {
    int num_atoms;
    bool includes_charges;

    /* Bonds */
    int n_bonds;
    int* b_i;
    int* b_j;
    double* b_kb;
    double* b_r0;

    /* Angles */
    int n_angles;
    int* a_i;
    int* a_j;
    int* a_k;
    double* a_ka;
    double* a_theta0;

    /* Stretch-bends */
    int n_strbnd;
    int* sb_i;
    int* sb_j;
    int* sb_k;
    double* sb_kba_ij;
    double* sb_kba_jk;
    double* sb_r0_ij;
    double* sb_r0_jk;
    double* sb_theta0;

    /* Torsions */
    int n_tors;
    int* t_i;
    int* t_j;
    int* t_k;
    int* t_l;
    double* t_v1;
    double* t_v2;
    double* t_v3;

    /* Out-of-plane */
    int n_oop;
    int* o_c;
    int* o_j;
    int* o_k;
    int* o_l;
    double* o_koop;

    /* Non-bonded pairs (1-4 and >=1-5): precomputed VDW + Coulomb parameters */
    int n_nb;
    int* nb_i;
    int* nb_j;
    double* nb_rstar;
    double* nb_inv_rstar;
    double* nb_eps_eff;   /* epsilon * (is_14 ? 0.5 : 1.0) */
    double* nb_qq_eff;    /* 332.0716 * qi * qj / D * (is_14 ? 0.75 : 1.0) */
} mmff94_cache_t;

void mmff94_cache_free(struct mmff94_cache* c) {
    if (!c) return;
    free(c->b_i); free(c->b_j); free(c->b_kb); free(c->b_r0);
    free(c->a_i); free(c->a_j); free(c->a_k); free(c->a_ka); free(c->a_theta0);
    free(c->sb_i); free(c->sb_j); free(c->sb_k);
    free(c->sb_kba_ij); free(c->sb_kba_jk);
    free(c->sb_r0_ij); free(c->sb_r0_jk); free(c->sb_theta0);
    free(c->t_i); free(c->t_j); free(c->t_k); free(c->t_l);
    free(c->t_v1); free(c->t_v2); free(c->t_v3);
    free(c->o_c); free(c->o_j); free(c->o_k); free(c->o_l); free(c->o_koop);
    free(c->nb_i); free(c->nb_j);
    free(c->nb_rstar); free(c->nb_inv_rstar); free(c->nb_eps_eff); free(c->nb_qq_eff);
    free(c);
}

/* ============================================================================
 * Parameter Lookup Functions
 * ============================================================================ */

const mmff94_bond_param_t* mmff94_lookup_bond_param(
    mmff94_atom_type_t type_i, mmff94_atom_type_t type_j, int bond_type) {
    if (type_i > type_j) {
        mmff94_atom_type_t tmp = type_i;
        type_i = type_j;
        type_j = tmp;
    }

    for (int p = 0; p < (int)MMFF94_NUM_BOND_PARAMS; p++) {
        const mmff94_bond_param_t* param = &MMFF94_BOND_PARAMS[p];
        if ((param->type_i == type_i && param->type_j == type_j) ||
            (param->type_i == type_j && param->type_j == type_i)) {
            if (param->bond_type == bond_type) {
                return param;
            }
        }
    }
    return NULL;
}

const mmff94_angle_param_t* mmff94_lookup_angle_param(
    mmff94_atom_type_t type_i, mmff94_atom_type_t type_j, mmff94_atom_type_t type_k) {
    if (type_i > type_k) {
        mmff94_atom_type_t tmp = type_i;
        type_i = type_k;
        type_k = tmp;
    }

    for (int p = 0; p < (int)MMFF94_NUM_ANGLE_PARAMS; p++) {
        const mmff94_angle_param_t* param = &MMFF94_ANGLE_PARAMS[p];
        if (param->type_j == type_j) {
            if ((param->type_i == type_i && param->type_k == type_k) ||
                (param->type_i == type_k && param->type_k == type_i)) {
                return param;
            }
        }
    }
    return NULL;
}

const mmff94_strbnd_param_t* mmff94_lookup_strbnd_param(
    mmff94_atom_type_t type_i, mmff94_atom_type_t type_j, mmff94_atom_type_t type_k) {
    for (int p = 0; p < (int)MMFF94_NUM_STRBND_PARAMS; p++) {
        const mmff94_strbnd_param_t* param = &MMFF94_STRBND_PARAMS[p];
        if (param->type_j == type_j) {
            if ((param->type_i == type_i && param->type_k == type_k) ||
                (param->type_i == type_k && param->type_k == type_i)) {
                return param;
            }
        }
    }
    return NULL;
}

const mmff94_torsion_param_t* mmff94_lookup_torsion_param(
    mmff94_atom_type_t type_i, mmff94_atom_type_t type_j,
    mmff94_atom_type_t type_k, mmff94_atom_type_t type_l) {
    for (int p = 0; p < (int)MMFF94_NUM_TORSION_PARAMS; p++) {
        const mmff94_torsion_param_t* param = &MMFF94_TORSION_PARAMS[p];
        if ((param->type_i == type_i && param->type_j == type_j &&
             param->type_k == type_k && param->type_l == type_l) ||
            (param->type_i == type_l && param->type_j == type_k &&
             param->type_k == type_j && param->type_l == type_i)) {
            return param;
        }
    }

    for (int p = 0; p < (int)MMFF94_NUM_TORSION_PARAMS; p++) {
        const mmff94_torsion_param_t* param = &MMFF94_TORSION_PARAMS[p];
        if ((param->type_i == 0 || param->type_i == type_i) &&
            (param->type_j == 0 || param->type_j == type_j) &&
            (param->type_k == 0 || param->type_k == type_k) &&
            (param->type_l == 0 || param->type_l == type_l)) {
            return param;
        }
        if ((param->type_i == 0 || param->type_i == type_l) &&
            (param->type_j == 0 || param->type_j == type_k) &&
            (param->type_k == 0 || param->type_k == type_j) &&
            (param->type_l == 0 || param->type_l == type_i)) {
            return param;
        }
    }

    return NULL;
}

const mmff94_oop_param_t* mmff94_lookup_oop_param(
    mmff94_atom_type_t type_center,
    mmff94_atom_type_t type_j, mmff94_atom_type_t type_k, mmff94_atom_type_t type_l) {
    for (int p = 0; p < (int)MMFF94_NUM_OOP_PARAMS; p++) {
        const mmff94_oop_param_t* param = &MMFF94_OOP_PARAMS[p];
        if (param->type_i == type_center) {
            if ((param->type_j == type_j && param->type_k == type_k && param->type_l == type_l) ||
                (param->type_j == type_j && param->type_k == type_l && param->type_l == type_k) ||
                (param->type_j == type_k && param->type_k == type_j && param->type_l == type_l) ||
                (param->type_j == type_k && param->type_k == type_l && param->type_l == type_j) ||
                (param->type_j == type_l && param->type_k == type_j && param->type_l == type_k) ||
                (param->type_j == type_l && param->type_k == type_k && param->type_l == type_j)) {
                return param;
            }
        }
    }
    return NULL;
}

const mmff94_vdw_param_t* mmff94_lookup_vdw_param(mmff94_atom_type_t type) {
    if (type >= 0 && type < (int)MMFF94_NUM_VDW_PARAMS) {
        return &MMFF94_VDW_PARAMS[type];
    }
    return &MMFF94_VDW_PARAMS[0];
}

/* ============================================================================
 * VDW Combining Rules & Empirical Estimation
 * ============================================================================ */

double mmff94_vdw_radius(const mmff94_vdw_param_t* param_i,
                         const mmff94_vdw_param_t* param_j) {
    double A_i = param_i->A > 0 ? param_i->A : 1.0;
    double A_j = param_j->A > 0 ? param_j->A : 1.0;
    double alpha_i = param_i->alpha > 0 ? param_i->alpha : 1.0;
    double alpha_j = param_j->alpha > 0 ? param_j->alpha : 1.0;

    double gamma = (param_i->G * param_j->G > 0) ?
                   (alpha_i - alpha_j) / (alpha_i + alpha_j) : 0.0;
    gamma = gamma * gamma;

    double R_i = A_i * pow(alpha_i, 0.25);
    double R_j = A_j * pow(alpha_j, 0.25);

    return 0.5 * (R_i + R_j) * (1.0 + 0.2 * (1.0 - exp(-12.0 * gamma)));
}

double mmff94_vdw_epsilon(const mmff94_vdw_param_t* param_i,
                          const mmff94_vdw_param_t* param_j,
                          double R_star) {
    double alpha_i = param_i->alpha > 0 ? param_i->alpha : 1.0;
    double alpha_j = param_j->alpha > 0 ? param_j->alpha : 1.0;
    double N_i = param_i->N_eff > 0 ? param_i->N_eff : 1.0;
    double N_j = param_j->N_eff > 0 ? param_j->N_eff : 1.0;

    if (R_star < 0.1) R_star = 0.1;
    double R_star3 = R_star * R_star * R_star;
    return 181.16 * param_i->G * param_j->G * alpha_i * alpha_j /
           ((sqrt(alpha_i / N_i) + sqrt(alpha_j / N_j)) * R_star3 * R_star3);
}

void mmff94_estimate_bond_param(
    mmff94_atom_type_t type_i, mmff94_atom_type_t type_j, int bond_type,
    double* kb, double* r0) {
    const mmff94_vdw_param_t* vdw_i = mmff94_lookup_vdw_param(type_i);
    const mmff94_vdw_param_t* vdw_j = mmff94_lookup_vdw_param(type_j);

    double r_i = vdw_i->A > 0 ? pow(vdw_i->alpha, 0.25) * 0.7 : 0.75;
    double r_j = vdw_j->A > 0 ? pow(vdw_j->alpha, 0.25) * 0.7 : 0.75;
    *r0 = r_i + r_j;

    switch (bond_type) {
        case 1: *r0 *= 0.87; break;
        case 2: *r0 *= 0.78; break;
        case 3: *r0 *= 0.92; break;
        default: break;
    }
    *kb = 5.0 / (*r0 * *r0);
}

void mmff94_estimate_angle_param(
    mmff94_atom_type_t type_i, mmff94_atom_type_t type_j, mmff94_atom_type_t type_k,
    double* ka, double* theta0) {
    (void)type_i; (void)type_k;
    if (type_j == MMFF94_TYPE_CSP || type_j == MMFF94_TYPE_NSP) {
        *theta0 = 180.0;
    } else if (type_j == MMFF94_TYPE_C_EQ_C || type_j == MMFF94_TYPE_C_EQ_O ||
               type_j == MMFF94_TYPE_C_AR || type_j == MMFF94_TYPE_N_AR ||
               type_j == MMFF94_TYPE_NPL3) {
        *theta0 = 120.0;
    } else {
        *theta0 = 109.47;
    }
    *ka = 0.7;
}

static inline int bond_to_mmff_type(const bond_t* b) {
    if (b->aromatic || b->type == BOND_AROMATIC || b->type == BOND_RING_AROMATIC) return 3;
    switch (b->type) {
        case BOND_DOUBLE: return 1;
        case BOND_TRIPLE: return 2;
        default:          return 0;
    }
}

/* ============================================================================
 * Build Precomputed SoA Interaction Cache (ONCE per molecule)
 * ============================================================================ */

cchem_status_t mmff94_prepare_cache(const molecule_t* mol, mmff94_context_t* ctx) {
    if (!mol || !ctx || !ctx->types_assigned) return CCHEM_ERROR_INVALID_INPUT;

    if (ctx->cache && ctx->cache->num_atoms == mol->num_atoms &&
        ctx->cache->includes_charges == ctx->charges_computed) {
        return CCHEM_OK;
    }

    mmff94_cache_free(ctx->cache);
    ctx->cache = NULL;

    mmff94_cache_t* c = calloc(1, sizeof(mmff94_cache_t));
    if (!c) return CCHEM_ERROR_MEMORY;
    c->num_atoms = mol->num_atoms;
    c->includes_charges = ctx->charges_computed;

    const int n = mol->num_atoms;
    const double DEG_TO_RAD = M_PI / 180.0;

    /* 1. Bonds */
    int nb = mol->num_bonds;
    c->n_bonds = nb;
    if (nb > 0) {
        c->b_i  = malloc((size_t)nb * sizeof(int));
        c->b_j  = malloc((size_t)nb * sizeof(int));
        c->b_kb = malloc((size_t)nb * sizeof(double));
        c->b_r0 = malloc((size_t)nb * sizeof(double));
        if (!c->b_i || !c->b_j || !c->b_kb || !c->b_r0) { mmff94_cache_free(c); return CCHEM_ERROR_MEMORY; }

        for (int b = 0; b < nb; b++) {
            int i = mol->bonds[b].atom1;
            int j = mol->bonds[b].atom2;
            int bt = bond_to_mmff_type(&mol->bonds[b]);
            const mmff94_bond_param_t* param = mmff94_lookup_bond_param(
                ctx->atom_data[i].type, ctx->atom_data[j].type, bt);
            double kb, r0;
            if (param) { kb = param->kb; r0 = param->r0; }
            else mmff94_estimate_bond_param(ctx->atom_data[i].type, ctx->atom_data[j].type, bt, &kb, &r0);
            c->b_i[b] = i; c->b_j[b] = j; c->b_kb[b] = kb; c->b_r0[b] = r0;
        }
    }

    /* 2. Angles & Stretch-Bends */
    int max_angles = 0;
    for (int j = 0; j < n; j++) {
        int d = mol->atoms[j].num_neighbors;
        if (d >= 2) max_angles += d * (d - 1) / 2;
    }
    if (max_angles > 0) {
        c->a_i = malloc((size_t)max_angles * sizeof(int));
        c->a_j = malloc((size_t)max_angles * sizeof(int));
        c->a_k = malloc((size_t)max_angles * sizeof(int));
        c->a_ka = malloc((size_t)max_angles * sizeof(double));
        c->a_theta0 = malloc((size_t)max_angles * sizeof(double));

        c->sb_i = malloc((size_t)max_angles * sizeof(int));
        c->sb_j = malloc((size_t)max_angles * sizeof(int));
        c->sb_k = malloc((size_t)max_angles * sizeof(int));
        c->sb_kba_ij = malloc((size_t)max_angles * sizeof(double));
        c->sb_kba_jk = malloc((size_t)max_angles * sizeof(double));
        c->sb_r0_ij = malloc((size_t)max_angles * sizeof(double));
        c->sb_r0_jk = malloc((size_t)max_angles * sizeof(double));
        c->sb_theta0 = malloc((size_t)max_angles * sizeof(double));
        if (!c->a_i || !c->a_j || !c->a_k || !c->a_ka || !c->a_theta0 ||
            !c->sb_i || !c->sb_j || !c->sb_k || !c->sb_kba_ij || !c->sb_kba_jk ||
            !c->sb_r0_ij || !c->sb_r0_jk || !c->sb_theta0) {
            mmff94_cache_free(c);
            return CCHEM_ERROR_MEMORY;
        }

        int na = 0, nsb = 0;
        for (int j = 0; j < n; j++) {
            const atom_t* aj = &mol->atoms[j];
            for (int ni = 0; ni < aj->num_neighbors; ni++) {
                int i = aj->neighbors[ni];
                int bij = aj->neighbor_bonds[ni];
                for (int nk = ni + 1; nk < aj->num_neighbors; nk++) {
                    int k = aj->neighbors[nk];
                    int bjk = aj->neighbor_bonds[nk];

                    const mmff94_angle_param_t* ap = mmff94_lookup_angle_param(
                        ctx->atom_data[i].type, ctx->atom_data[j].type, ctx->atom_data[k].type);
                    double ka, theta0;
                    if (ap) { ka = ap->ka; theta0 = ap->theta0 * DEG_TO_RAD; }
                    else {
                        mmff94_estimate_angle_param(ctx->atom_data[i].type, ctx->atom_data[j].type,
                                                    ctx->atom_data[k].type, &ka, &theta0);
                        theta0 *= DEG_TO_RAD;
                    }
                    c->a_i[na] = i; c->a_j[na] = j; c->a_k[na] = k;
                    c->a_ka[na] = ka; c->a_theta0[na] = theta0;
                    na++;

                    const mmff94_strbnd_param_t* sbp = mmff94_lookup_strbnd_param(
                        ctx->atom_data[i].type, ctx->atom_data[j].type, ctx->atom_data[k].type);
                    if (sbp) {
                        c->sb_i[nsb] = i; c->sb_j[nsb] = j; c->sb_k[nsb] = k;
                        c->sb_kba_ij[nsb] = sbp->kba_ijk;
                        c->sb_kba_jk[nsb] = sbp->kba_kji;
                        c->sb_r0_ij[nsb] = (bij >= 0 && bij < nb) ? c->b_r0[bij] : 1.5;
                        c->sb_r0_jk[nsb] = (bjk >= 0 && bjk < nb) ? c->b_r0[bjk] : 1.5;
                        c->sb_theta0[nsb] = theta0;
                        nsb++;
                    }
                }
            }
        }
        c->n_angles = na;
        c->n_strbnd = nsb;
    }

    /* 3. Torsions */
    int max_tors = 0;
    for (int b = 0; b < nb; b++) {
        int j = mol->bonds[b].atom1;
        int k = mol->bonds[b].atom2;
        int dj = mol->atoms[j].num_neighbors - 1;
        int dk = mol->atoms[k].num_neighbors - 1;
        if (dj > 0 && dk > 0) max_tors += dj * dk;
    }
    if (max_tors > 0) {
        c->t_i = malloc((size_t)max_tors * sizeof(int));
        c->t_j = malloc((size_t)max_tors * sizeof(int));
        c->t_k = malloc((size_t)max_tors * sizeof(int));
        c->t_l = malloc((size_t)max_tors * sizeof(int));
        c->t_v1 = malloc((size_t)max_tors * sizeof(double));
        c->t_v2 = malloc((size_t)max_tors * sizeof(double));
        c->t_v3 = malloc((size_t)max_tors * sizeof(double));
        if (!c->t_i || !c->t_j || !c->t_k || !c->t_l || !c->t_v1 || !c->t_v2 || !c->t_v3) {
            mmff94_cache_free(c);
            return CCHEM_ERROR_MEMORY;
        }
        int nt = 0;
        for (int b = 0; b < nb; b++) {
            int j = mol->bonds[b].atom1;
            int k = mol->bonds[b].atom2;
            const atom_t* aj = &mol->atoms[j];
            const atom_t* ak = &mol->atoms[k];
            for (int ni = 0; ni < aj->num_neighbors; ni++) {
                int i = aj->neighbors[ni];
                if (i == k) continue;
                for (int nl = 0; nl < ak->num_neighbors; nl++) {
                    int l = ak->neighbors[nl];
                    if (l == j || l == i) continue;
                    const mmff94_torsion_param_t* tp = mmff94_lookup_torsion_param(
                        ctx->atom_data[i].type, ctx->atom_data[j].type,
                        ctx->atom_data[k].type, ctx->atom_data[l].type);
                    if (!tp) continue;
                    c->t_i[nt] = i; c->t_j[nt] = j; c->t_k[nt] = k; c->t_l[nt] = l;
                    c->t_v1[nt] = tp->V1; c->t_v2[nt] = tp->V2; c->t_v3[nt] = tp->V3;
                    nt++;
                }
            }
        }
        c->n_tors = nt;
    }

    /* 4. Out-of-plane centers */
    int max_oop = 0;
    for (int i = 0; i < n; i++) {
        if (mol->atoms[i].num_neighbors == 3 &&
            ctx->atom_data[i].hybridization == MMFF94_HYBRID_SP2) {
            max_oop++;
        }
    }
    if (max_oop > 0) {
        c->o_c = malloc((size_t)max_oop * sizeof(int));
        c->o_j = malloc((size_t)max_oop * sizeof(int));
        c->o_k = malloc((size_t)max_oop * sizeof(int));
        c->o_l = malloc((size_t)max_oop * sizeof(int));
        c->o_koop = malloc((size_t)max_oop * sizeof(double));
        if (!c->o_c || !c->o_j || !c->o_k || !c->o_l || !c->o_koop) {
            mmff94_cache_free(c);
            return CCHEM_ERROR_MEMORY;
        }
        int no = 0;
        for (int i = 0; i < n; i++) {
            if (mol->atoms[i].num_neighbors != 3) continue;
            if (ctx->atom_data[i].hybridization != MMFF94_HYBRID_SP2) continue;
            int j = mol->atoms[i].neighbors[0];
            int k = mol->atoms[i].neighbors[1];
            int l = mol->atoms[i].neighbors[2];
            const mmff94_oop_param_t* op = mmff94_lookup_oop_param(
                ctx->atom_data[i].type,
                ctx->atom_data[j].type, ctx->atom_data[k].type, ctx->atom_data[l].type);
            double default_koop = mol->atoms[i].aromatic ? 0.350 : 0.150;
            c->o_c[no] = i; c->o_j[no] = j; c->o_k[no] = k; c->o_l[no] = l;
            c->o_koop[no] = op ? op->koop : default_koop;
            no++;
        }
        c->n_oop = no;
    }

    /* 5. Non-bonded pairs (1-4 and >=1-5): build 1-2/1-3/1-4 tag row per atom in O(deg^3) */
    uint8_t* tag = calloc((size_t)n, sizeof(uint8_t)); /* 0=>=1-5, 1=1-2, 2=1-3, 3=1-4 */
    double* r_self = malloc((size_t)n * sizeof(double));
    double* sqrt_a_n = malloc((size_t)n * sizeof(double));
    const mmff94_vdw_param_t** vdw_ptr = malloc((size_t)n * sizeof(*vdw_ptr));
    if (!tag || !r_self || !sqrt_a_n || !vdw_ptr) {
        free(tag); free(r_self); free(sqrt_a_n); free(vdw_ptr);
        mmff94_cache_free(c);
        return CCHEM_ERROR_MEMORY;
    }

    /* Precompute per-atom VDW intermediates (no pow/sqrt inside the O(N^2) pair loop!) */
    for (int i = 0; i < n; i++) {
        const mmff94_vdw_param_t* vp = mmff94_lookup_vdw_param(ctx->atom_data[i].type);
        vdw_ptr[i] = vp;
        double A = vp->A > 0 ? vp->A : 1.0;
        double alpha = vp->alpha > 0 ? vp->alpha : 1.0;
        double N_eff = vp->N_eff > 0 ? vp->N_eff : 1.0;
        r_self[i] = A * pow(alpha, 0.25);
        sqrt_a_n[i] = sqrt(alpha / N_eff);
    }

    /* Upper bound on number of non-bonded pairs */
    size_t max_nb = (size_t)n * (size_t)(n > 1 ? n - 1 : 0) / 2;
    if (max_nb > 0) {
        c->nb_i         = malloc(max_nb * sizeof(int));
        c->nb_j         = malloc(max_nb * sizeof(int));
        c->nb_rstar     = malloc(max_nb * sizeof(double));
        c->nb_inv_rstar = malloc(max_nb * sizeof(double));
        c->nb_eps_eff   = malloc(max_nb * sizeof(double));
        c->nb_qq_eff    = malloc(max_nb * sizeof(double));
        if (!c->nb_i || !c->nb_j || !c->nb_rstar || !c->nb_inv_rstar || !c->nb_eps_eff || !c->nb_qq_eff) {
            free(tag); free(r_self); free(sqrt_a_n); free(vdw_ptr);
            mmff94_cache_free(c);
            return CCHEM_ERROR_MEMORY;
        }

        int n_nb = 0;
        for (int i = 0; i < n; i++) {
            /* Tag 1-2, 1-3, 1-4 neighbors of i */
            tag[i] = 1;
            const atom_t* ai = &mol->atoms[i];
            for (int k1 = 0; k1 < ai->num_neighbors; k1++) {
                int a1 = ai->neighbors[k1];
                tag[a1] = 1;
                const atom_t* aa1 = &mol->atoms[a1];
                for (int k2 = 0; k2 < aa1->num_neighbors; k2++) {
                    int a2 = aa1->neighbors[k2];
                    if (tag[a2] == 0 || tag[a2] > 2) tag[a2] = 2;
                    const atom_t* aa2 = &mol->atoms[a2];
                    for (int k3 = 0; k3 < aa2->num_neighbors; k3++) {
                        int a3 = aa2->neighbors[k3];
                        if (tag[a3] == 0) tag[a3] = 3;
                    }
                }
            }

            const mmff94_vdw_param_t* vi = vdw_ptr[i];
            double ai_val = vi->alpha > 0 ? vi->alpha : 1.0;
            double qi = ctx->charges_computed ? ctx->atom_data[i].partial_charge : 0.0;

            for (int j = i + 1; j < n; j++) {
                uint8_t rel = tag[j];
                if (rel == 1 || rel == 2) continue; /* Skip 1-2 and 1-3 */

                const mmff94_vdw_param_t* vj = vdw_ptr[j];
                double aj_val = vj->alpha > 0 ? vj->alpha : 1.0;
                double gamma = (vi->G * vj->G > 0.0) ? ((ai_val - aj_val) / (ai_val + aj_val)) : 0.0;
                double r_star = 0.5 * (r_self[i] + r_self[j]) * (1.0 + 0.2 * (1.0 - exp(-12.0 * gamma * gamma)));
                if (r_star < 0.1) r_star = 0.1;

                double r3 = r_star * r_star * r_star;
                double eps = 181.16 * vi->G * vj->G * ai_val * aj_val /
                             ((sqrt_a_n[i] + sqrt_a_n[j]) * r3 * r3);
                if (eps < 0.0) eps = 0.0;

                double qj = ctx->charges_computed ? ctx->atom_data[j].partial_charge : 0.0;
                double qq = (fabs(qi) >= 1e-8 && fabs(qj) >= 1e-8)
                                ? (MMFF94_ELEC_CONST * qi * qj / MMFF94_DIELECTRIC)
                                : 0.0;

                if (rel == 3) {
                    eps *= MMFF94_VDW_14_SCALE;
                    qq  *= MMFF94_ELEC_14_SCALE;
                }

                c->nb_i[n_nb] = i;
                c->nb_j[n_nb] = j;
                c->nb_rstar[n_nb] = r_star;
                c->nb_inv_rstar[n_nb] = 1.0 / r_star;
                c->nb_eps_eff[n_nb] = eps;
                c->nb_qq_eff[n_nb] = qq;
                n_nb++;
            }

            /* Clear tags touched by i */
            tag[i] = 0;
            for (int k1 = 0; k1 < ai->num_neighbors; k1++) {
                int a1 = ai->neighbors[k1];
                tag[a1] = 0;
                const atom_t* aa1 = &mol->atoms[a1];
                for (int k2 = 0; k2 < aa1->num_neighbors; k2++) {
                    int a2 = aa1->neighbors[k2];
                    tag[a2] = 0;
                    const atom_t* aa2 = &mol->atoms[a2];
                    for (int k3 = 0; k3 < aa2->num_neighbors; k3++) {
                        tag[aa2->neighbors[k3]] = 0;
                    }
                }
            }
        }
        c->n_nb = n_nb;
    }

    free(tag);
    free(r_self);
    free(sqrt_a_n);
    free(vdw_ptr);

    ctx->cache = c;
    return CCHEM_OK;
}

/* ============================================================================
 * Fast Cached + ARM NEON Energy & Gradient Kernels (SoA coordinates)
 * ============================================================================ */

static double eval_bonds_soa(const mmff94_cache_t* c,
                             const double* restrict x, const double* restrict y, const double* restrict z,
                             double* restrict gx, double* restrict gy, double* restrict gz) {
    const int nb = c->n_bonds;
    const double cs = MMFF94_CUBIC_STRETCH;
    const double cs2 = cs * cs;
    const double c712 = (7.0 / 12.0) * cs2;
    const double c76  = (7.0 / 6.0) * cs2;
    double energy = 0.0;

    int b = 0;
#if DEPICT_HAVE_NEON
    const float64x2_t vcs   = vdupq_n_f64(cs);
    const float64x2_t vc712 = vdupq_n_f64(c712);
    const float64x2_t vc76  = vdupq_n_f64(c76);
    const float64x2_t vbc   = vdupq_n_f64(MMFF94_BOND_CONST);
    const float64x2_t vone  = vdupq_n_f64(1.0);
    const float64x2_t vtwo  = vdupq_n_f64(2.0);
    const float64x2_t vminr = vdupq_n_f64(0.01);
    float64x2_t ve = vdupq_n_f64(0.0);

    for (; b + 1 < nb; b += 2) {
        int i0 = c->b_i[b],     j0 = c->b_j[b];
        int i1 = c->b_i[b + 1], j1 = c->b_j[b + 1];

        float64x2_t dx = { x[j0] - x[i0], x[j1] - x[i1] };
        float64x2_t dy = { y[j0] - y[i0], y[j1] - y[i1] };
        float64x2_t dz = { z[j0] - z[i0], z[j1] - z[i1] };
        float64x2_t r2 = vfmaq_f64(vfmaq_f64(vmulq_f64(dx, dx), dy, dy), dz, dz);
        float64x2_t r  = vmaxq_f64(vsqrtq_f64(r2), vminr);

        float64x2_t kb = vld1q_f64(c->b_kb + b);
        float64x2_t r0 = vld1q_f64(c->b_r0 + b);

        float64x2_t dr  = vsubq_f64(r, r0);
        float64x2_t dr2 = vmulq_f64(dr, dr);
        float64x2_t fac = vfmaq_f64(vfmaq_f64(vone, vcs, dr), vc712, dr2);
        float64x2_t kbc = vmulq_f64(vbc, kb);

        ve = vfmaq_f64(ve, vmulq_f64(kbc, dr2), fac);

        if (gx) {
            /* Exact derivative: d(dr^2 * f(dr))/dr = dr * (2*f(dr) + dr*f'(dr)) */
            float64x2_t dfac = vfmaq_f64(vcs, vc76, dr);
            float64x2_t dE_dr = vmulq_f64(vmulq_f64(kbc, dr),
                                          vfmaq_f64(vmulq_f64(vtwo, fac), dr, dfac));
            float64x2_t g = vdivq_f64(dE_dr, r);
            float64x2_t fx = vmulq_f64(g, dx);
            float64x2_t fy = vmulq_f64(g, dy);
            float64x2_t fz = vmulq_f64(g, dz);

            double fx0 = vgetq_lane_f64(fx, 0), fx1 = vgetq_lane_f64(fx, 1);
            double fy0 = vgetq_lane_f64(fy, 0), fy1 = vgetq_lane_f64(fy, 1);
            double fz0 = vgetq_lane_f64(fz, 0), fz1 = vgetq_lane_f64(fz, 1);

            gx[i0] -= fx0; gy[i0] -= fy0; gz[i0] -= fz0;
            gx[j0] += fx0; gy[j0] += fy0; gz[j0] += fz0;
            gx[i1] -= fx1; gy[i1] -= fy1; gz[i1] -= fz1;
            gx[j1] += fx1; gy[j1] += fy1; gz[j1] += fz1;
        }
    }
    energy += vaddvq_f64(ve);
#endif
    for (; b < nb; b++) {
        int i = c->b_i[b], j = c->b_j[b];
        double dx = x[j] - x[i];
        double dy = y[j] - y[i];
        double dz = z[j] - z[i];
        double r = sqrt(dx * dx + dy * dy + dz * dz);
        if (r < 0.01) r = 0.01;

        double dr = r - c->b_r0[b];
        double dr2 = dr * dr;
        double factor = 1.0 + cs * dr + c712 * dr2;
        double kbc = MMFF94_BOND_CONST * c->b_kb[b];
        energy += kbc * dr2 * factor;

        if (gx) {
            double dfactor = cs + c76 * dr;
            double dE_dr = kbc * dr * (2.0 * factor + dr * dfactor);
            double g = dE_dr / r;
            gx[i] -= g * dx; gy[i] -= g * dy; gz[i] -= g * dz;
            gx[j] += g * dx; gy[j] += g * dy; gz[j] += g * dz;
        }
    }
    return energy;
}

static double eval_angles_soa(const mmff94_cache_t* c,
                              const double* restrict x, const double* restrict y, const double* restrict z,
                              double* restrict gx, double* restrict gy, double* restrict gz) {
    const int na = c->n_angles;
    const double cb = MMFF94_CUBIC_BEND;
    const double RAD_TO_DEG = 180.0 / M_PI;
    double energy = 0.0;

    for (int a = 0; a < na; a++) {
        int i = c->a_i[a], j = c->a_j[a], k = c->a_k[a];
        double v1x = x[i] - x[j], v1y = y[i] - y[j], v1z = z[i] - z[j];
        double v2x = x[k] - x[j], v2y = y[k] - y[j], v2z = z[k] - z[j];
        double r1 = sqrt(v1x * v1x + v1y * v1y + v1z * v1z);
        double r2 = sqrt(v2x * v2x + v2y * v2y + v2z * v2z);
        if (r1 < 0.01 || r2 < 0.01) continue;

        double inv_r1 = 1.0 / r1, inv_r2 = 1.0 / r2;
        double cos_theta = (v1x * v2x + v1y * v2y + v1z * v2z) * inv_r1 * inv_r2;
        if (cos_theta > 1.0) cos_theta = 1.0;
        if (cos_theta < -1.0) cos_theta = -1.0;

        double theta = acos(cos_theta);
        double dtheta = theta - c->a_theta0[a];
        double dtheta_deg = dtheta * RAD_TO_DEG;
        double ka_c = MMFF94_ANGLE_CONST * c->a_ka[a];

        energy += ka_c * dtheta * dtheta * (1.0 + cb * dtheta_deg);

        if (gx) {
            double sin_theta = sin(theta);
            if (fabs(sin_theta) < 1e-6) continue;
            double dE_dtheta = ka_c * (2.0 * dtheta * (1.0 + cb * dtheta_deg) +
                                       dtheta * dtheta * cb * RAD_TO_DEG);
            double factor = -dE_dtheta / sin_theta;
            double inv_r1r2 = inv_r1 * inv_r2;
            double c1 = cos_theta * inv_r1 * inv_r1;
            double c2 = cos_theta * inv_r2 * inv_r2;

            double dix = v2x * inv_r1r2 - c1 * v1x;
            double diy = v2y * inv_r1r2 - c1 * v1y;
            double diz = v2z * inv_r1r2 - c1 * v1z;
            double dkx = v1x * inv_r1r2 - c2 * v2x;
            double dky = v1y * inv_r1r2 - c2 * v2y;
            double dkz = v1z * inv_r1r2 - c2 * v2z;

            gx[i] += factor * dix; gy[i] += factor * diy; gz[i] += factor * diz;
            gx[k] += factor * dkx; gy[k] += factor * dky; gz[k] += factor * dkz;
            gx[j] -= factor * (dix + dkx);
            gy[j] -= factor * (diy + dky);
            gz[j] -= factor * (diz + dkz);
        }
    }
    return energy;
}

static double eval_strbnd_soa(const mmff94_cache_t* c,
                              const double* restrict x, const double* restrict y, const double* restrict z,
                              double* restrict gx, double* restrict gy, double* restrict gz) {
    const int nsb = c->n_strbnd;
    double energy = 0.0;

    for (int s = 0; s < nsb; s++) {
        int i = c->sb_i[s], j = c->sb_j[s], k = c->sb_k[s];
        double vijx = x[i] - x[j], vijy = y[i] - y[j], vijz = z[i] - z[j];
        double vjkx = x[k] - x[j], vjky = y[k] - y[j], vjkz = z[k] - z[j];
        double r_ij = sqrt(vijx * vijx + vijy * vijy + vijz * vijz);
        double r_jk = sqrt(vjkx * vjkx + vjky * vjky + vjkz * vjkz);
        if (r_ij < 0.01 || r_jk < 0.01) continue;

        double inv_ij = 1.0 / r_ij, inv_jk = 1.0 / r_jk;
        double uijx = vijx * inv_ij, uijy = vijy * inv_ij, uijz = vijz * inv_ij;
        double ujkx = vjkx * inv_jk, ujky = vjky * inv_jk, ujkz = vjkz * inv_jk;

        double cos_theta = uijx * ujkx + uijy * ujky + uijz * ujkz;
        if (cos_theta > 1.0) cos_theta = 1.0;
        if (cos_theta < -1.0) cos_theta = -1.0;
        double theta = acos(cos_theta);

        double dr_ij = r_ij - c->sb_r0_ij[s];
        double dr_jk = r_jk - c->sb_r0_jk[s];
        double dtheta = theta - c->sb_theta0[s];
        double kba_ij = c->sb_kba_ij[s];
        double kba_jk = c->sb_kba_jk[s];

        energy += MMFF94_STRBND_CONST * (kba_ij * dr_ij + kba_jk * dr_jk) * dtheta;

        if (gx) {
            double dE_dr_ij = MMFF94_STRBND_CONST * kba_ij * dtheta;
            double dE_dr_jk = MMFF94_STRBND_CONST * kba_jk * dtheta;
            double dE_dtheta = MMFF94_STRBND_CONST * (kba_ij * dr_ij + kba_jk * dr_jk);

            double sin_theta = sin(theta);
            if (fabs(sin_theta) < 1e-8) sin_theta = 1e-8;
            double fth = -dE_dtheta / sin_theta;

            double fth_i = fth * inv_ij;
            double fth_k = fth * inv_jk;

            double gix = dE_dr_ij * uijx + fth_i * (ujkx - cos_theta * uijx);
            double giy = dE_dr_ij * uijy + fth_i * (ujky - cos_theta * uijy);
            double giz = dE_dr_ij * uijz + fth_i * (ujkz - cos_theta * uijz);

            double gkx = dE_dr_jk * ujkx + fth_k * (uijx - cos_theta * ujkx);
            double gky = dE_dr_jk * ujky + fth_k * (uijy - cos_theta * ujky);
            double gkz = dE_dr_jk * ujkz + fth_k * (uijz - cos_theta * ujkz);

            gx[i] += gix; gy[i] += giy; gz[i] += giz;
            gx[k] += gkx; gy[k] += gky; gz[k] += gkz;
            gx[j] -= (gix + gkx);
            gy[j] -= (giy + gky);
            gz[j] -= (giz + gkz);
        }
    }
    return energy;
}

static double eval_torsions_soa(const mmff94_cache_t* c,
                                const double* restrict x, const double* restrict y, const double* restrict z,
                                double* restrict gx, double* restrict gy, double* restrict gz) {
    const int nt = c->n_tors;
    double energy = 0.0;

    for (int t = 0; t < nt; t++) {
        int i = c->t_i[t], j = c->t_j[t], k = c->t_k[t], l = c->t_l[t];

        double b1x = x[j] - x[i], b1y = y[j] - y[i], b1z = z[j] - z[i];
        double b2x = x[k] - x[j], b2y = y[k] - y[j], b2z = z[k] - z[j];
        double b3x = x[l] - x[k], b3y = y[l] - y[k], b3z = z[l] - z[k];

        double n1x = b1y * b2z - b1z * b2y;
        double n1y = b1z * b2x - b1x * b2z;
        double n1z = b1x * b2y - b1y * b2x;

        double n2x = b2y * b3z - b2z * b3y;
        double n2y = b2z * b3x - b2x * b3z;
        double n2z = b2x * b3y - b2y * b3x;

        double b2_sq = b2x * b2x + b2y * b2y + b2z * b2z;
        if (b2_sq < 1e-16) continue;
        double b2_len = sqrt(b2_sq);
        double inv_b2 = 1.0 / b2_len;
        double b2nx = b2x * inv_b2, b2ny = b2y * inv_b2, b2nz = b2z * inv_b2;

        double m1x = n1y * b2nz - n1z * b2ny;
        double m1y = n1z * b2nx - n1x * b2nz;
        double m1z = n1x * b2ny - n1y * b2nx;

        double phi = atan2(m1x * n2x + m1y * n2y + m1z * n2z,
                           n1x * n2x + n1y * n2y + n1z * n2z);

        double v1 = c->t_v1[t], v2 = c->t_v2[t], v3 = c->t_v3[t];
        double c1 = cos(phi), s1 = sin(phi);
        double c2 = 2.0 * c1 * c1 - 1.0;
        double s2 = 2.0 * s1 * c1;
        double c3 = c1 * (4.0 * c1 * c1 - 3.0);
        double s3 = s1 * (3.0 - 4.0 * s1 * s1);

        energy += MMFF94_TORSION_CONST * (v1 * (1.0 + c1) + v2 * (1.0 - c2) + v3 * (1.0 + c3));

        if (gx) {
            double n1_sq = n1x * n1x + n1y * n1y + n1z * n1z;
            double n2_sq = n2x * n2x + n2y * n2y + n2z * n2z;
            if (n1_sq < 1e-12 || n2_sq < 1e-12) continue;

            double dE_dphi = MMFF94_TORSION_CONST * (-v1 * s1 + 2.0 * v2 * s2 - 3.0 * v3 * s3);

            /* Blondel & Karplus exact derivatives for phi = atan2((n1 x b2_hat).n2, n1.n2)
             * with b1 = r_j - r_i, b2 = r_k - r_j, b3 = r_l - r_k:
             *   dphi/dr_i = +|b2| * n1 / |n1|^2
             *   dphi/dr_l = -|b2| * n2 / |n2|^2
             *   dphi/dr_j = ((b1.b2)/|b2|^2 - 1) * dphi/dr_i + ((b3.b2)/|b2|^2) * dphi/dr_l
             *   dphi/dr_k = -((b3.b2)/|b2|^2 + 1) * dphi/dr_l - ((b1.b2)/|b2|^2) * dphi/dr_i */
            double coef_i = (b2_len / n1_sq) * dE_dphi;
            double gix = coef_i * n1x, giy = coef_i * n1y, giz = coef_i * n1z;

            double coef_l = (-b2_len / n2_sq) * dE_dphi;
            double glx = coef_l * n2x, gly = coef_l * n2y, glz = coef_l * n2z;

            double inv_b2_sq = 1.0 / b2_sq;
            double k1 = (b1x * b2x + b1y * b2y + b1z * b2z) * inv_b2_sq;
            double k2 = (b3x * b2x + b3y * b2y + b3z * b2z) * inv_b2_sq;

            gx[i] += gix; gy[i] += giy; gz[i] += giz;
            gx[l] += glx; gy[l] += gly; gz[l] += glz;
            gx[j] += (-k1 - 1.0) * gix + k2 * glx;
            gy[j] += (-k1 - 1.0) * giy + k2 * gly;
            gz[j] += (-k1 - 1.0) * giz + k2 * glz;
            gx[k] += (-k2 - 1.0) * glx + k1 * gix;
            gy[k] += (-k2 - 1.0) * gly + k1 * giy;
            gz[k] += (-k2 - 1.0) * glz + k1 * giz;
        }
    }
    return energy;
}

static void oop_single_grad_soa(const double* restrict x, const double* restrict y, const double* restrict z,
                                int center, int p, int q, int r, double dE_dchi,
                                double* restrict gx, double* restrict gy, double* restrict gz) {
    double rpx = x[p] - x[center], rpy = y[p] - y[center], rpz = z[p] - z[center];
    double rqx = x[q] - x[center], rqy = y[q] - y[center], rqz = z[q] - z[center];
    double rrx = x[r] - x[center], rry = y[r] - y[center], rrz = z[r] - z[center];

    double nx = rqy * rrz - rqz * rry;
    double ny = rqz * rrx - rqx * rrz;
    double nz = rqx * rry - rqy * rrx;

    double rp_len = sqrt(rpx * rpx + rpy * rpy + rpz * rpz);
    double n_len  = sqrt(nx * nx + ny * ny + nz * nz);
    if (rp_len < 1e-10 || n_len < 1e-10) return;

    double rp_dot_n = rpx * nx + rpy * ny + rpz * nz;
    double v = rp_len * n_len;
    double sin_chi = rp_dot_n / v;
    if (sin_chi > 0.9999) sin_chi = 0.9999;
    if (sin_chi < -0.9999) sin_chi = -0.9999;
    double cos_chi = sqrt(1.0 - sin_chi * sin_chi);
    if (cos_chi < 1e-6) cos_chi = 1e-6;

    double pref = dE_dchi / (cos_chi * v * v);
    double inv_rp = 1.0 / rp_len;
    double inv_n  = 1.0 / n_len;

    /* u = rp . (rq x rr): du/drq = rr x rp,  du/drr = rp x rq */
    double du_drq_x = rry * rpz - rrz * rpy;
    double du_drq_y = rrz * rpx - rrx * rpz;
    double du_drq_z = rrx * rpy - rry * rpx;

    double du_drr_x = rpy * rqz - rpz * rqy;
    double du_drr_y = rpz * rqx - rpx * rqz;
    double du_drr_z = rpx * rqy - rpy * rqx;

    double dv_drp_x = n_len * rpx * inv_rp;
    double dv_drp_y = n_len * rpy * inv_rp;
    double dv_drp_z = n_len * rpz * inv_rp;

    /* d|n|/d(rq) = (rr x n) / |n|,  d|n|/d(rr) = (n x rq) / |n| */
    double dv_drq_x = rp_len * (rry * nz - rrz * ny) * inv_n;
    double dv_drq_y = rp_len * (rrz * nx - rrx * nz) * inv_n;
    double dv_drq_z = rp_len * (rrx * ny - rry * nx) * inv_n;

    double dv_drr_x = rp_len * (ny * rqz - nz * rqy) * inv_n;
    double dv_drr_y = rp_len * (nz * rqx - nx * rqz) * inv_n;
    double dv_drr_z = rp_len * (nx * rqy - ny * rqx) * inv_n;

    double gpx = pref * (v * nx - rp_dot_n * dv_drp_x);
    double gpy = pref * (v * ny - rp_dot_n * dv_drp_y);
    double gpz = pref * (v * nz - rp_dot_n * dv_drp_z);

    double gqx = pref * (v * du_drq_x - rp_dot_n * dv_drq_x);
    double gqy = pref * (v * du_drq_y - rp_dot_n * dv_drq_y);
    double gqz = pref * (v * du_drq_z - rp_dot_n * dv_drq_z);

    double grx = pref * (v * du_drr_x - rp_dot_n * dv_drr_x);
    double gry = pref * (v * du_drr_y - rp_dot_n * dv_drr_y);
    double grz = pref * (v * du_drr_z - rp_dot_n * dv_drr_z);

    gx[p] += gpx; gy[p] += gpy; gz[p] += gpz;
    gx[q] += gqx; gy[q] += gqy; gz[q] += gqz;
    gx[r] += grx; gy[r] += gry; gz[r] += grz;
    gx[center] -= (gpx + gqx + grx);
    gy[center] -= (gpy + gqy + gry);
    gz[center] -= (gpz + gqz + grz);
}

static inline double oop_angle_soa(const double* x, const double* y, const double* z,
                                   int c, int j, int k, int l) {
    double rjx = x[j] - x[c], rjy = y[j] - y[c], rjz = z[j] - z[c];
    double rkx = x[k] - x[c], rky = y[k] - y[c], rkz = z[k] - z[c];
    double rlx = x[l] - x[c], rly = y[l] - y[c], rlz = z[l] - z[c];
    double nx = rky * rlz - rkz * rly;
    double ny = rkz * rlx - rkx * rlz;
    double nz = rkx * rly - rky * rlx;
    double n_len = sqrt(nx * nx + ny * ny + nz * nz);
    double rj_len = sqrt(rjx * rjx + rjy * rjy + rjz * rjz);
    if (n_len < 1e-10 || rj_len < 1e-10) return 0.0;
    double s = (rjx * nx + rjy * ny + rjz * nz) / (rj_len * n_len);
    if (s > 1.0) s = 1.0;
    if (s < -1.0) s = -1.0;
    return asin(s);
}

static double eval_oop_soa(const mmff94_cache_t* c,
                           const double* restrict x, const double* restrict y, const double* restrict z,
                           double* restrict gx, double* restrict gy, double* restrict gz) {
    const int no = c->n_oop;
    double energy = 0.0;

    for (int o = 0; o < no; o++) {
        int ctr = c->o_c[o], j = c->o_j[o], k = c->o_k[o], l = c->o_l[o];
        double koop = c->o_koop[o];

        double chi_j = oop_angle_soa(x, y, z, ctr, j, k, l);
        double chi_k = oop_angle_soa(x, y, z, ctr, k, j, l);
        double chi_l = oop_angle_soa(x, y, z, ctr, l, j, k);

        double chi_avg = (chi_j * chi_j + chi_k * chi_k + chi_l * chi_l) * (1.0 / 3.0);
        energy += MMFF94_OOP_CONST * koop * chi_avg;

        if (gx) {
            double coef = (2.0 / 3.0) * MMFF94_OOP_CONST * koop;
            if (fabs(chi_j) > 1e-10) oop_single_grad_soa(x, y, z, ctr, j, k, l, coef * chi_j, gx, gy, gz);
            if (fabs(chi_k) > 1e-10) oop_single_grad_soa(x, y, z, ctr, k, j, l, coef * chi_k, gx, gy, gz);
            if (fabs(chi_l) > 1e-10) oop_single_grad_soa(x, y, z, ctr, l, j, k, coef * chi_l, gx, gy, gz);
        }
    }
    return energy;
}

/* Combined ARM NEON VDW (buffered 14-7) + Buffered Coulomb kernel.
 * mode: 0 = VDW only, 1 = Elec only, 2 = BOTH combined (shares sqrt + coords!) */
static double eval_nonbonded_soa(const mmff94_cache_t* c, int mode,
                                 const double* restrict x, const double* restrict y, const double* restrict z,
                                 double* restrict gx, double* restrict gy, double* restrict gz) {
    const int n_nb = c->n_nb;
    double energy = 0.0;

    int p = 0;
#if DEPICT_HAVE_NEON
    const float64x2_t v_min_vdw  = vdupq_n_f64(0.5);
    const float64x2_t v_min_elec = vdupq_n_f64(0.1);
    const float64x2_t v_107      = vdupq_n_f64(1.07);
    const float64x2_t v_delta    = vdupq_n_f64(MMFF94_VDW_DELTA);
    const float64x2_t v_112      = vdupq_n_f64(1.12);
    const float64x2_t v_gamma    = vdupq_n_f64(MMFF94_VDW_GAMMA);
    const float64x2_t v_two      = vdupq_n_f64(2.0);
    const float64x2_t v_seven    = vdupq_n_f64(7.0);
    const float64x2_t v_neg7     = vdupq_n_f64(-7.0);
    const float64x2_t v_ebuf     = vdupq_n_f64(MMFF94_ELEC_BUFFER);
    float64x2_t v_energy = vdupq_n_f64(0.0);

    for (; p + 1 < n_nb; p += 2) {
        int i0 = c->nb_i[p],     j0 = c->nb_j[p];
        int i1 = c->nb_i[p + 1], j1 = c->nb_j[p + 1];

        float64x2_t dx = { x[j0] - x[i0], x[j1] - x[i1] };
        float64x2_t dy = { y[j0] - y[i0], y[j1] - y[i1] };
        float64x2_t dz = { z[j0] - z[i0], z[j1] - z[i1] };
        float64x2_t r2 = vfmaq_f64(vfmaq_f64(vmulq_f64(dx, dx), dy, dy), dz, dz);
        float64x2_t r_raw = vsqrtq_f64(r2);

        float64x2_t g_tot = vdupq_n_f64(0.0);

        if (mode != 1) {
            float64x2_t R = vmaxq_f64(r_raw, v_min_vdw);
            float64x2_t inv_rs = vld1q_f64(c->nb_inv_rstar + p);
            float64x2_t eps    = vld1q_f64(c->nb_eps_eff + p);

            float64x2_t rho  = vmulq_f64(R, inv_rs);
            float64x2_t rho2 = vmulq_f64(rho, rho);
            float64x2_t rho4 = vmulq_f64(rho2, rho2);
            float64x2_t rho6 = vmulq_f64(rho4, rho2);
            float64x2_t rho7 = vmulq_f64(rho6, rho);

            float64x2_t rpd  = vaddq_f64(rho, v_delta);
            float64x2_t t1   = vdivq_f64(v_107, rpd);
            float64x2_t t1_2 = vmulq_f64(t1, t1);
            float64x2_t t1_4 = vmulq_f64(t1_2, t1_2);
            float64x2_t t1_6 = vmulq_f64(t1_4, t1_2);
            float64x2_t t1_7 = vmulq_f64(t1_6, t1);

            float64x2_t denom = vaddq_f64(rho7, v_gamma);
            float64x2_t t2 = vsubq_f64(vdivq_f64(v_112, denom), v_two);

            v_energy = vfmaq_f64(v_energy, vmulq_f64(eps, t1_7), t2);

            if (gx) {
                float64x2_t dt1   = vdivq_f64(vnegq_f64(v_107), vmulq_f64(rpd, rpd));
                float64x2_t dt1_7 = vmulq_f64(vmulq_f64(v_seven, t1_6), dt1);
                float64x2_t dt2   = vdivq_f64(vmulq_f64(vmulq_f64(v_neg7, v_112), rho6),
                                              vmulq_f64(denom, denom));
                float64x2_t dE_drho = vmulq_f64(eps, vfmaq_f64(vmulq_f64(dt1_7, t2), t1_7, dt2));
                float64x2_t dE_dR = vmulq_f64(dE_drho, inv_rs);
                g_tot = vaddq_f64(g_tot, vdivq_f64(dE_dR, R));
            }
        }

        if (mode != 0 && c->includes_charges) {
            float64x2_t qq = vld1q_f64(c->nb_qq_eff + p);
            float64x2_t Re = vmaxq_f64(r_raw, v_min_elec);
            float64x2_t rpb = vaddq_f64(Re, v_ebuf);
            float64x2_t E_el = vdivq_f64(qq, rpb);
            v_energy = vaddq_f64(v_energy, E_el);

            if (gx) {
                float64x2_t dE_dR = vnegq_f64(vdivq_f64(E_el, rpb));
                g_tot = vaddq_f64(g_tot, vdivq_f64(dE_dR, Re));
            }
        }

        if (gx) {
            float64x2_t fx = vmulq_f64(g_tot, dx);
            float64x2_t fy = vmulq_f64(g_tot, dy);
            float64x2_t fz = vmulq_f64(g_tot, dz);

            double fx0 = vgetq_lane_f64(fx, 0), fx1 = vgetq_lane_f64(fx, 1);
            double fy0 = vgetq_lane_f64(fy, 0), fy1 = vgetq_lane_f64(fy, 1);
            double fz0 = vgetq_lane_f64(fz, 0), fz1 = vgetq_lane_f64(fz, 1);

            gx[i0] -= fx0; gy[i0] -= fy0; gz[i0] -= fz0;
            gx[j0] += fx0; gy[j0] += fy0; gz[j0] += fz0;
            gx[i1] -= fx1; gy[i1] -= fy1; gz[i1] -= fz1;
            gx[j1] += fx1; gy[j1] += fy1; gz[j1] += fz1;
        }
    }
    energy += vaddvq_f64(v_energy);
#endif
    for (; p < n_nb; p++) {
        int i = c->nb_i[p], j = c->nb_j[p];
        double dx = x[j] - x[i];
        double dy = y[j] - y[i];
        double dz = z[j] - z[i];
        double r_raw = sqrt(dx * dx + dy * dy + dz * dz);
        double g_tot = 0.0;

        if (mode != 1) {
            double R = r_raw < 0.5 ? 0.5 : r_raw;
            double inv_rs = c->nb_inv_rstar[p];
            double eps = c->nb_eps_eff[p];

            double rho = R * inv_rs;
            double rho2 = rho * rho;
            double rho4 = rho2 * rho2;
            double rho6 = rho4 * rho2;
            double rho7 = rho6 * rho;

            double rpd = rho + MMFF94_VDW_DELTA;
            double t1 = 1.07 / rpd;
            double t1_2 = t1 * t1;
            double t1_4 = t1_2 * t1_2;
            double t1_6 = t1_4 * t1_2;
            double t1_7 = t1_6 * t1;

            double denom = rho7 + MMFF94_VDW_GAMMA;
            double t2 = 1.12 / denom - 2.0;

            energy += eps * t1_7 * t2;

            if (gx) {
                double dt1_7 = 7.0 * t1_6 * (-1.07 / (rpd * rpd));
                double dt2 = -7.84 * rho6 / (denom * denom);
                double dE_dR = eps * (dt1_7 * t2 + t1_7 * dt2) * inv_rs;
                g_tot += dE_dR / R;
            }
        }

        if (mode != 0 && c->includes_charges) {
            double qq = c->nb_qq_eff[p];
            if (qq != 0.0) {
                double Re = r_raw < 0.1 ? 0.1 : r_raw;
                double rpb = Re + MMFF94_ELEC_BUFFER;
                double E_el = qq / rpb;
                energy += E_el;
                if (gx) {
                    g_tot += (-E_el / rpb) / Re;
                }
            }
        }

        if (gx && g_tot != 0.0) {
            gx[i] -= g_tot * dx; gy[i] -= g_tot * dy; gz[i] -= g_tot * dz;
            gx[j] += g_tot * dx; gy[j] += g_tot * dy; gz[j] += g_tot * dz;
        }
    }

    return energy;
}

/* ============================================================================
 * Public SoA Energy Entry Point (zero AoS/SoA conversion overhead in minimizer)
 * ============================================================================ */

double mmff94_calc_energy_soa(const mmff94_context_t* ctx,
                              const double* x, const double* y, const double* z,
                              double* gx, double* gy, double* gz) {
    if (!ctx || !ctx->cache || !x || !y || !z) return 0.0;
    const mmff94_cache_t* c = ctx->cache;

    if (gx) {
        memset(gx, 0, (size_t)c->num_atoms * sizeof(double));
        memset(gy, 0, (size_t)c->num_atoms * sizeof(double));
        memset(gz, 0, (size_t)c->num_atoms * sizeof(double));
    }

    double energy = 0.0;
    energy += eval_bonds_soa(c, x, y, z, gx, gy, gz);
    energy += eval_angles_soa(c, x, y, z, gx, gy, gz);
    energy += eval_strbnd_soa(c, x, y, z, gx, gy, gz);
    energy += eval_oop_soa(c, x, y, z, gx, gy, gz);
    energy += eval_torsions_soa(c, x, y, z, gx, gy, gz);
    energy += eval_nonbonded_soa(c, ctx->charges_computed ? 2 : 0, x, y, z, gx, gy, gz);
    return energy;
}

/* Helper to unpack AoS mol_coords_t into stack/heap SoA arrays */
static bool unpack_coords_soa(const mol_coords_t* coords, int n,
                              double stack_x[256], double stack_y[256], double stack_z[256],
                              double** out_x, double** out_y, double** out_z) {
    if (n <= 256) {
        *out_x = stack_x; *out_y = stack_y; *out_z = stack_z;
    } else {
        *out_x = malloc((size_t)n * sizeof(double));
        *out_y = malloc((size_t)n * sizeof(double));
        *out_z = malloc((size_t)n * sizeof(double));
        if (!*out_x || !*out_y || !*out_z) {
            free(*out_x); free(*out_y); free(*out_z);
            return false;
        }
    }
    for (int i = 0; i < n; i++) {
        (*out_x)[i] = coords->coords_3d[i].x;
        (*out_y)[i] = coords->coords_3d[i].y;
        (*out_z)[i] = coords->coords_3d[i].z;
    }
    return true;
}

static const mmff94_cache_t* ensure_cache(const molecule_t* mol, const mmff94_context_t* ctx) {
    if (!mol || !ctx || !ctx->types_assigned) return NULL;
    mmff94_context_t* mctx = (mmff94_context_t*)ctx;
    if (mmff94_prepare_cache(mol, mctx) != CCHEM_OK) return NULL;
    return mctx->cache;
}

/* ============================================================================
 * Public Individual Energy Terms & Total Energy (AoS API)
 * ============================================================================ */

double mmff94_calc_bond_energy(const molecule_t* mol, const mmff94_context_t* ctx,
                               const mol_coords_t* coords,
                               double* gx, double* gy, double* gz) {
    const mmff94_cache_t* c = ensure_cache(mol, ctx);
    if (!c) return 0.0;
    double sx[256], sy[256], sz[256], *x, *y, *z;
    if (!unpack_coords_soa(coords, c->num_atoms, sx, sy, sz, &x, &y, &z)) return 0.0;
    double e = eval_bonds_soa(c, x, y, z, gx, gy, gz);
    if (c->num_atoms > 256) { free(x); free(y); free(z); }
    return e;
}

double mmff94_calc_angle_energy(const molecule_t* mol, const mmff94_context_t* ctx,
                                const mol_coords_t* coords,
                                double* gx, double* gy, double* gz) {
    const mmff94_cache_t* c = ensure_cache(mol, ctx);
    if (!c) return 0.0;
    double sx[256], sy[256], sz[256], *x, *y, *z;
    if (!unpack_coords_soa(coords, c->num_atoms, sx, sy, sz, &x, &y, &z)) return 0.0;
    double e = eval_angles_soa(c, x, y, z, gx, gy, gz);
    if (c->num_atoms > 256) { free(x); free(y); free(z); }
    return e;
}

double mmff94_calc_strbnd_energy(const molecule_t* mol, const mmff94_context_t* ctx,
                                 const mol_coords_t* coords,
                                 double* gx, double* gy, double* gz) {
    const mmff94_cache_t* c = ensure_cache(mol, ctx);
    if (!c) return 0.0;
    double sx[256], sy[256], sz[256], *x, *y, *z;
    if (!unpack_coords_soa(coords, c->num_atoms, sx, sy, sz, &x, &y, &z)) return 0.0;
    double e = eval_strbnd_soa(c, x, y, z, gx, gy, gz);
    if (c->num_atoms > 256) { free(x); free(y); free(z); }
    return e;
}

double mmff94_calc_torsion_energy(const molecule_t* mol, const mmff94_context_t* ctx,
                                  const mol_coords_t* coords,
                                  double* gx, double* gy, double* gz) {
    const mmff94_cache_t* c = ensure_cache(mol, ctx);
    if (!c) return 0.0;
    double sx[256], sy[256], sz[256], *x, *y, *z;
    if (!unpack_coords_soa(coords, c->num_atoms, sx, sy, sz, &x, &y, &z)) return 0.0;
    double e = eval_torsions_soa(c, x, y, z, gx, gy, gz);
    if (c->num_atoms > 256) { free(x); free(y); free(z); }
    return e;
}

double mmff94_calc_oop_energy(const molecule_t* mol, const mmff94_context_t* ctx,
                              const mol_coords_t* coords,
                              double* gx, double* gy, double* gz) {
    const mmff94_cache_t* c = ensure_cache(mol, ctx);
    if (!c) return 0.0;
    double sx[256], sy[256], sz[256], *x, *y, *z;
    if (!unpack_coords_soa(coords, c->num_atoms, sx, sy, sz, &x, &y, &z)) return 0.0;
    double e = eval_oop_soa(c, x, y, z, gx, gy, gz);
    if (c->num_atoms > 256) { free(x); free(y); free(z); }
    return e;
}

double mmff94_calc_vdw_energy(const molecule_t* mol, const mmff94_context_t* ctx,
                              const mol_coords_t* coords,
                              double* gx, double* gy, double* gz) {
    const mmff94_cache_t* c = ensure_cache(mol, ctx);
    if (!c) return 0.0;
    double sx[256], sy[256], sz[256], *x, *y, *z;
    if (!unpack_coords_soa(coords, c->num_atoms, sx, sy, sz, &x, &y, &z)) return 0.0;
    double e = eval_nonbonded_soa(c, 0, x, y, z, gx, gy, gz);
    if (c->num_atoms > 256) { free(x); free(y); free(z); }
    return e;
}

double mmff94_calc_elec_energy(const molecule_t* mol, const mmff94_context_t* ctx,
                               const mol_coords_t* coords,
                               double* gx, double* gy, double* gz) {
    const mmff94_cache_t* c = ensure_cache(mol, ctx);
    if (!c || !ctx->charges_computed) return 0.0;
    double sx[256], sy[256], sz[256], *x, *y, *z;
    if (!unpack_coords_soa(coords, c->num_atoms, sx, sy, sz, &x, &y, &z)) return 0.0;
    double e = eval_nonbonded_soa(c, 1, x, y, z, gx, gy, gz);
    if (c->num_atoms > 256) { free(x); free(y); free(z); }
    return e;
}

double mmff94_calc_energy(const molecule_t* mol, const mmff94_context_t* ctx,
                          const mol_coords_t* coords,
                          double* grad_x, double* grad_y, double* grad_z) {
    if (!mol || !ctx || !coords || !ctx->types_assigned) return 0.0;
    const mmff94_cache_t* c = ensure_cache(mol, ctx);
    if (!c) return 0.0;

    double sx[256], sy[256], sz[256], *x, *y, *z;
    if (!unpack_coords_soa(coords, c->num_atoms, sx, sy, sz, &x, &y, &z)) return 0.0;
    double energy = mmff94_calc_energy_soa(ctx, x, y, z, grad_x, grad_y, grad_z);
    if (c->num_atoms > 256) { free(x); free(y); free(z); }
    return energy;
}
