/**
 * @file coords3d.c
 * @brief 3D conformer generation using MMFF94 force field
 *        (Thread-safe PRNG, SoA coordinates, ARM NEON Barzilai-Borwein / adaptive gradient descent)
 */

#include "cchem/depictor/coords3d.h"
#include "cchem/depictor/coords2d.h"
#include "cchem/depictor/colors.h"
#include "cchem/depictor/mmff94_types.h"
#include "cchem/depictor/mmff94_params.h"
#include "cchem/canonicalizer/bond.h"
#include "depictor_simd.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdio.h>

#define PI 3.14159265358979323846

/* Thread-safe deterministic xorshift64 PRNG */
static inline double rng_uniform(uint64_t* state) {
    uint64_t x = *state;
    x ^= x << 13;
    x ^= x >> 7;
    x ^= x << 17;
    *state = x;
    return (double)(x >> 11) * (1.0 / 9007199254740992.0);
}

/* ============================================================================
 * Ring and Geometry Helpers
 * ============================================================================ */

static bool is_ring_aromatic(const molecule_t* mol, int ring_idx) {
    const ring_t* ring = &mol->rings[ring_idx];
    for (int i = 0; i < ring->size; i++) {
        if (!mol->atoms[ring->atoms[i]].aromatic) return false;
    }
    return true;
}

static bool is_planar(const molecule_t* mol, int idx) {
    const atom_t* atom = &mol->atoms[idx];
    if (atom->aromatic) return true;
    for (int i = 0; i < atom->num_neighbors; i++) {
        int bidx = atom->neighbor_bonds[i];
        if (bidx >= 0) {
            bond_type_t bt = bond_base_type(mol->bonds[bidx].type);
            if (bt == BOND_DOUBLE || bt == BOND_AROMATIC) return true;
        }
    }
    return false;
}

/* ============================================================================
 * Coordinate Scaling and Initialization
 * ============================================================================ */

static void scale_to_angstroms(mol_coords_t* coords, const molecule_t* mol) {
    double sum = 0.0;
    int count = 0;

    for (int b = 0; b < mol->num_bonds; b++) {
        int i = mol->bonds[b].atom1;
        int j = mol->bonds[b].atom2;
        double dx = coords->coords_3d[j].x - coords->coords_3d[i].x;
        double dy = coords->coords_3d[j].y - coords->coords_3d[i].y;
        double dz = coords->coords_3d[j].z - coords->coords_3d[i].z;
        sum += sqrt(dx * dx + dy * dy + dz * dz);
        count++;
    }

    if (count == 0 || sum < 1e-9) return;
    double scale = 1.5 / (sum / count);

    for (int i = 0; i < mol->num_atoms; i++) {
        coords->coords_3d[i].x *= scale;
        coords->coords_3d[i].y *= scale;
        coords->coords_3d[i].z *= scale;
    }
}

static void initialize_z_coordinates(mol_coords_t* coords, const molecule_t* mol, int seed) {
    uint64_t rng = (uint64_t)(seed ? seed : 42) * 6364136223846793005ULL + 1442695040888963407ULL;
    const int n = mol->num_atoms;

    for (int i = 0; i < n; i++) {
        coords->coords_3d[i].z = 0.0;
    }

    /* Process saturated rings with chair/envelope/twist-chair puckering */
    for (int r = 0; r < mol->num_rings; r++) {
        if (is_ring_aromatic(mol, r)) continue;
        const ring_t* ring = &mol->rings[r];

        if (ring->size == 6) {
            static const double chair_z[6] = {0.5, 0.2, -0.2, -0.5, -0.2, 0.2};
            for (int i = 0; i < 6; i++) {
                coords->coords_3d[ring->atoms[i]].z = chair_z[i];
            }
        } else if (ring->size == 5) {
            for (int i = 0; i < 5; i++) {
                coords->coords_3d[ring->atoms[i]].z = (i == 0) ? 0.4 : 0.0;
            }
        } else if (ring->size >= 7) {
            for (int i = 0; i < ring->size; i++) {
                double angle = 2.0 * PI * i / ring->size;
                coords->coords_3d[ring->atoms[i]].z = 0.3 * sin(2.0 * angle);
            }
        }
    }

    /* Add thread-safe deterministic z-displacement for non-ring sp3 atoms */
    for (int i = 0; i < n; i++) {
        if (is_planar(mol, i) || mol->atoms[i].ring_count > 0) continue;
        coords->coords_3d[i].z += 0.3 * (2.0 * rng_uniform(&rng) - 1.0);
    }
}

/* ============================================================================
 * MMFF94 Energy Minimization (SoA + ARM NEON + Polak-Ribiere CG / Adaptive GD)
 * ============================================================================ */

static double minimize_with_context(mol_coords_t* coords, const molecule_t* mol,
                                    mmff94_context_t* mmff_ctx,
                                    const coords3d_options_t* options) {
    const int n = mol->num_atoms;
    const int max_iter = options ? options->max_iterations : 500;
    const double tol = options ? options->gradient_tolerance : 1e-3;
    const double etol = options ? options->energy_tolerance : 1e-4;

    if (mmff94_prepare_cache(mol, mmff_ctx) != CCHEM_OK) return 0.0;

    /* Allocate contiguous SoA workspace (1 allocation instead of 9) */
    double* buf = malloc((size_t)n * 12 * sizeof(double));
    if (!buf) return 0.0;

    double* x  = buf + (size_t)n * 0;
    double* y  = buf + (size_t)n * 1;
    double* z  = buf + (size_t)n * 2;
    double* gx = buf + (size_t)n * 3;
    double* gy = buf + (size_t)n * 4;
    double* gz = buf + (size_t)n * 5;
    double* dx = buf + (size_t)n * 6;
    double* dy = buf + (size_t)n * 7;
    double* dz = buf + (size_t)n * 8;
    double* tx = buf + (size_t)n * 9;
    double* ty = buf + (size_t)n * 10;
    double* tz = buf + (size_t)n * 11;

    for (int i = 0; i < n; i++) {
        x[i] = coords->coords_3d[i].x;
        y[i] = coords->coords_3d[i].y;
        z[i] = coords->coords_3d[i].z;
    }

    double energy = mmff94_calc_energy_soa(mmff_ctx, x, y, z, gx, gy, gz);
    double gnorm2 = depict_simd_norm2_3_f64(gx, gy, gz, n);

    /* Initial search direction d = -g */
    for (int i = 0; i < n; i++) {
        dx[i] = -gx[i];
        dy[i] = -gy[i];
        dz[i] = -gz[i];
    }

    double step = 0.005;

    for (int iter = 0; iter < max_iter; iter++) {
        if (!isfinite(gnorm2) || sqrt(gnorm2) < tol) break;

        /* Normalize max per-atom displacement to prevent explosion on steep initial clashes */
        double dnorm2 = depict_simd_norm2_3_f64(dx, dy, dz, n);
        double dnorm = sqrt(dnorm2);
        double eff_step = step;
        if (dnorm * eff_step > 0.25) {
            eff_step = 0.25 / dnorm;
        }

        /* Backtracking line search along search direction d */
        bool accepted = false;
        double new_energy = energy;
        for (int ls = 0; ls < 12; ls++) {
            memcpy(tx, x, (size_t)n * sizeof(double));
            memcpy(ty, y, (size_t)n * sizeof(double));
            memcpy(tz, z, (size_t)n * sizeof(double));
            depict_simd_axpy_f64(tx, dx, eff_step, n);
            depict_simd_axpy_f64(ty, dy, eff_step, n);
            depict_simd_axpy_f64(tz, dz, eff_step, n);

            /* Evaluate trial energy (no gradient until accepted? Wait: evaluating gradient
             * together is nearly identical cost; reuse dx_new via temporary gradient?
             * Evaluate energy only during backtracking, then gradient on accept!) */
            new_energy = mmff94_calc_energy_soa(mmff_ctx, tx, ty, tz, NULL, NULL, NULL);
            if (isfinite(new_energy) && new_energy < energy) {
                accepted = true;
                break;
            }
            eff_step *= 0.4;
            if (eff_step < 1e-9) break;
        }

        if (!accepted) {
            /* Reset conjugate direction to steepest descent and retry once */
            double slope = depict_simd_dot_f64(gx, dx, n) +
                           depict_simd_dot_f64(gy, dy, n) +
                           depict_simd_dot_f64(gz, dz, n);
            if (slope >= 0.0) {
                for (int i = 0; i < n; i++) {
                    dx[i] = -gx[i]; dy[i] = -gy[i]; dz[i] = -gz[i];
                }
                step = 0.001;
                continue;
            }
            break;
        }

        double de = energy - new_energy;
        memcpy(x, tx, (size_t)n * sizeof(double));
        memcpy(y, ty, (size_t)n * sizeof(double));
        memcpy(z, tz, (size_t)n * sizeof(double));

        /* Compute new gradient and Polak-Ribiere+ conjugate gradient update */
        /* Save old gradient in tx, ty, tz */
        memcpy(tx, gx, (size_t)n * sizeof(double));
        memcpy(ty, gy, (size_t)n * sizeof(double));
        memcpy(tz, gz, (size_t)n * sizeof(double));

        energy = mmff94_calc_energy_soa(mmff_ctx, x, y, z, gx, gy, gz);
        double new_gnorm2 = depict_simd_norm2_3_f64(gx, gy, gz, n);

        /* PR+ beta = max(0, g_new . (g_new - g_old) / ||g_old||^2) */
        double g_dot_gold = depict_simd_dot_f64(gx, tx, n) +
                            depict_simd_dot_f64(gy, ty, n) +
                            depict_simd_dot_f64(gz, tz, n);
        double beta = (gnorm2 > 1e-18) ? ((new_gnorm2 - g_dot_gold) / gnorm2) : 0.0;
        if (beta < 0.0 || (iter + 1) % 30 == 0) beta = 0.0;

        for (int i = 0; i < n; i++) {
            dx[i] = -gx[i] + beta * dx[i];
            dy[i] = -gy[i] + beta * dy[i];
            dz[i] = -gz[i] + beta * dz[i];
        }

        /* Ensure descent direction */
        double slope = depict_simd_dot_f64(gx, dx, n) +
                       depict_simd_dot_f64(gy, dy, n) +
                       depict_simd_dot_f64(gz, dz, n);
        if (slope >= 0.0) {
            for (int i = 0; i < n; i++) {
                dx[i] = -gx[i]; dy[i] = -gy[i]; dz[i] = -gz[i];
            }
        }

        gnorm2 = new_gnorm2;
        step = fmin(eff_step * 1.25, 0.05);

        if (de < etol * 0.01 && sqrt(gnorm2) < tol * 10.0) break;
    }

    for (int i = 0; i < n; i++) {
        coords->coords_3d[i].x = x[i];
        coords->coords_3d[i].y = y[i];
        coords->coords_3d[i].z = z[i];
    }

    free(buf);
    return energy;
}

double coords3d_minimize(mol_coords_t* coords, const molecule_t* mol,
                         const coords3d_options_t* options) {
    if (!coords || !mol || !coords->has_3d || mol->num_atoms <= 0) return 0.0;

    mmff94_context_t* mmff_ctx = mmff94_context_create(mol);
    if (!mmff_ctx) return 0.0;

    if (mmff94_assign_types(mol, mmff_ctx) != CCHEM_OK ||
        mmff94_compute_charges(mol, mmff_ctx) != CCHEM_OK) {
        mmff94_context_free(mmff_ctx);
        return 0.0;
    }

    double energy = minimize_with_context(coords, mol, mmff_ctx, options);
    mmff94_context_free(mmff_ctx);
    return energy;
}

/* ============================================================================
 * 3D Coordinate Generation (Unified)
 * ============================================================================ */

mol_coords_t* coords3d_generate_with_energy(const molecule_t* mol, const coords3d_options_t* options,
                                            double* energy_initial, double* energy_final) {
    if (!mol || mol->num_atoms == 0) return NULL;

    coords3d_options_t opts = options ? *options : (coords3d_options_t)COORDS3D_OPTIONS_DEFAULT;

    coords2d_options_t opts_2d = COORDS2D_OPTIONS_DEFAULT;
    mol_coords_t* coords = coords2d_generate(mol, &opts_2d);
    if (!coords) return NULL;

    coords->has_3d = true;
    for (int i = 0; i < mol->num_atoms; i++) {
        coords->coords_3d[i].x = coords->coords_2d[i].x;
        coords->coords_3d[i].y = coords->coords_2d[i].y;
        coords->coords_3d[i].z = 0.0;
    }

    scale_to_angstroms(coords, mol);
    initialize_z_coordinates(coords, mol, opts.random_seed);

    /* Create MMFF94 context ONCE and reuse for initial energy + minimization */
    mmff94_context_t* mmff_ctx = mmff94_context_create(mol);
    double e_init = 0.0, e_final = 0.0;
    if (mmff_ctx) {
        if (mmff94_assign_types(mol, mmff_ctx) == CCHEM_OK &&
            mmff94_compute_charges(mol, mmff_ctx) == CCHEM_OK &&
            mmff94_prepare_cache(mol, mmff_ctx) == CCHEM_OK) {
            if (energy_initial) {
                e_init = mmff94_calc_energy(mol, mmff_ctx, coords, NULL, NULL, NULL);
            }
            e_final = minimize_with_context(coords, mol, mmff_ctx, &opts);
        }
        mmff94_context_free(mmff_ctx);
    }

    if (energy_initial) *energy_initial = e_init;
    if (energy_final)   *energy_final   = e_final;

    /* Update 2D projection from optimized 3D coordinates */
    for (int i = 0; i < mol->num_atoms; i++) {
        coords->coords_2d[i].x = coords->coords_3d[i].x;
        coords->coords_2d[i].y = coords->coords_3d[i].y;
    }

    return coords;
}

mol_coords_t* coords3d_generate(const molecule_t* mol, const coords3d_options_t* options) {
    return coords3d_generate_with_energy(mol, options, NULL, NULL);
}

/* ============================================================================
 * Clash Detection (Squared-distance rejection + ARM NEON)
 * ============================================================================ */

int coords3d_count_clashes(const mol_coords_t* coords, const molecule_t* mol, double threshold) {
    if (!coords || !mol || !coords->has_3d) return 0;

    const int n = mol->num_atoms;
    double stack_r[256];
    double* vdw = (n <= 256) ? stack_r : malloc((size_t)n * sizeof(double));
    if (!vdw) return 0;
    for (int i = 0; i < n; i++) {
        vdw[i] = atom_get_vdw_radius(mol->atoms[i].element) * threshold;
    }

    int clashes = 0;
    for (int i = 0; i < n; i++) {
        const atom_t* ai = &mol->atoms[i];
        double xi = coords->coords_3d[i].x;
        double yi = coords->coords_3d[i].y;
        double zi = coords->coords_3d[i].z;
        double ri = vdw[i];

        for (int j = i + 1; j < n; j++) {
            double dx = coords->coords_3d[j].x - xi;
            double dy = coords->coords_3d[j].y - yi;
            double dz = coords->coords_3d[j].z - zi;
            double r_min = ri + vdw[j];
            if (dx * dx + dy * dy + dz * dz < r_min * r_min) {
                bool bonded = false;
                for (int k = 0; k < ai->num_neighbors; k++) {
                    if (ai->neighbors[k] == j) { bonded = true; break; }
                }
                if (!bonded) clashes++;
            }
        }
    }

    if (n > 256) free(vdw);
    return clashes;
}
