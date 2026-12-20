/**
 * @file depictor.c
 * @brief Main molecular depiction implementation
 */

#include "cchem/depictor/depictor.h"
#include "cchem/depictor/layout2d.h"
#include "cchem/depictor/colors.h"
#include "cchem/canonicalizer/parser.h"
#include "cchem/cchem.h"
#include "../canonicalizer/aromaticity.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static const depictor_options_t DEFAULT_OPTIONS = DEPICTOR_OPTIONS_DEFAULT;

/* ============== Exact Polynomial-Time Kekulization ============== */

/* Localize aromatic bonds into alternating single/double bonds for 2D/3D
 * rendering using Edmonds' blossom maximum matching (aromatic_matching).
 * Preserves atom->aromatic, bond->aromatic, and ring->aromatic flags so
 * downstream rendering knows which rings are aromatic. */
static void kekulize_molecule(molecule_t* mol, bool debug) {
    if (!mol || mol->num_atoms == 0 || mol->num_bonds == 0) return;

    bool has_arom_bond = false;
    bool has_pi_info = false;
    for (int b = 0; b < mol->num_bonds; b++) {
        bond_type_t t = mol->bonds[b].type;
        if (t == BOND_AROMATIC || t == BOND_RING_AROMATIC) {
            has_arom_bond = true;
        }
    }
    if (!has_arom_bond) return;

    for (int i = 0; i < mol->num_atoms; i++) {
        if (mol->atoms[i].pi_electrons != 0) {
            has_pi_info = true;
            break;
        }
    }
    if (!has_pi_info) {
        if (!mol->rings_computed) {
            molecule_find_rings(mol);
        }
        molecule_perceive_aromaticity(mol);
    }

    int* mates = malloc((size_t)mol->num_atoms * sizeof(int));
    if (!mates) return;
    for (int i = 0; i < mol->num_atoms; i++) mates[i] = -1;

    cchem_status_t status = aromatic_matching(mol, NULL, mates);
    if (status == CCHEM_OK) {
        for (int b = 0; b < mol->num_bonds; b++) {
            bond_t* bond = &mol->bonds[b];
            if (bond->type != BOND_AROMATIC && bond->type != BOND_RING_AROMATIC) continue;
            bool is_dbl = (mates[bond->atom1] == bond->atom2);
            bond->type = is_dbl ? BOND_DOUBLE : BOND_SINGLE;
            if (debug && is_dbl) {
                fprintf(stderr, "DEBUG kekule: bond %d (%d-%d) assigned DOUBLE\n",
                        b, bond->atom1, bond->atom2);
            }
        }
        if (debug) {
            fprintf(stderr, "DEBUG kekule: blossom matching returned SUCCESS\n");
        }
        free(mates);
        return;
    }

    /* Graceful fallback for non-kekulizable aromatic radicals / exotic species:
     * greedy maximal matching over aromatic atoms needing a pi bond. */
    bool* used = calloc((size_t)mol->num_atoms, sizeof(bool));
    if (used) {
        for (int b = 0; b < mol->num_bonds; b++) {
            if (mol->bonds[b].type == BOND_DOUBLE || mol->bonds[b].type == BOND_TRIPLE) {
                used[mol->bonds[b].atom1] = true;
                used[mol->bonds[b].atom2] = true;
            }
        }
        for (int i = 0; i < mol->num_atoms; i++) {
            if (mol->atoms[i].pi_electrons != 1) {
                used[i] = true;
            }
        }
        for (int b = 0; b < mol->num_bonds; b++) {
            bond_t* bond = &mol->bonds[b];
            if (bond->type != BOND_AROMATIC && bond->type != BOND_RING_AROMATIC) continue;
            if (!used[bond->atom1] && !used[bond->atom2]) {
                bond->type = BOND_DOUBLE;
                used[bond->atom1] = true;
                used[bond->atom2] = true;
            } else {
                bond->type = BOND_SINGLE;
            }
        }
        free(used);
    }

    if (debug) {
        fprintf(stderr, "DEBUG kekule: used greedy fallback for non-kekulizable aromatic system\n");
    }
    free(mates);
}

/* ============== Exact Tetrahedral Stereochemistry (2D Wedge/Dash) ============== */

/* Compute signed tetrahedral volume V = ((v2 - v1) x (v3 - v1)) . (v0 - v1)
 * in right-handed viewer coordinates:
 *   X = +(x_screen - x_center)   (right)
 *   Y = -(y_screen - y_center)   (up on screen, since Cairo +y points down)
 *   Z = +z                       (out of page toward viewer = solid wedge)
 *
 * By the Daylight SMILES convention:
 *   @  (CHIRALITY_CW / CHIRALITY_TH1): (v1, v2, v3) are CCW viewed from v0 -> V > 0
 *   @@ (CHIRALITY_CCW / CHIRALITY_TH2): (v1, v2, v3) are CW viewed from v0  -> V < 0
 *
 * Implicit H (atom index -1) is placed at (0, 0, 0) (exact RDKit/IUPAC 2D parity
 * convention when a single explicit neighbor is wedged/dashed). */
static double eval_tetrahedral_volume(const mol_coords_t* coords, int center,
                                      const int input[4],
                                      int stereo_nb1, double z1,
                                      int stereo_nb2, double z2) {
    double vx[4], vy[4], vz[4];
    double cx = coords->coords_2d[center].x;
    double cy = coords->coords_2d[center].y;

    for (int k = 0; k < 4; k++) {
        int nb = input[k];
        if (nb < 0) {
            vx[k] = 0.0;
            vy[k] = 0.0;
            vz[k] = 0.0;
        } else {
            double dx = coords->coords_2d[nb].x - cx;
            double dy = -(coords->coords_2d[nb].y - cy); /* Flip Y for right-handed screen frame */
            double len = hypot(dx, dy);
            if (len > 1e-9) {
                dx /= len;
                dy /= len;
            }
            vx[k] = dx;
            vy[k] = dy;
            if (nb == stereo_nb1) {
                vz[k] = z1;
            } else if (nb == stereo_nb2) {
                vz[k] = z2;
            } else {
                vz[k] = 0.0;
            }
        }
    }

    double ux = vx[2] - vx[1], uy = vy[2] - vy[1], uz = vz[2] - vz[1];
    double wx = vx[3] - vx[1], wy = vy[3] - vy[1], wz = vz[3] - vz[1];
    double tx = vx[0] - vx[1], ty = vy[0] - vy[1], tz = vz[0] - vz[1];

    double crx = uy * wz - uz * wy;
    double cry = uz * wx - ux * wz;
    double crz = ux * wy - uy * wx;

    return crx * tx + cry * ty + crz * tz;
}

static bool is_tetrahedral_chirality(chirality_t c) {
    return c == CHIRALITY_CW || c == CHIRALITY_CCW ||
           c == CHIRALITY_TH1 || c == CHIRALITY_TH2;
}

/* Materialize explicit hydrogens on chiral ring-junction / bridgehead carbons
 * (atoms with 1 implicit H whose 3 explicit bonds are all in rings, e.g.,
 * morphine, taxol, steroids) so the wedge/dash sits cleanly on C-H like RDKit/IUPAC. */
static void add_chiral_bridgehead_hydrogens(molecule_t* mol) {
    if (!mol) return;
    bool saved_rings_computed = mol->rings_computed;
    int orig_n = mol->num_atoms;

    for (int i = 0; i < orig_n; i++) {
        const atom_t* a = &mol->atoms[i];
        if (!is_tetrahedral_chirality(a->chirality)) continue;
        if (a->implicit_h_count != 1 || a->num_neighbors != 3) continue;
        if (a->num_stereo_neighbors != 3) continue;

        bool all_in_ring = true;
        for (int j = 0; j < 3; j++) {
            int bidx = a->neighbor_bonds[j];
            if (bidx < 0 || !mol->bonds[bidx].in_ring) {
                all_in_ring = false;
                break;
            }
        }
        if (!all_in_ring) continue;

        int hpos = a->stereo_has_previous ? 1 : 0;
        int h_idx = molecule_add_atom(mol, ELEM_H);
        if (h_idx < 0) break;
        if (molecule_add_bond(mol, i, h_idx, BOND_SINGLE) < 0) break;

        /* Re-fetch pointer after possible realloc in molecule_add_atom */
        atom_t* center = &mol->atoms[i];
        center->implicit_h_count = 0;
        if (center->h_count > 0) center->h_count = 0;

        for (int k = center->num_stereo_neighbors; k > hpos; k--) {
            center->stereo_neighbors[k] = center->stereo_neighbors[k - 1];
        }
        center->stereo_neighbors[hpos] = h_idx;
        center->num_stereo_neighbors++;

        mol->atoms[h_idx].implicit_h_count = 0;
        mol->atoms[h_idx].h_count = 0;
    }

    /* Adding terminal degree-1 H atoms does not alter any ring topology */
    mol->rings_computed = saved_rings_computed;
}

/* Generate chemically exact wedge/dash bonds for tetrahedral chiral centers
 * based on the placed 2D coordinates and SMILES neighbor ordering. */
void layout_assign_stereo_bonds(molecule_t* mol, const mol_coords_t* coords) {
    if (!mol || !coords || !coords->has_2d) return;

    /* Clear E/Z slash markings before assigning tetrahedral wedge/dash bonds
     * so E/Z bonds adjacent to chiral centers are never misdrawn as wedges. */
    for (int b = 0; b < mol->num_bonds; b++) {
        mol->bonds[b].stereo_type = BOND_NONE;
        mol->bonds[b].stereo_atom = -1;
    }

    for (int i = 0; i < mol->num_atoms; i++) {
        const atom_t* atom = &mol->atoms[i];
        if (!is_tetrahedral_chirality(atom->chirality)) continue;

        /* Tetrahedral center needs 4 ligands (3 explicit + 1 implicit H, or 4 explicit) */
        if (atom->num_neighbors < 3 || atom->num_neighbors > 4) continue;
        if (atom->implicit_h_count > 1) continue;
        if (atom->num_neighbors + atom->implicit_h_count != 4) continue;

        /* Reconstruct exact SMILES input neighbor order (matching stereo.c) */
        int input[4];
        if (atom->num_stereo_neighbors + atom->implicit_h_count == 4) {
            int hpos = atom->stereo_has_previous ? 1 : 0;
            for (int j = 0, k = 0; j < 4; j++) {
                input[j] = (atom->implicit_h_count == 1 && j == hpos)
                               ? -1
                               : atom->stereo_neighbors[k++];
            }
        } else {
            int k = 0;
            if (atom->implicit_h_count == 1) input[k++] = -1;
            for (int j = 0; j < atom->num_neighbors && k < 4; j++) {
                input[k++] = atom->neighbors[j];
            }
            if (k != 4) continue;
        }

        /* Desired signed volume sign:
         * CHIRALITY_CW / TH1 (@)  -> CCW viewed from input[0] -> V > 0
         * CHIRALITY_CCW / TH2 (@@) -> CW viewed from input[0] -> V < 0 */
        double want_sign = (atom->chirality == CHIRALITY_CW ||
                            atom->chirality == CHIRALITY_TH1) ? 1.0 : -1.0;

        /* Score candidate single bonds to receive a wedge or dash */
        int best_bond = -1;
        double best_score = -1e18;
        double best_vol_pos = 0.0;

        for (int j = 0; j < atom->num_neighbors; j++) {
            int nb = atom->neighbors[j];
            int bond_idx = atom->neighbor_bonds[j];
            if (bond_idx < 0) continue;

            const bond_t* bond = &mol->bonds[bond_idx];
            if (bond->stereo_type != BOND_NONE) continue;
            if (bond->type == BOND_DOUBLE || bond->type == BOND_TRIPLE) continue;

            /* Evaluate signed volume with this bond wedged (+1) */
            double vol_pos = eval_tetrahedral_volume(coords, i, input, nb, 1.0, -2, 0.0);
            double abs_vol = fabs(vol_pos);

            /* Reject nearly collinear / degenerate choices if non-degenerate ones exist */
            double score = 0.0;
            if (abs_vol < 0.05) {
                score -= 1000.0;
            } else {
                score += fmin(abs_vol, 1.5) * 40.0;
            }

            /* Prefer acyclic single bonds (IUPAC standard) */
            if (!bond->in_ring) score += 200.0;

            /* Prefer explicit H or terminal substituent (cleanest visual indicator) */
            const atom_t* nb_atom = &mol->atoms[nb];
            if (nb_atom->element == ELEM_H) score += 80.0;
            else if (nb_atom->num_neighbors == 1) score += 40.0;

            /* Avoid putting wedge/dash on a bond connected to another stereocenter */
            if (!is_tetrahedral_chirality(nb_atom->chirality)) score += 30.0;

            if (score > best_score) {
                best_score = score;
                best_bond = bond_idx;
                best_vol_pos = vol_pos;
            }
        }

        if (best_bond >= 0 && fabs(best_vol_pos) >= 1e-6) {
            /* If wedging (+1) gives the required sign, use solid wedge (BOND_UP);
             * otherwise use dashed wedge (BOND_DOWN).
             * Narrow tip is ALWAYS at the stereocenter (stereo_atom = i). */
            bool use_wedge = (best_vol_pos * want_sign > 0.0);
            mol->bonds[best_bond].stereo_type = use_wedge ? BOND_UP : BOND_DOWN;
            mol->bonds[best_bond].stereo_atom = i;
            continue;
        }

        /* Fallback for 4-explicit-neighbor centers where every single bond was
         * degenerate alone: try a wedge+dash pair on two acyclic/candidate bonds */
        if (atom->num_neighbors == 4) {
            int pair_b1 = -1, pair_b2 = -1;
            double pair_best_vol = 0.0;
            for (int a = 0; a < atom->num_neighbors; a++) {
                int b1 = atom->neighbor_bonds[a];
                if (b1 < 0 || mol->bonds[b1].stereo_type != BOND_NONE ||
                    mol->bonds[b1].type != BOND_SINGLE) continue;
                for (int b = a + 1; b < atom->num_neighbors; b++) {
                    int b2 = atom->neighbor_bonds[b];
                    if (b2 < 0 || mol->bonds[b2].stereo_type != BOND_NONE ||
                        mol->bonds[b2].type != BOND_SINGLE) continue;
                    double v = eval_tetrahedral_volume(coords, i, input,
                                                       atom->neighbors[a], 1.0,
                                                       atom->neighbors[b], -1.0);
                    if (fabs(v) > fabs(pair_best_vol)) {
                        pair_best_vol = v;
                        pair_b1 = b1;
                        pair_b2 = b2;
                    }
                }
            }
            if (pair_b1 >= 0 && pair_b2 >= 0 && fabs(pair_best_vol) > 1e-6) {
                bool first_wedge = (pair_best_vol * want_sign > 0.0);
                mol->bonds[pair_b1].stereo_type = first_wedge ? BOND_UP : BOND_DOWN;
                mol->bonds[pair_b1].stereo_atom = i;
                mol->bonds[pair_b2].stereo_type = first_wedge ? BOND_DOWN : BOND_UP;
                mol->bonds[pair_b2].stereo_atom = i;
            }
        }
    }
}

/* ============== Unified Depiction Pipeline ============== */

static cchem_status_t depict_molecule_internal(const molecule_t* mol,
                                               const char* filename,
                                               const depictor_options_t* options,
                                               depict_info_t* info) {
    if (!mol || !filename) return CCHEM_ERROR_INVALID_INPUT;

    depictor_options_t opts = options ? *options : DEFAULT_OPTIONS;

    /* Auto-detect format from filename extension when caller left default PNG format
     * or passed NULL options (so depict_smiles(..., "out.svg", NULL, ...) works out of the box). */
    const char* ext = strrchr(filename, '.');
    if (ext && (!options || opts.format == IMG_FORMAT_PNG)) {
        if (strcasecmp(ext, ".svg") == 0) {
            opts.format = IMG_FORMAT_SVG;
        } else if (strcasecmp(ext, ".jpg") == 0 || strcasecmp(ext, ".jpeg") == 0) {
            opts.format = IMG_FORMAT_JPEG;
        }
    }

    if (opts.transparent_background && opts.format == IMG_FORMAT_JPEG) {
        return CCHEM_ERROR_INVALID_INPUT;
    }

    molecule_t* work_mol = molecule_clone(mol);
    if (!work_mol) return CCHEM_ERROR_MEMORY;

    if (!work_mol->rings_computed) {
        molecule_find_rings(work_mol);
        molecule_perceive_aromaticity(work_mol);
    }

    if (info) {
        info->num_atoms = work_mol->num_atoms;
        info->num_bonds = work_mol->num_bonds;
        info->num_rings = work_mol->num_rings;
    }

    /* Generate coordinates BEFORE kekulizing so:
     * - 3D MMFF94 sees true delocalized BOND_AROMATIC bonds
     * - 2D layout sees original E/Z stereo_type markers */
    mol_coords_t* coords = NULL;

    if (opts.mode == DEPICT_MODE_3D) {
        coords3d_options_t c3d_opts = COORDS3D_OPTIONS_DEFAULT;
        c3d_opts.max_iterations = opts.max_iterations;

        if (info) {
            coords = coords3d_generate_with_energy(work_mol, &c3d_opts,
                                                   &info->energy_initial,
                                                   &info->energy_final);
        } else {
            coords = coords3d_generate(work_mol, &c3d_opts);
        }

        if (coords && coords->has_3d) {
            coords->has_2d = true;
            for (int i = 0; i < coords->num_atoms; i++) {
                coords->coords_2d[i].x = coords->coords_3d[i].x;
                coords->coords_2d[i].y = coords->coords_3d[i].y;
            }
        }
    } else {
        /* Add explicit H on chiral ring-junction/bridgehead atoms for textbook 2D wedges */
        add_chiral_bridgehead_hydrogens(work_mol);

        coords2d_options_t c2d_opts = COORDS2D_OPTIONS_DEFAULT;
        c2d_opts.bond_length = opts.bond_length / 25.0;
        c2d_opts.debug = opts.debug;
        coords = coords2d_generate(work_mol, &c2d_opts);
    }

    if (!coords) {
        molecule_free(work_mol);
        return CCHEM_ERROR_MEMORY;
    }

    /* Kekulize aromatic bonds for display unless aromatic circles are requested */
    if (!opts.draw_aromatic_circles) {
        kekulize_molecule(work_mol, opts.debug);
    }

    /* Assign tetrahedral wedge/dash bonds in 2D wireframe/stick modes */
    if (opts.mode == DEPICT_MODE_2D) {
        layout_assign_stereo_bonds(work_mol, coords);
    } else {
        for (int b = 0; b < work_mol->num_bonds; b++) {
            work_mol->bonds[b].stereo_type = BOND_NONE;
            work_mol->bonds[b].stereo_atom = -1;
        }
    }

    /* Effective margin based on render style */
    int effective_margin = opts.margin;
    if (opts.render_style == RENDER_STYLE_SPACEFILL ||
        opts.render_style == RENDER_STYLE_SURFACE) {
        effective_margin = opts.margin + opts.width / 6;
    } else if (opts.render_style == RENDER_STYLE_BALLS_AND_STICKS) {
        effective_margin = opts.margin + opts.width / 12;
    }

    /* Apply scale factor for higher resolution output */
    double scale = (opts.scale_factor > 0.0) ? opts.scale_factor : 1.0;
    int scaled_width = (int)(opts.width * scale);
    int scaled_height = (int)(opts.height * scale);
    int scaled_margin = (int)(effective_margin * scale);

    /* Scale coordinates to fit image */
    coords2d_scale_to_fit(coords, scaled_width, scaled_height, scaled_margin);

    /* Create scaled options for rendering */
    depictor_options_t scaled_opts = opts;
    scaled_opts.bond_width *= scale;
    scaled_opts.font_scale *= scale;
    scaled_opts.bond_length *= scale;

    /* Create render context */
    render_context_t* ctx = NULL;
    if (opts.format == IMG_FORMAT_SVG) {
        ctx = render_context_create_ex(scaled_width, scaled_height, opts.background,
                                       IMG_FORMAT_SVG, filename,
                                       opts.transparent_background);
    } else {
        ctx = render_context_create_ex(scaled_width, scaled_height, opts.background,
                                       IMG_FORMAT_PNG, NULL,
                                       opts.transparent_background);
    }

    if (!ctx) {
        mol_coords_free(coords);
        molecule_free(work_mol);
        return CCHEM_ERROR_MEMORY;
    }

    cchem_status_t status = render_molecule(ctx, work_mol, coords, &scaled_opts);

    if (status == CCHEM_OK) {
        if (opts.format == IMG_FORMAT_SVG) {
            status = render_save_svg(ctx, filename);
        } else if (opts.format == IMG_FORMAT_PNG) {
            status = render_save_png(ctx, filename);
        } else {
            status = render_save_jpeg(ctx, filename, opts.jpeg_quality);
        }
    }

    render_context_free(ctx);
    mol_coords_free(coords);
    molecule_free(work_mol);

    return status;
}

cchem_status_t depict_molecule(const molecule_t* mol, const char* filename,
                               const depictor_options_t* options) {
    return depict_molecule_internal(mol, filename, options, NULL);
}

cchem_status_t depict_smiles(const char* smiles, const char* filename,
                             const depictor_options_t* options,
                             char* error_buf, size_t error_buf_size) {
    return depict_smiles_verbose(smiles, filename, options, NULL, error_buf, error_buf_size);
}

cchem_status_t depict_smiles_verbose(const char* smiles, const char* filename,
                                     const depictor_options_t* options,
                                     depict_info_t* info,
                                     char* error_buf, size_t error_buf_size) {
    if (!smiles || !filename) return CCHEM_ERROR_INVALID_INPUT;

    /* Canonicalize input SMILES first for consistent depiction */
    char* canonical = smiles_canonicalize(smiles, NULL, error_buf, error_buf_size);
    if (!canonical) {
        return CCHEM_ERROR_PARSE;
    }

    if (info) {
        strncpy(info->canonical_smiles, canonical, sizeof(info->canonical_smiles) - 1);
        info->canonical_smiles[sizeof(info->canonical_smiles) - 1] = '\0';
        info->energy_initial = 0.0;
        info->energy_final = 0.0;
    }

    molecule_t* mol = smiles_to_molecule(canonical, error_buf, error_buf_size);
    free(canonical);

    if (!mol) {
        return CCHEM_ERROR_PARSE;
    }

    molecule_calc_implicit_h(mol);
    molecule_find_rings(mol);
    molecule_perceive_aromaticity(mol);

    cchem_status_t status = depict_molecule_internal(mol, filename, options, info);
    molecule_free(mol);
    return status;
}
