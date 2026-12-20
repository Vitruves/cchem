/**
 * @file test_depictor.c
 * @brief Comprehensive chemistry accuracy, export format (PNG opaque/transparent,
 *        SVG opaque/transparent, JPEG), MMFF94 gradient, and performance test suite
 *        for the cchem depiction module.
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#include <cairo/cairo.h>
#include "cchem/cchem.h"
#include "cchem/depictor/depictor.h"
#include "cchem/depictor/colors.h"
#include "cchem/depictor/coords2d.h"
#include "cchem/depictor/coords3d.h"
#include "cchem/depictor/layout2d.h"
#include "cchem/depictor/mmff94_types.h"
#include "cchem/canonicalizer/bond.h"
#include "cchem/canonicalizer/stereo.h"
#include "../src/canonicalizer/aromaticity.h"

static int tests_passed = 0;
static int tests_failed = 0;

#define TEST(name) static void test_##name(void)
#define RUN_TEST(name) do { \
    printf("  Testing %-34s ... ", #name); \
    fflush(stdout); \
    int _before = tests_failed; \
    test_##name(); \
    if (tests_failed == _before) { tests_passed++; printf("OK\n"); } \
} while (0)

#define ASSERT_TRUE(cond) do { \
    if (!(cond)) { \
        printf("FAILED: %s (line %d)\n", #cond, __LINE__); \
        tests_failed++; \
        return; \
    } \
} while (0)

#define ASSERT_EQ(a, b) do { \
    long long _a = (long long)(a), _b = (long long)(b); \
    if (_a != _b) { \
        printf("FAILED: %s = %lld, expected %lld (line %d)\n", #a, _a, _b, __LINE__); \
        tests_failed++; \
        return; \
    } \
} while (0)

static double now_ms(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double)ts.tv_sec * 1000.0 + (double)ts.tv_nsec * 1e-6;
}

static molecule_t* parse_canon_mol(const char* smiles) {
    char err[256] = "";
    char* canon = smiles_canonicalize(smiles, NULL, err, sizeof(err));
    if (!canon) return NULL;
    molecule_t* mol = smiles_to_molecule(canon, err, sizeof(err));
    free(canon);
    if (!mol) return NULL;
    molecule_calc_implicit_h(mol);
    molecule_find_rings(mol);
    molecule_perceive_aromaticity(mol);
    return mol;
}

/* ============================================================================
 * 1. Kekulization Accuracy on Regular & Atypical Aromatics
 * ============================================================================ */

TEST(kekulization_atypical_aromatics) {
    struct { const char* name; const char* smi; int expected_arom_doubles; } cases[] = {
        {"benzene",    "c1ccccc1", 3},
        {"caffeine",   "Cn1cnc2c1c(=O)n(C)c(=O)n2C", 2},
        {"tropylium",  "[cH+]1cccccc1", 3},
        {"cp_anion",   "[cH-]1cccc1", 2},
        {"pyrylium",   "[o+]1ccccc1", 3},
        {"pyridone",   "O=c1cccc[nH]1", 2},
        {"indolizine", "c1cc2ccccn2c1", 4},
        {"azulene",    "c1ccc2cccc-2cc1", 5},
        {"porphin",    "c1cc2cc3ccc(cc4ccc(cc5ccc(cc1[nH]2)n5)[nH]4)n3", 9}, /* 18-pi aromatic macrocycle (9 arom + 2 localized C=C = 11 total doubles) */
        {"coronene",   "c1cc2ccc3ccc4ccc5ccc6ccc1c7c2c3c4c5c67", 12},
        {"selenophene","c1cc[se]c1", 2},
        {"c60",        "c12c3c4c5c1c1c6c7c2c2c8c3c3c9c4c4c%10c5c5c1c1c6c6c%11c7c2c2c7c8c3c3c8c9c4c4c9c%10c5c5c1c1c6c6c%11c2c2c7c3c3c8c4c4c9c5c1c1c6c2c3c41", 30},
    };

    for (size_t c = 0; c < sizeof(cases) / sizeof(cases[0]); c++) {
        molecule_t* mol = parse_canon_mol(cases[c].smi);
        ASSERT_TRUE(mol != NULL);

        int* mates = malloc((size_t)mol->num_atoms * sizeof(int));
        ASSERT_TRUE(mates != NULL);
        cchem_status_t st = aromatic_matching(mol, NULL, mates);
        ASSERT_EQ(st, CCHEM_OK);

        int dbl = 0;
        for (int b = 0; b < mol->num_bonds; b++) {
            if (mol->bonds[b].type == BOND_AROMATIC &&
                mates[mol->bonds[b].atom1] == mol->bonds[b].atom2) {
                dbl++;
            }
        }
        if (dbl != cases[c].expected_arom_doubles) {
            printf("FAILED: %s got %d aromatic doubles, expected %d\n",
                   cases[c].name, dbl, cases[c].expected_arom_doubles);
            tests_failed++;
            free(mates);
            molecule_free(mol);
            return;
        }
        free(mates);
        molecule_free(mol);
    }
}

/* ============================================================================
 * 2. E/Z Double-Bond Stereochemistry Geometric Verification
 * ============================================================================ */

static double check_ez_sign(const molecule_t* mol, const mol_coords_t* coords,
                            int bond_idx, int ref1, int ref2) {
    const bond_t* b = &mol->bonds[bond_idx];
    point2d_t p1 = coords->coords_2d[b->atom1];
    point2d_t p2 = coords->coords_2d[b->atom2];
    point2d_t d = point2d_sub(p2, p1);
    point2d_t v1 = point2d_sub(coords->coords_2d[ref1], p1);
    point2d_t v2 = point2d_sub(coords->coords_2d[ref2], p2);
    double c1 = point2d_cross(d, v1);
    double c2 = point2d_cross(d, v2);
    /* Positive => same side (CIS), Negative => opposite side (TRANS) */
    return c1 * c2;
}

TEST(ez_double_bond_stereochemistry) {
    struct { const char* name; const char* smi; } cases[] = {
        {"trans-2-butene",  "C/C=C/C"},
        {"cis-2-butene",    "C/C=C\\C"},
        {"trans-stilbene",  "c1ccccc1/C=C/c2ccccc2"},
        {"cis-stilbene",    "c1ccccc1/C=C\\c2ccccc2"},
        {"tetrasub_alkene", "F/C(Cl)=C(/Br)I"},
        {"ez_diene",        "C/C=C/C=C\\C"},
        {"trans_azobenzene","c1ccccc1/N=N/c2ccccc2"},
        {"cis_azobenzene",  "c1ccccc1/N=N\\c2ccccc2"},
    };

    for (size_t c = 0; c < sizeof(cases) / sizeof(cases[0]); c++) {
        molecule_t* mol = parse_canon_mol(cases[c].smi);
        ASSERT_TRUE(mol != NULL);
        mol_coords_t* coords = coords2d_generate(mol, NULL);
        ASSERT_TRUE(coords != NULL);

        int checked = 0;
        for (int b = 0; b < mol->num_bonds; b++) {
            const bond_t* bond = &mol->bonds[b];
            if (bond->type != BOND_DOUBLE || bond->in_ring) continue;
            const atom_t* a1 = &mol->atoms[bond->atom1];
            const atom_t* a2 = &mol->atoms[bond->atom2];
            for (int i = 0; i < a1->num_neighbors; i++) {
                int r1 = a1->neighbors[i];
                if (r1 == bond->atom2) continue;
                for (int j = 0; j < a2->num_neighbors; j++) {
                    int r2 = a2->neighbors[j];
                    if (r2 == bond->atom1) continue;
                    stereo_ez_t ez = stereo_calc_ez(mol, b, r1, r2);
                    if (ez == STEREO_NONE) continue;
                    double prod = check_ez_sign(mol, coords, b, r1, r2);
                    if (ez == STEREO_CIS) {
                        ASSERT_TRUE(prod > 1e-4);
                    } else {
                        ASSERT_TRUE(prod < -1e-4);
                    }
                    checked++;
                }
            }
        }
        ASSERT_TRUE(checked > 0);
        mol_coords_free(coords);
        molecule_free(mol);
    }
}

/* ============================================================================
 * 2b. Tetrahedral Chirality (Wedge/Dash) Mathematical Round-Trip Verification
 * ============================================================================ */

static double verify_chiral_volume(const molecule_t* mol, const mol_coords_t* coords, int center) {
    const atom_t* a = &mol->atoms[center];
    int input[4];
    int hpos = a->stereo_has_previous ? 1 : 0;
    for (int j = 0, k = 0; j < 4; j++) {
        input[j] = (a->implicit_h_count == 1 && j == hpos) ? -1 : a->stereo_neighbors[k++];
    }

    double vx[4], vy[4], vz[4];
    double cx = coords->coords_2d[center].x;
    double cy = coords->coords_2d[center].y;
    for (int k = 0; k < 4; k++) {
        int nb = input[k];
        if (nb < 0) {
            vx[k] = vy[k] = vz[k] = 0.0;
        } else {
            double dx = coords->coords_2d[nb].x - cx;
            double dy = -(coords->coords_2d[nb].y - cy);
            double len = hypot(dx, dy);
            if (len > 1e-9) { dx /= len; dy /= len; }
            vx[k] = dx; vy[k] = dy;
            int bidx = molecule_get_bond_index(mol, center, nb);
            const bond_t* b = &mol->bonds[bidx];
            if (b->stereo_atom == center && b->stereo_type == BOND_UP) vz[k] = 1.0;
            else if (b->stereo_atom == center && b->stereo_type == BOND_DOWN) vz[k] = -1.0;
            else vz[k] = 0.0;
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

TEST(tetrahedral_wedge_dash_roundtrip) {
    const char* chiral_mols[] = {
        "N[C@@H](C)C(=O)O",   /* L-alanine (S) */
        "N[C@H](C)C(=O)O",    /* D-alanine (R) */
        "C[C@@](N)(O)C(=O)O", /* quaternary chiral */
        "C[C@](N)(O)C(=O)O",  /* quaternary enantiomer */
        "C/C=C/[C@@H](O)C",   /* chiral adjacent to E/Z double bond */
        "CN1CC[C@]23[C@@H]4Oc5c3c(C[C@@H]1[C@@H]2C=C[C@@H]4O)ccc5O", /* morphine (5 centers) */
        "CC(=O)O[C@H]1C(=O)[C@@]2(C)[C@@H](O)C[C@H]3OC[C@@]3(OC(C)=O)[C@H]2[C@H](OC(=O)c2ccccc2)[C@]2(O)C[C@H](OC(=O)[C@H](O)[C@@H](NC(=O)c3ccccc3)c3ccccc3)C(C)=C1C2(C)C", /* taxol (11 centers) */
        "CN[C@H](CC(C)C)C(=O)N[C@@H]1[C@H](O)c2ccc(Oc3cc4cc(Oc5ccc(cc5Cl)[C@@H](O)[C@@H]5NC(=O)[C@H](NC(=O)[C@@H]4NC(=O)[C@H](CC(N)=O)NC1=O)c1ccc(O)c(c1)-c1c(O)cc(O)cc1[C@H](NC5=O)C(=O)O)c3O[C@@H]1O[C@H](CO)[C@@H](O)[C@H](O)[C@H]1O[C@H]1C[C@](C)(N)[C@@H](O)[C@H](C)O1)c(Cl)c2" /* vancomycin (18 centers) */
    };

    for (size_t c = 0; c < sizeof(chiral_mols) / sizeof(chiral_mols[0]); c++) {
        molecule_t* mol = parse_canon_mol(chiral_mols[c]);
        ASSERT_TRUE(mol != NULL);
        mol_coords_t* coords = coords2d_generate(mol, NULL);
        ASSERT_TRUE(coords != NULL);

        layout_assign_stereo_bonds(mol, coords);

        /* Verify every chiral center reproduces its exact SMILES chirality */
        int verified = 0;
        for (int i = 0; i < mol->num_atoms; i++) {
            chirality_t ch = mol->atoms[i].chirality;
            if (ch != CHIRALITY_CW && ch != CHIRALITY_CCW &&
                ch != CHIRALITY_TH1 && ch != CHIRALITY_TH2) continue;

            double want = (ch == CHIRALITY_CW || ch == CHIRALITY_TH1) ? 1.0 : -1.0;
            double vol = verify_chiral_volume(mol, coords, i);
            ASSERT_TRUE(vol * want > 1e-4);
            verified++;
        }
        ASSERT_TRUE(verified > 0);

        /* Verify every stereo bond has stereo_atom equal to an actual chiral center */
        for (int b = 0; b < mol->num_bonds; b++) {
            if (mol->bonds[b].stereo_type != BOND_NONE) {
                int sa = mol->bonds[b].stereo_atom;
                ASSERT_TRUE(sa >= 0 && sa < mol->num_atoms);
                ASSERT_TRUE(mol->atoms[sa].chirality != CHIRALITY_NONE);
            }
        }

        mol_coords_free(coords);
        molecule_free(mol);
    }
}

/* ============================================================================
 * 3. Linear sp Geometry (Alkynes, Allenes, Nitriles, CO2, Azides)
 * ============================================================================ */

TEST(linear_sp_geometry) {
    const char* linear_smiles[] = {
        "CC#CC",
        "CC=C=CC",
        "O=C=O",
        "CC#N",
        "CN=[N+]=[N-]",
        "c1ccccc1C#Cc2ccccc2"
    };

    for (size_t c = 0; c < sizeof(linear_smiles) / sizeof(linear_smiles[0]); c++) {
        molecule_t* mol = parse_canon_mol(linear_smiles[c]);
        ASSERT_TRUE(mol != NULL);
        mol_coords_t* coords = coords2d_generate(mol, NULL);
        ASSERT_TRUE(coords != NULL);

        int sp_checked = 0;
        for (int i = 0; i < mol->num_atoms; i++) {
            if (!layout_is_linear_sp_atom(mol, i)) continue;
            int n0 = mol->atoms[i].neighbors[0];
            int n1 = mol->atoms[i].neighbors[1];
            point2d_t v0 = point2d_normalize(point2d_sub(coords->coords_2d[n0], coords->coords_2d[i]));
            point2d_t v1 = point2d_normalize(point2d_sub(coords->coords_2d[n1], coords->coords_2d[i]));
            double cos_ang = point2d_dot(v0, v1);
            ASSERT_TRUE(cos_ang < -0.99); /* Must be 180 deg linear */
            sp_checked++;
        }
        ASSERT_TRUE(sp_checked > 0);
        mol_coords_free(coords);
        molecule_free(mol);
    }
}

/* ============================================================================
 * 4. Multi-Fragment / Salts / Bridged Cages / Macrocycles / Large Drugs
 * ============================================================================ */

TEST(disconnected_salts_and_mixtures) {
    const char* salts[] = {
        "CC(=O)[O-].[Na+]",
        "c1ccccc1.CC(=O)O",
        "CCO.O.Cl",
        "[Fe+2].[Cl-].[Cl-]"
    };
    for (size_t c = 0; c < sizeof(salts) / sizeof(salts[0]); c++) {
        molecule_t* mol = parse_canon_mol(salts[c]);
        ASSERT_TRUE(mol != NULL);
        molecule_find_fragments(mol);
        ASSERT_TRUE(mol->num_fragments >= 2);

        coords2d_options_t opts = COORDS2D_OPTIONS_DEFAULT;
        mol_coords_t* coords = coords2d_generate(mol, &opts);
        ASSERT_TRUE(coords != NULL);

        /* Verify every bond has clean length near bond_length */
        for (int b = 0; b < mol->num_bonds; b++) {
            double d = point2d_distance(coords->coords_2d[mol->bonds[b].atom1],
                                        coords->coords_2d[mol->bonds[b].atom2]);
            ASSERT_TRUE(isfinite(d));
            ASSERT_TRUE(d > opts.bond_length * 0.7 && d < opts.bond_length * 1.3);
        }

        /* Verify atoms in different fragments are cleanly separated */
        for (int i = 0; i < mol->num_atoms; i++) {
            for (int j = i + 1; j < mol->num_atoms; j++) {
                if (mol->fragment_ids[i] != mol->fragment_ids[j]) {
                    double d = point2d_distance(coords->coords_2d[i], coords->coords_2d[j]);
                    ASSERT_TRUE(d > opts.bond_length * 1.5);
                }
            }
        }
        mol_coords_free(coords);
        molecule_free(mol);
    }
}

TEST(bridged_macrocycles_and_large_molecules) {
    const char* tricky[] = {
        "C1C2CC3CC1CC(C2)C3",                                    /* adamantane */
        "C1CC2CCC1C2",                                           /* norbornane */
        "C12C3C4C1C5C2C3C45",                                    /* cubane */
        "C1COCCOCCOCCOCCOCCO1",                                  /* 18-crown-6 */
        "C1CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC1",                   /* 33-ring macrocycle */
        "FS(F)(F)(F)(F)F",                                       /* SF6 hypervalent */
        "ClP(Cl)(Cl)(Cl)Cl",                                     /* PCl5 hypervalent */
        "[Pt](N)(N)(Cl)Cl",                                      /* cisplatin */
        "C",                                                     /* methane */
        "[13C-]#N",                                              /* isotopic charged cyanide */
        "CN1CC[C@]23[C@@H]4Oc5c3c(C[C@@H]1[C@@H]2C=C[C@@H]4O)ccc5O", /* morphine */
        "c12c3c4c5c1c1c6c7c2c2c8c3c3c9c4c4c%10c5c5c1c1c6c6c%11c7c2c2c7c8c3c3c8c9c4c4c9c%10c5c5c1c1c6c6c%11c2c2c7c3c3c8c4c4c9c5c1c1c6c2c3c41", /* C60 */
        "CC(=O)O[C@H]1C(=O)[C@@]2(C)[C@@H](O)C[C@H]3OC[C@@]3(OC(C)=O)[C@H]2[C@H](OC(=O)c2ccccc2)[C@]2(O)C[C@H](OC(=O)[C@H](O)[C@@H](NC(=O)c3ccccc3)c3ccccc3)C(C)=C1C2(C)C", /* taxol */
        "CN[C@H](CC(C)C)C(=O)N[C@@H]1[C@H](O)c2ccc(Oc3cc4cc(Oc5ccc(cc5Cl)[C@@H](O)[C@@H]5NC(=O)[C@H](NC(=O)[C@@H]4NC(=O)[C@H](CC(N)=O)NC1=O)c1ccc(O)c(c1)-c1c(O)cc(O)cc1[C@H](NC5=O)C(=O)O)c3O[C@@H]1O[C@H](CO)[C@@H](O)[C@H](O)[C@H]1O[C@H]1C[C@](C)(N)[C@@H](O)[C@H](C)O1)c(Cl)c2" /* vancomycin */
    };

    for (size_t c = 0; c < sizeof(tricky) / sizeof(tricky[0]); c++) {
        molecule_t* mol = parse_canon_mol(tricky[c]);
        ASSERT_TRUE(mol != NULL);
        mol_coords_t* coords = coords2d_generate(mol, NULL);
        ASSERT_TRUE(coords != NULL);
        ASSERT_TRUE(coords->has_2d);

        for (int i = 0; i < mol->num_atoms; i++) {
            ASSERT_TRUE(isfinite(coords->coords_2d[i].x));
            ASSERT_TRUE(isfinite(coords->coords_2d[i].y));
        }

        /* No two atoms collapsed onto the exact same point */
        for (int i = 0; i < mol->num_atoms; i++) {
            for (int j = i + 1; j < mol->num_atoms; j++) {
                double d = point2d_distance(coords->coords_2d[i], coords->coords_2d[j]);
                ASSERT_TRUE(d > 0.10);
            }
        }
        mol_coords_free(coords);
        molecule_free(mol);
    }
}

/* ============================================================================
 * 5. All 118 Elements Table & O(1) Lookup
 * ============================================================================ */

TEST(all_118_elements_display_info) {
    for (int z = 1; z <= 118; z++) {
        const atom_display_info_t* info = atom_get_display_info((element_t)z);
        ASSERT_TRUE(info != NULL);
        ASSERT_EQ(info->element, z);
        ASSERT_TRUE(info->vdw_radius > 0.5 && info->vdw_radius < 4.0);
        ASSERT_TRUE(info->covalent_radius > 0.2 && info->covalent_radius < 3.0);
    }
}

/* ============================================================================
 * 6. Export Formats: PNG (Opaque + Transparent), SVG (Opaque + Transparent), JPEG
 * ============================================================================ */

static unsigned char* read_entire_file(const char* path, size_t* out_size) {
    FILE* fp = fopen(path, "rb");
    if (!fp) return NULL;
    fseek(fp, 0, SEEK_END);
    long sz = ftell(fp);
    fseek(fp, 0, SEEK_SET);
    if (sz <= 0) { fclose(fp); return NULL; }
    unsigned char* buf = malloc((size_t)sz + 1);
    if (!buf) { fclose(fp); return NULL; }
    size_t rd = fread(buf, 1, (size_t)sz, fp);
    buf[rd] = '\0';
    fclose(fp);
    if (out_size) *out_size = rd;
    return buf;
}

TEST(export_png_opaque_and_transparent) {
    char err[256] = "";
    const char* smi = "Cn1cnc2c1c(=O)n(C)c(=O)n2C"; /* caffeine */
    const char* f_opaque = "/tmp/cchem_test_opaque.png";
    const char* f_transp = "/tmp/cchem_test_transp.png";

    /* 1. Opaque PNG */
    depictor_options_t opts = DEPICTOR_OPTIONS_DEFAULT;
    opts.width = 256;
    opts.height = 256;
    opts.format = IMG_FORMAT_PNG;
    opts.transparent_background = false;
    ASSERT_EQ(depict_smiles(smi, f_opaque, &opts, err, sizeof(err)), CCHEM_OK);

    cairo_surface_t* s1 = cairo_image_surface_create_from_png(f_opaque);
    ASSERT_EQ(cairo_surface_status(s1), CAIRO_STATUS_SUCCESS);
    ASSERT_EQ(cairo_image_surface_get_width(s1), 256);
    ASSERT_EQ(cairo_image_surface_get_height(s1), 256);
    uint32_t* p1 = (uint32_t*)cairo_image_surface_get_data(s1);
    /* Top-left corner pixel must be opaque white (alpha = 0xFF) */
    ASSERT_EQ((p1[0] >> 24) & 0xFF, 0xFF);
    cairo_surface_destroy(s1);

    /* 2. Transparent PNG */
    opts.transparent_background = true;
    ASSERT_EQ(depict_smiles(smi, f_transp, &opts, err, sizeof(err)), CCHEM_OK);

    cairo_surface_t* s2 = cairo_image_surface_create_from_png(f_transp);
    ASSERT_EQ(cairo_surface_status(s2), CAIRO_STATUS_SUCCESS);
    uint32_t* p2 = (uint32_t*)cairo_image_surface_get_data(s2);
    int stride = cairo_image_surface_get_stride(s2) / 4;
    /* Top-left corner pixel must be fully transparent (alpha = 0x00) */
    ASSERT_EQ((p2[0] >> 24) & 0xFF, 0x00);
    /* And molecule foreground pixels must exist (alpha > 0) */
    int fg_pixels = 0;
    for (int y = 0; y < 256; y++) {
        for (int x = 0; x < 256; x++) {
            if (((p2[y * stride + x] >> 24) & 0xFF) > 0) fg_pixels++;
        }
    }
    ASSERT_TRUE(fg_pixels > 500);
    cairo_surface_destroy(s2);

    remove(f_opaque);
    remove(f_transp);
}

TEST(export_svg_opaque_and_transparent) {
    char err[256] = "";
    const char* smi = "N[C@@H](C)C(=O)O"; /* L-alanine */
    const char* f_svg_opaque = "/tmp/cchem_test_opaque.svg";
    const char* f_svg_transp = "/tmp/cchem_test_transp.svg";

    /* Auto-detect SVG even with NULL options! */
    ASSERT_EQ(depict_smiles(smi, f_svg_opaque, NULL, err, sizeof(err)), CCHEM_OK);
    size_t sz1 = 0;
    unsigned char* svg1 = read_entire_file(f_svg_opaque, &sz1);
    ASSERT_TRUE(svg1 != NULL && sz1 > 200);
    ASSERT_TRUE(strstr((char*)svg1, "<svg") != NULL);
    ASSERT_TRUE(strstr((char*)svg1, "</svg>") != NULL);
    /* Opaque white background should emit white rect fill */
    ASSERT_TRUE(strstr((char*)svg1, "rgb(100%,100%,100%)") != NULL ||
                strstr((char*)svg1, "rgb(100%, 100%, 100%)") != NULL ||
                strstr((char*)svg1, "#ffffff") != NULL);
    free(svg1);

    /* Transparent SVG: must NOT paint opaque white background rect */
    depictor_options_t opts = DEPICTOR_OPTIONS_DEFAULT;
    opts.transparent_background = true;
    ASSERT_EQ(depict_smiles(smi, f_svg_transp, &opts, err, sizeof(err)), CCHEM_OK);
    size_t sz2 = 0;
    unsigned char* svg2 = read_entire_file(f_svg_transp, &sz2);
    ASSERT_TRUE(svg2 != NULL && sz2 > 200);
    ASSERT_TRUE(strstr((char*)svg2, "<svg") != NULL);
    ASSERT_TRUE(strstr((char*)svg2, "</svg>") != NULL);
    ASSERT_TRUE(strstr((char*)svg2, "rgb(100%,100%,100%)") == NULL);
    ASSERT_TRUE(strstr((char*)svg2, "rgb(100%, 100%, 100%)") == NULL);
    free(svg2);

    remove(f_svg_opaque);
    remove(f_svg_transp);
}

TEST(export_native_jpeg_and_validation) {
    char err[256] = "";
    const char* f_jpg = "/tmp/cchem_test_native.jpg";

    depictor_options_t opts = DEPICTOR_OPTIONS_DEFAULT;
    opts.width = 256;
    opts.height = 256;
    opts.format = IMG_FORMAT_JPEG;
    ASSERT_EQ(depict_smiles("c1ccccc1", f_jpg, &opts, err, sizeof(err)), CCHEM_OK);

    size_t sz = 0;
    unsigned char* data = read_entire_file(f_jpg, &sz);
    ASSERT_TRUE(data != NULL && sz > 500);
    ASSERT_EQ(data[0], 0xFF);
    ASSERT_EQ(data[1], 0xD8); /* JPEG SOI */
    ASSERT_EQ(data[sz - 2], 0xFF);
    ASSERT_EQ(data[sz - 1], 0xD9); /* JPEG EOI */
    free(data);
    remove(f_jpg);

    /* Transparent + JPEG must cleanly reject */
    opts.transparent_background = true;
    ASSERT_EQ(depict_smiles("c1ccccc1", f_jpg, &opts, err, sizeof(err)), CCHEM_ERROR_INVALID_INPUT);
}

TEST(export_colored_wireframe_and_bridgehead_h) {
    char err[256] = "";
    const char* cases[] = {
        "C1C2CC3CC1CC(C2)C3",                                       /* adamantane template */
        "C1CC2CCC1C2",                                              /* norbornane template */
        "C12C3C4C1C5C2C3C45",                                       /* cubane template */
        "C1CN2CCC1CC2",                                             /* quinuclidine template */
        "CN1C2CCC1CCC2",                                            /* tropane template */
        "CN1CC[C@]23[C@@H]4Oc5c3c(C[C@@H]1[C@@H]2C=C[C@@H]4O)ccc5O",/* morphine bridgehead H */
        "CC(=O)O[C@H]1C(=O)[C@@]2(C)[C@@H](O)C[C@H]3OC[C@@]3(OC(C)=O)[C@H]2[C@H](OC(=O)c2ccccc2)[C@]2(O)C[C@H](OC(=O)[C@H](O)[C@@H](NC(=O)c3ccccc3)c3ccccc3)C(C)=C1C2(C)C" /* taxol */
    };
    const char* f_png = "/tmp/cchem_test_v3_colored.png";
    depictor_options_t opts = DEPICTOR_OPTIONS_DEFAULT;
    opts.width = 320;
    opts.height = 320;
    opts.colored_atoms = true;
    opts.transparent_background = true;

    for (size_t i = 0; i < sizeof(cases) / sizeof(cases[0]); i++) {
        ASSERT_EQ(depict_smiles(cases[i], f_png, &opts, err, sizeof(err)), CCHEM_OK);

        /* Verify rendered molecule occupies a real 2D bounding box (never flattened) */
        cairo_surface_t* s = cairo_image_surface_create_from_png(f_png);
        ASSERT_EQ(cairo_surface_status(s), CAIRO_STATUS_SUCCESS);
        uint32_t* px = (uint32_t*)cairo_image_surface_get_data(s);
        int stride = cairo_image_surface_get_stride(s) / 4;
        int minx = 320, maxx = -1, miny = 320, maxy = -1;
        for (int y = 0; y < 320; y++) {
            for (int x = 0; x < 320; x++) {
                if (((px[y * stride + x] >> 24) & 0xFF) > 20) {
                    if (x < minx) minx = x;
                    if (x > maxx) maxx = x;
                    if (y < miny) miny = y;
                    if (y > maxy) maxy = y;
                }
            }
        }
        cairo_surface_destroy(s);
        ASSERT_TRUE((maxx - minx) > 60);
        ASSERT_TRUE((maxy - miny) > 60);
    }
    remove(f_png);
}

/* ============================================================================
 * 7. MMFF94 Analytical vs Numerical Gradient Parity
 * ============================================================================ */

TEST(mmff94_analytical_gradient_accuracy) {
    molecule_t* mol = parse_canon_mol("CC(=O)NC1=CC=C(O)C=C1"); /* acetaminophen */
    ASSERT_TRUE(mol != NULL);
    mol_coords_t* coords = coords3d_generate(mol, NULL);
    ASSERT_TRUE(coords != NULL);

    mmff94_context_t* ctx = mmff94_context_create(mol);
    ASSERT_TRUE(ctx != NULL);
    ASSERT_EQ(mmff94_assign_types(mol, ctx), CCHEM_OK);
    ASSERT_EQ(mmff94_compute_charges(mol, ctx), CCHEM_OK);

    int n = mol->num_atoms;
    double* gx = calloc((size_t)n, sizeof(double));
    double* gy = calloc((size_t)n, sizeof(double));
    double* gz = calloc((size_t)n, sizeof(double));
    ASSERT_TRUE(gx && gy && gz);

    /* Perturb slightly off minimum so gradients are non-trivial */
    for (int i = 0; i < n; i++) {
        coords->coords_3d[i].x += 0.05 * sin((double)(i + 1));
        coords->coords_3d[i].y += 0.05 * cos((double)(i + 2));
        coords->coords_3d[i].z += 0.05 * sin((double)(i + 3));
    }

    mmff94_calc_energy(mol, ctx, coords, gx, gy, gz);

    const double h = 1e-6;
    double max_err = 0.0;
    for (int i = 0; i < n; i++) {
        double* cptr[3] = {&coords->coords_3d[i].x, &coords->coords_3d[i].y, &coords->coords_3d[i].z};
        double anal[3]  = {gx[i], gy[i], gz[i]};
        for (int axis = 0; axis < 3; axis++) {
            double orig = *cptr[axis];
            *cptr[axis] = orig + h;
            double ep = mmff94_calc_energy(mol, ctx, coords, NULL, NULL, NULL);
            *cptr[axis] = orig - h;
            double em = mmff94_calc_energy(mol, ctx, coords, NULL, NULL, NULL);
            *cptr[axis] = orig;
            double num = (ep - em) / (2.0 * h);
            double err = fabs(num - anal[axis]) / fmax(1.0, fabs(num));
            if (err > max_err) max_err = err;
        }
    }
    ASSERT_TRUE(max_err < 1e-4);

    free(gx); free(gy); free(gz);
    mmff94_context_free(ctx);
    mol_coords_free(coords);
    molecule_free(mol);
}

/* ============================================================================
 * 8. In-Process Performance Benchmark
 * ============================================================================ */

static void run_benchmarks(void) {
    printf("\nPerformance Benchmarks (ARM NEON = %s):\n",
#if (defined(__ARM_NEON) || defined(__aarch64__)) && !defined(CCHEM_DEPICTOR_DISABLE_NEON)
           "ENABLED"
#else
           "SCALAR"
#endif
    );

    struct { const char* name; const char* smi; int iters_2d; int iters_3d; } bench[] = {
        {"benzene (6)",     "c1ccccc1", 500, 100},
        {"caffeine (14)",   "Cn1cnc2c1c(=O)n(C)c(=O)n2C", 500, 50},
        {"morphine (21)",   "CN1CC[C@]23[C@@H]4Oc5c3c(C[C@@H]1[C@@H]2C=C[C@@H]4O)ccc5O", 200, 20},
        {"C60 (60)",        "c12c3c4c5c1c1c6c7c2c2c8c3c3c9c4c4c%10c5c5c1c1c6c6c%11c7c2c2c7c8c3c3c8c9c4c4c9c%10c5c5c1c1c6c6c%11c2c2c7c3c3c8c4c4c9c5c1c1c6c2c3c41", 50, 5},
        {"taxol (62)",      "CC(=O)O[C@H]1C(=O)[C@@]2(C)[C@@H](O)C[C@H]3OC[C@@]3(OC(C)=O)[C@H]2[C@H](OC(=O)c2ccccc2)[C@]2(O)C[C@H](OC(=O)[C@H](O)[C@@H](NC(=O)c3ccccc3)c3ccccc3)C(C)=C1C2(C)C", 100, 10},
        {"vancomycin (101)","CN[C@H](CC(C)C)C(=O)N[C@@H]1[C@H](O)c2ccc(Oc3cc4cc(Oc5ccc(cc5Cl)[C@@H](O)[C@@H]5NC(=O)[C@H](NC(=O)[C@@H]4NC(=O)[C@H](CC(N)=O)NC1=O)c1ccc(O)c(c1)-c1c(O)cc(O)cc1[C@H](NC5=O)C(=O)O)c3O[C@@H]1O[C@H](CO)[C@@H](O)[C@H](O)[C@H]1O[C@H]1C[C@](C)(N)[C@@H](O)[C@H](C)O1)c(Cl)c2", 50, 5}
    };

    for (size_t i = 0; i < sizeof(bench) / sizeof(bench[0]); i++) {
        molecule_t* mol = parse_canon_mol(bench[i].smi);
        if (!mol) continue;

        double t0 = now_ms();
        for (int k = 0; k < bench[i].iters_2d; k++) {
            mol_coords_t* c2 = coords2d_generate(mol, NULL);
            mol_coords_free(c2);
        }
        double ms_2d = (now_ms() - t0) / bench[i].iters_2d;

        t0 = now_ms();
        for (int k = 0; k < bench[i].iters_3d; k++) {
            mol_coords_t* c3 = coords3d_generate(mol, NULL);
            mol_coords_free(c3);
        }
        double ms_3d = (now_ms() - t0) / bench[i].iters_3d;

        printf("  %-18s : 2D layout = %6.3f ms  |  3D MMFF94 = %7.3f ms\n",
               bench[i].name, ms_2d, ms_3d);
        molecule_free(mol);
    }

    /* Surface polarity & full PNG/SVG export benchmark on morphine & taxol */
    depictor_options_t surf_opts = DEPICTOR_OPTIONS_DEFAULT;
    surf_opts.width = 600; surf_opts.height = 600;
    surf_opts.render_style = RENDER_STYLE_SURFACE;
    surf_opts.surface_color = SURFACE_COLOR_POLARITY;
    surf_opts.transparent_background = true;

    molecule_t* morph = parse_canon_mol(bench[2].smi);
    molecule_t* taxol = parse_canon_mol(bench[4].smi);
    if (morph && taxol) {
        double t0 = now_ms();
        for (int k = 0; k < 10; k++) {
            depict_molecule(morph, "/tmp/cchem_bench_surf.png", &surf_opts);
        }
        printf("  Surface polarity morphine (600x600 transparent PNG) : %6.2f ms\n",
               (now_ms() - t0) / 10.0);

        t0 = now_ms();
        for (int k = 0; k < 5; k++) {
            depict_molecule(taxol, "/tmp/cchem_bench_surf.png", &surf_opts);
        }
        printf("  Surface polarity taxol    (600x600 transparent PNG) : %6.2f ms\n",
               (now_ms() - t0) / 5.0);

        depictor_options_t svg_opts = DEPICTOR_OPTIONS_DEFAULT;
        svg_opts.transparent_background = true;
        t0 = now_ms();
        for (int k = 0; k < 20; k++) {
            depict_molecule(taxol, "/tmp/cchem_bench_taxol.svg", &svg_opts);
        }
        printf("  2D transparent SVG taxol  (800x800)                 : %6.2f ms\n",
               (now_ms() - t0) / 20.0);

        depictor_options_t png_opts = DEPICTOR_OPTIONS_DEFAULT;
        png_opts.transparent_background = true;
        t0 = now_ms();
        for (int k = 0; k < 20; k++) {
            depict_molecule(taxol, "/tmp/cchem_bench_taxol.png", &png_opts);
        }
        printf("  2D transparent PNG taxol  (800x800)                 : %6.2f ms\n",
               (now_ms() - t0) / 20.0);

        remove("/tmp/cchem_bench_surf.png");
        remove("/tmp/cchem_bench_taxol.svg");
        remove("/tmp/cchem_bench_taxol.png");
    }
    molecule_free(morph);
    molecule_free(taxol);
}

int main(void) {
    printf("Depictor Accuracy, Export & NEON Benchmark Suite\n");
    printf("================================================\n\n");

    RUN_TEST(kekulization_atypical_aromatics);
    RUN_TEST(ez_double_bond_stereochemistry);
    RUN_TEST(tetrahedral_wedge_dash_roundtrip);
    RUN_TEST(linear_sp_geometry);
    RUN_TEST(disconnected_salts_and_mixtures);
    RUN_TEST(bridged_macrocycles_and_large_molecules);
    RUN_TEST(all_118_elements_display_info);
    RUN_TEST(export_png_opaque_and_transparent);
    RUN_TEST(export_svg_opaque_and_transparent);
    RUN_TEST(export_native_jpeg_and_validation);
    RUN_TEST(export_colored_wireframe_and_bridgehead_h);
    RUN_TEST(mmff94_analytical_gradient_accuracy);

    run_benchmarks();

    printf("\n================================================\n");
    printf("Results: %d passed, %d failed\n", tests_passed, tests_failed);
    return tests_failed > 0 ? 1 : 0;
}
