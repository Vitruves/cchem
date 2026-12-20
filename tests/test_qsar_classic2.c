#include "cchem/cchem.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static int tests_run = 0;
static int tests_passed = 0;

#define ASSERT(cond, msg) do { \
    tests_run++; \
    if (!(cond)) { \
        fprintf(stderr, "FAIL [%s:%d]: %s\n", __FILE__, __LINE__, msg); \
        return 1; \
    } \
    tests_passed++; \
} while (0)

#define ASSERT_NEAR(a, b, tol, msg) do { \
    double _a = (a), _b = (b), _t = (tol); \
    tests_run++; \
    if (!isfinite(_a) || fabs(_a - _b) > _t) { \
        fprintf(stderr, "FAIL [%s:%d]: %s (got %.8f, expected %.8f +/- %.8f)\n", \
                __FILE__, __LINE__, msg, _a, _b, _t); \
        return 1; \
    } \
    tests_passed++; \
} while (0)

static const char* Q2_NAMES[] = {
    "MPC2", "MPC3", "MPC4", "MPC5", "MPC6", "MPC7", "MPC8", "TMPC8",
    "piPC1", "piPC2", "piPC3", "piPC4", "piPC5", "piPC6", "piPC7", "piPC8", "TpiPC8",
    "MIC0", "MIC1", "MIC2", "ZMIC0", "ZMIC1", "ZMIC2", "BIC0", "BIC1", "BIC2",
    "VE1_A", "VE2_A", "VR1_A", "VR2_A",
    "VE1_D", "VE2_D", "VR1_D", "VR2_D",
    "VE1_DzZ", "VE2_DzZ", "VR1_DzZ", "VR2_DzZ",
};

static const int NUM_Q2 = (int)(sizeof(Q2_NAMES) / sizeof(Q2_NAMES[0]));

static molecule_t* parse_mol(const char* smiles) {
    molecule_t* mol = molecule_create();
    if (!mol) return NULL;
    char err[256] = {0};
    if (smiles_to_molecule_reuse(mol, smiles, err, sizeof(err)) != CCHEM_OK) {
        fprintf(stderr, "SMILES parse failed for '%s': %s\n", smiles, err);
        molecule_free(mol);
        return NULL;
    }
    return mol;
}

static double get_d(const molecule_t* mol, const char* name) {
    descriptor_value_t v = {0};
    if (descriptor_compute(mol, name, &v) != CCHEM_OK) return NAN;
    return v.d;
}

static int64_t get_i(const molecule_t* mol, const char* name) {
    descriptor_value_t v = {0};
    if (descriptor_compute(mol, name, &v) != CCHEM_OK) return -999999;
    return v.i;
}

static int test_registry_and_empty(void) {
    for (int i = 0; i < NUM_Q2; i++) {
        ASSERT(descriptor_get(Q2_NAMES[i]) != NULL, Q2_NAMES[i]);
    }
    molecule_t* empty = molecule_create();
    ASSERT(empty != NULL, "empty molecule");
    descriptor_value_t vals[38];
    ASSERT(descriptors_compute_batch(empty, Q2_NAMES, NUM_Q2, vals) == CCHEM_OK, "empty batch ok");
    for (int i = 0; i < NUM_Q2; i++) {
        const descriptor_def_t* def = descriptor_get(Q2_NAMES[i]);
        if (def->value_type == DESC_VALUE_DOUBLE) {
            ASSERT(isfinite(vals[i].d), "empty finite");
            ASSERT_NEAR(vals[i].d, 0.0, 1e-12, "empty == 0");
        } else {
            ASSERT(vals[i].i == 0, "empty int == 0");
        }
    }
    molecule_free(empty);
    return 0;
}

static int test_exact_analytical_values(void) {
    /* Benzene: exact paths, Basak BIC0, and uniform leading eigenvector 1/sqrt(6) */
    molecule_t* bnz = parse_mol("c1ccccc1");
    ASSERT(bnz != NULL, "parse benzene");
    ASSERT(get_i(bnz, "MPC2") == 6, "benzene MPC2 == 6");
    ASSERT(get_i(bnz, "MPC5") == 6, "benzene MPC5 == 6");
    ASSERT(get_i(bnz, "MPC6") == 0, "benzene MPC6 == 0");
    ASSERT(get_i(bnz, "TMPC8") == 36, "benzene TMPC8 == 36");
    ASSERT_NEAR(get_d(bnz, "piPC1"), log(10.0), 1e-9, "benzene piPC1 == log(10)");
    ASSERT_NEAR(get_d(bnz, "piPC2"), log(14.5), 1e-9, "benzene piPC2 == log(14.5)");
    ASSERT_NEAR(get_d(bnz, "BIC0"), 1.0 / log2(15.0), 1e-9, "benzene BIC0 == 1/log2(15)");

    double s6 = sqrt(6.0);
    ASSERT_NEAR(get_d(bnz, "VE1_A"), s6, 1e-6, "benzene VE1_A == sqrt(6)");
    ASSERT_NEAR(get_d(bnz, "VE2_A"), 1.0 / s6, 1e-6, "benzene VE2_A == 1/sqrt(6)");
    ASSERT_NEAR(get_d(bnz, "VR1_A"), 6.0 * s6, 1e-5, "benzene VR1_A == 6*sqrt(6)");
    ASSERT_NEAR(get_d(bnz, "VR2_A"), s6, 1e-6, "benzene VR2_A == sqrt(6)");
    ASSERT_NEAR(get_d(bnz, "VE1_D"), s6, 1e-6, "benzene VE1_D == sqrt(6)");
    ASSERT_NEAR(get_d(bnz, "VR1_D"), 6.0 * s6, 1e-5, "benzene VR1_D == 6*sqrt(6)");
    ASSERT_NEAR(get_d(bnz, "VE1_DzZ"), s6, 1e-6, "benzene VE1_DzZ == sqrt(6)");
    ASSERT_NEAR(get_d(bnz, "VR1_DzZ"), 6.0 * s6, 1e-5, "benzene VR1_DzZ == 6*sqrt(6)");
    molecule_free(bnz);

    molecule_t* furan = parse_mol("c1ccoc1");
    ASSERT(furan != NULL, "furan");
    double ic0 = (8.*log2(9./4.) + log2(9.))/9.;
    ASSERT_NEAR(get_d(furan, "BIC0"), ic0/log2(11.), 1e-12, "nine edges plus two pi bonds");
    molecule_free(furan);

    /* Butane: exact simple paths */
    molecule_t* p4 = parse_mol("CCCC");
    ASSERT(p4 != NULL, "parse butane");
    ASSERT(get_i(p4, "MPC2") == 2, "P4 MPC2 == 2");
    ASSERT(get_i(p4, "MPC3") == 1, "P4 MPC3 == 1");
    ASSERT(get_i(p4, "MPC4") == 0, "P4 MPC4 == 0");
    ASSERT(get_i(p4, "TMPC8") == 10, "P4 TMPC8 == 10");
    molecule_free(p4);

    return 0;
}

static int test_complete_paths(void) {
    /* A depth-four tree with six children per internal vertex. The
     * diameter is eight, so TMPC8 includes every unordered vertex pair. */
    molecule_t* tree = molecule_create();
    ASSERT(tree != NULL, "tree");
    const int n = 1 + 6 + 36 + 216 + 1296;
    for (int i = 0; i < n; i++) {
        ASSERT(molecule_add_atom(tree, ELEM_Fe) == i, "add vertex");
        if (i) ASSERT(molecule_add_bond(tree, (i-1)/6, i, BOND_SINGLE) >= 0, "tree edge");
    }
    const char* names[] = {"MPC2", "PathCount2", "MPC8", "TMPC8", "TpiPC8"};
    descriptor_value_t v[5];
    ASSERT(descriptors_compute_batch(tree, names, 5, v) == CCHEM_OK, "enumerate tree");
    ASSERT(v[0].i == 5433 && v[1].d == 5433., "length two from degrees");
    ASSERT(v[2].i == 15*216*216, "leaf pairs across two root branches");
    ASSERT(v[3].i == n*(n+1)/2, "one path per pair and one per vertex");
    ASSERT_NEAR(v[4].d, log1p((double)v[3].i), 1e-12, "single-bond path weights");
    molecule_free(tree);

    /* Overly dense artificial graph. A truncated enumeration must never
     * appear as a successful integer count or a finite floating count. */
    molecule_t* dense = molecule_create();
    ASSERT(dense != NULL, "dense graph");
    for (int i = 0; i < 20; i++) ASSERT(molecule_add_atom(dense, ELEM_Fe) == i, "add vertex");
    for (int i = 0; i < 10; i++)
        for (int j = 10; j < 20; j++)
            ASSERT(molecule_add_bond(dense, i, j, BOND_SINGLE) >= 0, "dense edge");
    ASSERT(descriptor_compute(dense, "TMPC8", v) != CCHEM_OK, "incomplete path count");
    ASSERT(isnan(get_d(dense, "PathCount7")), "incomplete path count missing");
    /* Each root has 90 length-two trails, all roots are equivalent. */
    ASSERT_NEAR(get_d(dense, "MIC2"), 0., 0., "one class, >64 trails per atom");
    molecule_free(dense);
    return 0;
}

static int test_class_weights(void) {
    const char* names[] = {"MIC0", "MIC1", "MIC2", "ZMIC0", "ZMIC1", "ZMIC2", "BIC0", "BIC1", "BIC2"};
    const char* forms[] = {"[13CH3]C", "C[13CH3]", "[H]C([H])([H])[13C]([H])([H])[H]"};
    double c = -0.25 * log2(0.25), h = -0.75 * log2(0.75);
    for (int i = 0; i < 3; i++) {
        molecule_t* mol = parse_mol(forms[i]);
        ASSERT(mol != NULL, "labelled ethane");
        descriptor_value_t v[9];
        ASSERT(descriptors_compute_batch(mol, names, 9, v) == CCHEM_OK, "information indices");
        for (int k = 0; k < 3; k++) {
            ASSERT_NEAR(v[k].d, (12.011 + 13.00335484)*0.5*c + 1.008*h, 1e-12, "mean C mass");
            ASSERT_NEAR(v[k+3].d, 12*c + 6*h, 1e-12, "class size times atomic number");
            ASSERT_NEAR(v[k+6].d, (c+h)/log2(7.), 1e-12, "seven single bonds");
        }
        molecule_free(mol);
    }
    return 0;
}

static int test_separate_components(void) {
    /* A triangle has spectral radius two in each matrix. The ethane
     * block has radius one and must contribute exactly zero to VR. */
    const char* names[] = {"VR1_A", "VR1_D", "VR1_DzZ", "VE1_A", "VE1_D", "VE1_DzZ"};
    molecule_t* mixed = parse_mol("C1CC1.CC");
    ASSERT(mixed, "triangle and isolated edge");
    descriptor_value_t v[6];
    ASSERT(descriptors_compute_batch(mixed, names, 6, v) == CCHEM_OK, "component batch");
    for (int k = 0; k < 6; k++) {
        double expected = (k < 3 ? 3. : 1.) * sqrt(3.);
        ASSERT_NEAR(v[k].d, expected, 1e-12, names[k]);
        ASSERT_NEAR(get_d(mixed, names[k]), expected, 1e-12, names[k]);
    }
    molecule_free(mixed);

    /* Two regular components of equal degree give a uniform vector. */
    molecule_t* rings = parse_mol("C1CC1.C1CCC1");
    ASSERT(rings, "separate cycles");
    ASSERT_NEAR(get_d(rings, "MaxEigenvectorCentrality"), 1./sqrt(7.), 1e-12, "equal cycles");
    ASSERT_NEAR(get_d(rings, "VE1_A"), sqrt(7.), 1e-12, "sum on equal cycles");
    ASSERT_NEAR(get_d(rings, "VR1_A"), 7.*sqrt(7.), 1e-12, "all seven cycle bonds");
    molecule_free(rings);

    /* The 4-leaf star and triangle tie at two but are not both regular.
     * Projecting ones gives weights 1.5 at the center, .75 on each
     * leaf and 1 on each triangle vertex before normalization. */
    molecule_t* star = parse_mol("CC(C)(C)C.C1CC1");
    ASSERT(star, "star and triangle");
    ASSERT_NEAR(get_d(star, "MaxEigenvectorCentrality"), 1.5/sqrt(7.5), 1e-12, "tied radii");
    ASSERT_NEAR(get_d(star, "VE1_A"), sqrt(7.5), 1e-12, "projection onto both blocks");
    molecule_free(star);
    return 0;
}

static int test_batch_and_all_consistency(void) {
    const char* smis[] = {
        "Cn1cnc2c1c(=O)n(c(=O)n2C)C",
        "CC(C)Cc1ccc(C(C)C(=O)O)cc1",
        "CN(C)CCCN1c2ccccc2Sc2ccc(Cl)cc21",
        "CC(=O)[O-].[Na+]",
        "CCC.CC",
        "C.CCC.C(C)C",
    };
    int nm = (int)(sizeof(smis) / sizeof(smis[0]));
    const char** all_names = malloc((size_t)MAX_DESCRIPTORS * sizeof(*all_names));
    descriptor_value_t* all_vals = malloc((size_t)MAX_DESCRIPTORS * sizeof(*all_vals));
    ASSERT(all_names && all_vals, "alloc buffers");

    for (int m = 0; m < nm; m++) {
        molecule_t* mol = parse_mol(smis[m]);
        ASSERT(mol != NULL, "parse mol");

        descriptor_value_t fwd[38], rev[38];
        const char* rev_names[38];
        for (int i = 0; i < NUM_Q2; i++) rev_names[i] = Q2_NAMES[NUM_Q2 - 1 - i];

        ASSERT(descriptors_compute_batch(mol, Q2_NAMES, NUM_Q2, fwd) == CCHEM_OK, "fwd batch");
        ASSERT(descriptors_compute_batch(mol, rev_names, NUM_Q2, rev) == CCHEM_OK, "rev batch");
        int all_count = descriptors_compute_all(mol, all_names, all_vals, MAX_DESCRIPTORS);
        ASSERT(all_count >= NUM_Q2, "compute_all ok");

        for (int i = 0; i < NUM_Q2; i++) {
            const descriptor_def_t* def = descriptor_get(Q2_NAMES[i]);
            descriptor_value_t single = {0};
            ASSERT(descriptor_compute(mol, Q2_NAMES[i], &single) == CCHEM_OK, "single ok");
            descriptor_value_t rv = rev[NUM_Q2 - 1 - i];
            const descriptor_value_t* av = NULL;
            for (int k = 0; k < all_count; k++) {
                if (strcmp(all_names[k], Q2_NAMES[i]) == 0) {
                    av = &all_vals[k];
                    break;
                }
            }
            ASSERT(av != NULL, "present in compute_all");
            if (def->value_type == DESC_VALUE_DOUBLE) {
                ASSERT_NEAR(fwd[i].d, single.d, 1e-11, "fwd == single");
                ASSERT_NEAR(rv.d, single.d, 1e-11, "rev == single");
                ASSERT_NEAR(av->d, single.d, 1e-11, "all == single");
            } else {
                ASSERT(fwd[i].i == single.i, "fwd == single int");
                ASSERT(rv.i == single.i, "rev == single int");
                ASSERT(av->i == single.i, "all == single int");
            }
        }
        molecule_free(mol);
    }

    free(all_names);
    free(all_vals);
    return 0;
}

int main(void) {
    descriptors_init();
    int rc = 0;
    if (test_registry_and_empty() != 0) rc = 1;
    if (rc == 0 && test_exact_analytical_values() != 0) rc = 1;
    if (rc == 0 && test_complete_paths() != 0) rc = 1;
    if (rc == 0 && test_class_weights() != 0) rc = 1;
    if (rc == 0 && test_separate_components() != 0) rc = 1;
    if (rc == 0 && test_batch_and_all_consistency() != 0) rc = 1;
    descriptors_cleanup();
    if (rc == 0) {
        printf("test_qsar_classic2: %d/%d assertions passed\n", tests_passed, tests_run);
    }
    return rc;
}
