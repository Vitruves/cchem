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

static const char* QC_NAMES[] = {
    "GGI1", "GGI2", "GGI3", "GGI4", "GGI5", "GGI6", "GGI7", "GGI8", "GGI9", "GGI10",
    "JGI1", "JGI2", "JGI3", "JGI4", "JGI5", "JGI6", "JGI7", "JGI8", "JGI9", "JGI10",
    "JGT10",
    "MDEC_11", "MDEC_12", "MDEC_13", "MDEC_14", "MDEC_22", "MDEC_23", "MDEC_24",
    "MDEC_33", "MDEC_34", "MDEC_44",
    "MDEO_11", "MDEO_12", "MDEO_22",
    "MDEN_11", "MDEN_12", "MDEN_13", "MDEN_22", "MDEN_23", "MDEN_33",
    "SpMax_DzZ", "SpAbs_DzZ", "SpAD_DzZ", "SpMAD_DzZ", "SpDiam_DzZ",
    "SpMax_Dzp", "SpAbs_Dzp", "SpMax_Dzse", "SpAbs_Dzse",
    "SpMax_D", "SpAbs_D", "SpAD_D", "SpMAD_D", "SpDiam_D",
    "SpAD_A", "SpMAD_A", "SpDiam_A",
};

static const int NUM_QC = (int)(sizeof(QC_NAMES) / sizeof(QC_NAMES[0]));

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

static int test_registry_and_empty(void) {
    for (int i = 0; i < NUM_QC; i++) {
        ASSERT(descriptor_get(QC_NAMES[i]) != NULL, QC_NAMES[i]);
    }
    molecule_t* empty = molecule_create();
    ASSERT(empty != NULL, "empty molecule");
    descriptor_value_t vals[57];
    ASSERT(descriptors_compute_batch(empty, QC_NAMES, NUM_QC, vals) == CCHEM_OK, "empty batch ok");
    for (int i = 0; i < NUM_QC; i++) {
        ASSERT(isfinite(vals[i].d), "empty finite");
        ASSERT_NEAR(vals[i].d, 0.0, 1e-12, "empty == 0");
    }
    molecule_free(empty);
    return 0;
}

static int test_exact_analytical_values(void) {
    /* Benzene: vertex-transitive -> GGI/JGI == 0; exact A, D, and Barysz spectra */
    molecule_t* bnz = parse_mol("c1ccccc1");
    ASSERT(bnz != NULL, "parse benzene");
    ASSERT_NEAR(get_d(bnz, "GGI1"), 0.0, 1e-12, "benzene GGI1 == 0");
    ASSERT_NEAR(get_d(bnz, "JGT10"), 0.0, 1e-12, "benzene JGT10 == 0");
    ASSERT_NEAR(get_d(bnz, "SpDiam_A"), 4.0, 1e-6, "benzene SpDiam_A == 4");
    ASSERT_NEAR(get_d(bnz, "SpAD_A"), 8.0, 1e-6, "benzene SpAD_A == 8");
    ASSERT_NEAR(get_d(bnz, "SpMAD_A"), 8.0 / 6.0, 1e-6, "benzene SpMAD_A == 4/3");
    ASSERT_NEAR(get_d(bnz, "SpMax_D"), 9.0, 1e-6, "benzene SpMax_D == 9");
    ASSERT_NEAR(get_d(bnz, "SpAbs_D"), 18.0, 1e-6, "benzene SpAbs_D == 18");
    ASSERT_NEAR(get_d(bnz, "SpDiam_D"), 13.0, 1e-6, "benzene SpDiam_D == 13");
    ASSERT_NEAR(get_d(bnz, "SpMax_DzZ"), 6.0, 1e-6, "benzene SpMax_DzZ == 6");
    ASSERT_NEAR(get_d(bnz, "SpAbs_DzZ"), 12.0, 1e-6, "benzene SpAbs_DzZ == 12");
    ASSERT_NEAR(get_d(bnz, "SpDiam_DzZ"), 26.0 / 3.0, 1e-6, "benzene SpDiam_DzZ == 26/3");
    molecule_free(bnz);

    /* Isobutane (star S4): exact Galvez & MDE */
    molecule_t* s4 = parse_mol("CC(C)C");
    ASSERT(s4 != NULL, "parse isobutane");
    ASSERT_NEAR(get_d(s4, "GGI1"), 1.5, 1e-9, "S4 GGI1 == 1.5");
    ASSERT_NEAR(get_d(s4, "JGI1"), 0.5, 1e-9, "S4 JGI1 == 0.5");
    ASSERT_NEAR(get_d(s4, "GGI2"), 0.0, 1e-9, "S4 GGI2 == 0");
    ASSERT_NEAR(get_d(s4, "JGT10"), 0.5, 1e-9, "S4 JGT10 == 0.5");
    ASSERT_NEAR(get_d(s4, "MDEC_11"), 1.5, 1e-9, "S4 MDEC_11 == 1.5");
    ASSERT_NEAR(get_d(s4, "MDEC_13"), 3.0, 1e-9, "S4 MDEC_13 == 3.0");
    molecule_free(s4);

    /* Butane (P4): exact MDE */
    molecule_t* p4 = parse_mol("CCCC");
    ASSERT(p4 != NULL, "parse butane");
    ASSERT_NEAR(get_d(p4, "MDEC_11"), 1.0 / 3.0, 1e-9, "P4 MDEC_11 == 1/3");
    ASSERT_NEAR(get_d(p4, "MDEC_22"), 1.0, 1e-9, "P4 MDEC_22 == 1");
    ASSERT_NEAR(get_d(p4, "MDEC_12"), 2.0 * sqrt(2.0), 1e-9, "P4 MDEC_12 == 2*sqrt(2)");
    molecule_free(p4);

    /* A missing Sanderson parameter leaves the other matrices intact. */
    molecule_t* he = parse_mol("[He]");
    ASSERT(he, "helium");
    const char* names[] = {"SpAbs_Dzse", "SpMax_Dzp", "SpMax_DzZ", "SpMax_Dzse"};
    descriptor_value_t v[4];
    ASSERT(descriptors_compute_batch(he, names, 4, v) == CCHEM_OK, "partial coverage");
    ASSERT(isnan(v[0].d) && isnan(v[3].d), "undefined Sanderson matrix");
    ASSERT_NEAR(v[1].d, 1. - 1.67/.2050522, 1e-12, "helium polarizability");
    ASSERT_NEAR(v[2].d, -2., 1e-12, "helium Z");
    molecule_free(he);

    molecule_t* dummy = parse_mol("[3*]CC");
    ASSERT(dummy, "attachment");
    ASSERT(isnan(get_d(dummy, "SpMax_DzZ")), "attachment without Z");
    ASSERT(isnan(get_d(dummy, "VE1_DzZ")), "attachment without Z vector");
    ASSERT_NEAR(get_d(dummy, "SpDiam_A"), 2.*sqrt(2.), 1e-12, "attachment in topology");
    molecule_free(dummy);

    return 0;
}

static int test_batch_and_all_consistency(void) {
    const char* smis[] = {
        "Cn1cnc2c1c(=O)n(c(=O)n2C)C",
        "CC(C)Cc1ccc(C(C)C(=O)O)cc1",
        "CN(C)CCCN1c2ccccc2Sc2ccc(Cl)cc21",
        "CC(=O)[O-].[Na+]",
    };
    int nm = (int)(sizeof(smis) / sizeof(smis[0]));
    const char** all_names = malloc((size_t)MAX_DESCRIPTORS * sizeof(*all_names));
    descriptor_value_t* all_vals = malloc((size_t)MAX_DESCRIPTORS * sizeof(*all_vals));
    ASSERT(all_names && all_vals, "alloc buffers");

    for (int m = 0; m < nm; m++) {
        molecule_t* mol = parse_mol(smis[m]);
        ASSERT(mol != NULL, "parse mol");

        descriptor_value_t fwd[57], rev[57];
        const char* rev_names[57];
        for (int i = 0; i < NUM_QC; i++) rev_names[i] = QC_NAMES[NUM_QC - 1 - i];

        ASSERT(descriptors_compute_batch(mol, QC_NAMES, NUM_QC, fwd) == CCHEM_OK, "fwd batch");
        ASSERT(descriptors_compute_batch(mol, rev_names, NUM_QC, rev) == CCHEM_OK, "rev batch");
        int all_count = descriptors_compute_all(mol, all_names, all_vals, MAX_DESCRIPTORS);
        ASSERT(all_count >= NUM_QC, "compute_all ok");

        for (int i = 0; i < NUM_QC; i++) {
            descriptor_value_t single = {0};
            ASSERT(descriptor_compute(mol, QC_NAMES[i], &single) == CCHEM_OK, "single ok");
            descriptor_value_t rv = rev[NUM_QC - 1 - i];
            const descriptor_value_t* av = NULL;
            for (int k = 0; k < all_count; k++) {
                if (strcmp(all_names[k], QC_NAMES[i]) == 0) {
                    av = &all_vals[k];
                    break;
                }
            }
            ASSERT(av != NULL, "present in compute_all");
            ASSERT_NEAR(fwd[i].d, single.d, 1e-11, "fwd == single");
            ASSERT_NEAR(rv.d, single.d, 1e-11, "rev == single");
            ASSERT_NEAR(av->d, single.d, 1e-11, "all == single");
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
    if (rc == 0 && test_batch_and_all_consistency() != 0) rc = 1;
    descriptors_cleanup();
    if (rc == 0) {
        printf("test_qsar_classic: %d/%d assertions passed\n", tests_passed, tests_run);
    }
    return rc;
}
