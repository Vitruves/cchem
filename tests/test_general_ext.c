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

static const char* GE_NAMES[] = {
    "WienerPolarity",
    "HararyIndex",
    "PetitjeanIndex",
    "EccentricConnectivity",
    "SzegedIndex",
    "MostarIndex",
    "PadmakarIvanIndex",
    "BonchevTrinajsticInfo",
    "DistanceDistributionEntropy",
    "SomborIndex",
    "ForgottenIndex",
    "GeometricArithmeticIndex",
    "SymmetricDivisionDeg",
    "InverseSumIndeg",
    "AugmentedZagrebIndex",
    "PlattIndex",
    "FirstModifiedZagreb",
    "SecondModifiedZagreb",
    "VertexAdjacencyInfo",
    "EstradaIndex",
    "LaplacianEnergy",
    "KirchhoffIndex",
    "LogSpanningTreeCount",
    "SpectralGap",
    "BipartivityIndex",
    "SPS",
    "nSPS",
    "VABCVolume",
    "McGowanVolume",
    "HeavyAtomMolWt",
    "NumValenceElectrons",
    "NumRadicalElectrons",
    "SymmetryClassCount",
    "SymmetryClassRatio",
    "TopologicalSymmetryEntropy",
};

static const int NUM_GE = (int)(sizeof(GE_NAMES) / sizeof(GE_NAMES[0]));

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

static int get_i(const molecule_t* mol, const char* name) {
    descriptor_value_t v = {0};
    if (descriptor_compute(mol, name, &v) != CCHEM_OK) return -999999;
    return v.i;
}

static int test_registry_and_empty(void) {
    for (int i = 0; i < NUM_GE; i++) {
        ASSERT(descriptor_get(GE_NAMES[i]) != NULL, GE_NAMES[i]);
    }
    molecule_t* empty = molecule_create();
    ASSERT(empty != NULL, "empty molecule created");

    descriptor_value_t vals[35];
    ASSERT(descriptors_compute_batch(empty, GE_NAMES, NUM_GE, vals) == CCHEM_OK,
           "batch on empty molecule succeeds");
    for (int i = 0; i < NUM_GE; i++) {
        const descriptor_def_t* def = descriptor_get(GE_NAMES[i]);
        if (def->value_type == DESC_VALUE_DOUBLE) {
            ASSERT(isfinite(vals[i].d), "empty double is finite");
        }
    }
    ASSERT(get_i(empty, "WienerPolarity") == 0, "empty WPol == 0");
    ASSERT(get_i(empty, "NumValenceElectrons") == 0, "empty ValE == 0");
    ASSERT(get_i(empty, "SymmetryClassCount") == 0, "empty sym == 0");
    molecule_free(empty);
    return 0;
}

static int test_exact_graph_identities(void) {
    /* Path P4 (butane): tree -> Szeged == Kirchhoff == Wiener == 10, tau == 1, bipartite */
    molecule_t* p4 = parse_mol("CCCC");
    ASSERT(p4 != NULL, "parse butane");
    ASSERT(get_i(p4, "WienerPolarity") == 1, "P4 WPol == 1");
    ASSERT_NEAR(get_d(p4, "HararyIndex"), 3.0 + 1.0 + 1.0 / 3.0, 1e-9, "P4 Harary == 13/3");
    ASSERT_NEAR(get_d(p4, "PetitjeanIndex"), 1.0 / 3.0, 1e-9, "P4 Petitjean == 1/3");
    ASSERT_NEAR(get_d(p4, "EccentricConnectivity"), 14.0, 1e-9, "P4 ECIndex == 14");
    ASSERT_NEAR(get_d(p4, "SzegedIndex"), 10.0, 1e-9, "P4 Szeged == Wiener == 10");
    ASSERT_NEAR(get_d(p4, "MostarIndex"), 4.0, 1e-9, "P4 Mostar == 4");
    ASSERT_NEAR(get_d(p4, "PadmakarIvanIndex"), 12.0, 1e-9, "P4 PIv == 12");
    ASSERT_NEAR(get_d(p4, "SomborIndex"), 2.0 * sqrt(5.0) + sqrt(8.0), 1e-9, "P4 Sombor");
    ASSERT_NEAR(get_d(p4, "ForgottenIndex"), 18.0, 1e-9, "P4 Forgotten == 18");
    ASSERT_NEAR(get_d(p4, "PlattIndex"), 4.0, 1e-9, "P4 Platt == 4");
    ASSERT_NEAR(get_d(p4, "FirstModifiedZagreb"), 2.5, 1e-9, "P4 mZagreb1 == 2.5");
    ASSERT_NEAR(get_d(p4, "SecondModifiedZagreb"), 1.25, 1e-9, "P4 mZagreb2 == 1.25");
    ASSERT_NEAR(get_d(p4, "VertexAdjacencyInfo"), 1.0 + log2(3.0), 1e-9, "P4 VAdjMat");
    ASSERT_NEAR(get_d(p4, "KirchhoffIndex"), 10.0, 1e-6, "P4 Kirchhoff == Wiener == 10");
    ASSERT_NEAR(get_d(p4, "LogSpanningTreeCount"), 0.0, 1e-9, "P4 tree has 1 spanning tree");
    ASSERT_NEAR(get_d(p4, "BipartivityIndex"), 1.0, 1e-9, "P4 is bipartite");
    ASSERT(get_i(p4, "SymmetryClassCount") == 2, "P4 has 2 symmetry classes");
    ASSERT_NEAR(get_d(p4, "SymmetryClassRatio"), 0.5, 1e-9, "P4 sym ratio == 0.5");
    ASSERT_NEAR(get_d(p4, "TopologicalSymmetryEntropy"), 1.0, 1e-9, "P4 sym entropy == 1 bit");
    molecule_free(p4);

    /* Star S4 (isobutane): tree -> Szeged == Kirchhoff == Wiener == 9 */
    molecule_t* s4 = parse_mol("CC(C)C");
    ASSERT(s4 != NULL, "parse isobutane");
    ASSERT(get_i(s4, "WienerPolarity") == 0, "S4 WPol == 0");
    ASSERT_NEAR(get_d(s4, "SzegedIndex"), 9.0, 1e-9, "S4 Szeged == 9");
    ASSERT_NEAR(get_d(s4, "KirchhoffIndex"), 9.0, 1e-6, "S4 Kirchhoff == 9");
    ASSERT_NEAR(get_d(s4, "LogSpanningTreeCount"), 0.0, 1e-9, "S4 log spanning trees == 0");
    ASSERT_NEAR(get_d(s4, "MostarIndex"), 6.0, 1e-9, "S4 Mostar == 6");
    ASSERT_NEAR(get_d(s4, "BipartivityIndex"), 1.0, 1e-9, "S4 bipartite");
    molecule_free(s4);

    /* Cycle C6 (benzene): bipartite, vertex/edge transitive, tau = 6, Kf = 17.5 */
    molecule_t* c6 = parse_mol("c1ccccc1");
    ASSERT(c6 != NULL, "parse benzene");
    ASSERT(get_i(c6, "WienerPolarity") == 3, "C6 WPol == 3");
    ASSERT_NEAR(get_d(c6, "PetitjeanIndex"), 0.0, 1e-9, "C6 self-centered -> Petitjean == 0");
    ASSERT_NEAR(get_d(c6, "EccentricConnectivity"), 36.0, 1e-9, "C6 ECIndex == 36");
    ASSERT_NEAR(get_d(c6, "SzegedIndex"), 54.0, 1e-9, "C6 Szeged == 54");
    ASSERT_NEAR(get_d(c6, "MostarIndex"), 0.0, 1e-9, "C6 Mostar == 0");
    ASSERT_NEAR(get_d(c6, "PadmakarIvanIndex"), 36.0, 1e-9, "C6 PIv == 36");
    ASSERT_NEAR(get_d(c6, "KirchhoffIndex"), 17.5, 1e-6, "C6 Kirchhoff == 17.5");
    ASSERT_NEAR(get_d(c6, "LogSpanningTreeCount"), log(6.0), 1e-6, "C6 log(6) spanning trees");
    ASSERT_NEAR(get_d(c6, "SpectralGap"), 1.0, 1e-6, "C6 spectral gap == 2 - 1 == 1");
    ASSERT_NEAR(get_d(c6, "BipartivityIndex"), 1.0, 1e-9, "C6 bipartite");
    ASSERT_NEAR(get_d(c6, "SPS"), 48.0, 1e-9, "benzene SPS == 48");
    ASSERT_NEAR(get_d(c6, "nSPS"), 8.0, 1e-9, "benzene nSPS == 8");
    ASSERT(get_i(c6, "NumValenceElectrons") == 30, "benzene ValE == 30");
    ASSERT(get_i(c6, "NumRadicalElectrons") == 0, "benzene RadE == 0");
    ASSERT(get_i(c6, "SymmetryClassCount") == 1, "benzene 1 symmetry class");
    ASSERT_NEAR(get_d(c6, "TopologicalSymmetryEntropy"), 0.0, 1e-9, "benzene sym entropy == 0");
    molecule_free(c6);

    /* Odd cycle C5 (cyclopentane): non-bipartite (beta = 0.99165 < 1), tau = 5 */
    molecule_t* c5 = parse_mol("C1CCCC1");
    ASSERT(c5 != NULL, "parse cyclopentane");
    ASSERT_NEAR(get_d(c5, "BipartivityIndex"), 0.9914531, 1e-6, "C5 bipartivity == 0.9914531");
    ASSERT_NEAR(get_d(c5, "LogSpanningTreeCount"), log(5.0), 1e-6, "C5 log(5) spanning trees");
    ASSERT_NEAR(get_d(c5, "SzegedIndex"), 20.0, 1e-9, "C5 Szeged == 20");
    ASSERT_NEAR(get_d(c5, "MostarIndex"), 0.0, 1e-9, "C5 Mostar == 0");
    ASSERT_NEAR(get_d(c5, "SPS"), 120.0, 1e-9, "cyclopentane SPS == 120");
    ASSERT_NEAR(get_d(c5, "nSPS"), 24.0, 1e-9, "cyclopentane nSPS == 24");
    molecule_free(c5);

    return 0;
}

static int test_drugs_radicals_and_salts(void) {
    /* Ibuprofen */
    molecule_t* ibu = parse_mol("CC(C)Cc1ccc(C(C)C(=O)O)cc1");
    ASSERT(ibu != NULL, "parse ibuprofen");
    ASSERT_NEAR(get_d(ibu, "SPS"), 192.0, 1e-6, "ibuprofen SPS == 192 (matches RDKit)");
    ASSERT_NEAR(get_d(ibu, "nSPS"), 12.8, 1e-6, "ibuprofen nSPS == 12.8");
    ASSERT(get_i(ibu, "NumValenceElectrons") == 82, "ibuprofen ValE == 82");
    ASSERT(get_i(ibu, "NumRadicalElectrons") == 0, "ibuprofen RadE == 0");
    ASSERT(get_d(ibu, "VABCVolume") > 200.0 && get_d(ibu, "VABCVolume") < 230.0, "ibuprofen VABC");
    ASSERT(get_d(ibu, "McGowanVolume") > 170.0 && get_d(ibu, "McGowanVolume") < 190.0, "ibuprofen McGowan");
    molecule_free(ibu);

    /* Caffeine */
    molecule_t* caf = parse_mol("Cn1cnc2c1c(=O)n(c(=O)n2C)C");
    ASSERT(caf != NULL, "parse caffeine");
    ASSERT_NEAR(get_d(caf, "SPS"), 155.0, 1e-6, "caffeine SPS == 155 (matches RDKit)");
    ASSERT(get_i(caf, "NumValenceElectrons") == 74, "caffeine ValE == 74");
    ASSERT(get_d(caf, "BipartivityIndex") < 0.999, "caffeine has 5-ring -> non-bipartite (< 1)");
    molecule_free(caf);

    /* Chlorpromazine */
    molecule_t* cpz = parse_mol("CN(C)CCCN1c2ccccc2Sc2ccc(Cl)cc21");
    ASSERT(cpz != NULL, "parse chlorpromazine");
    ASSERT_NEAR(get_d(cpz, "SPS"), 278.0, 1e-6, "chlorpromazine SPS == 278 (matches RDKit)");
    molecule_free(cpz);

    /* Radicals & ions */
    molecule_t* ch3 = parse_mol("[CH3]");
    ASSERT(ch3 != NULL, "parse methyl radical");
    ASSERT(get_i(ch3, "NumValenceElectrons") == 7, "[CH3] ValE == 7");
    ASSERT(get_i(ch3, "NumRadicalElectrons") == 1, "[CH3] RadE == 1");
    molecule_free(ch3);

    molecule_t* tempo = parse_mol("[O]N1C(C)(C)CCCC1(C)C");
    ASSERT(tempo != NULL, "parse TEMPO");
    ASSERT(get_i(tempo, "NumRadicalElectrons") == 1, "TEMPO RadE == 1");
    molecule_free(tempo);

    molecule_t* nh4 = parse_mol("[NH4+]");
    ASSERT(nh4 != NULL, "parse ammonium");
    ASSERT(get_i(nh4, "NumValenceElectrons") == 8, "[NH4+] ValE == 8");
    ASSERT(get_i(nh4, "NumRadicalElectrons") == 0, "[NH4+] RadE == 0");
    molecule_free(nh4);

    /* Disconnected salt */
    molecule_t* salt = parse_mol("CC(=O)[O-].[Na+]");
    ASSERT(salt != NULL, "parse sodium acetate");
    descriptor_value_t svals[35];
    ASSERT(descriptors_compute_batch(salt, GE_NAMES, NUM_GE, svals) == CCHEM_OK, "salt batch ok");
    for (int i = 0; i < NUM_GE; i++) {
        const descriptor_def_t* def = descriptor_get(GE_NAMES[i]);
        if (def->value_type == DESC_VALUE_DOUBLE) {
            if (strcmp(GE_NAMES[i], "VABCVolume") == 0) {
                ASSERT(isnan(svals[i].d), "VABC has no sodium coefficient");
            } else {
                ASSERT(isfinite(svals[i].d), "salt double finite");
            }
        }
    }
    /* Acetate heavy graph is star S4 (4 heavy atoms), Na+ is isolated (1 heavy atom) */
    ASSERT_NEAR(get_d(salt, "KirchhoffIndex"), 9.0, 1e-6, "salt Kirchhoff == S4 (9.0)");
    ASSERT_NEAR(get_d(salt, "LogSpanningTreeCount"), 0.0, 1e-9, "salt forest log(tau) == 0");
    molecule_free(salt);

    return 0;
}

static int test_batch_and_all_consistency(void) {
    const char* smis[] = {
        "Cn1cnc2c1c(=O)n(c(=O)n2C)C",
        "CC(C)Cc1ccc(C(C)C(=O)O)cc1",
        "CN1CC[C@]23c4c5ccc(O)c4O[C@H]2[C@@H](O)C=C[C@H]3[C@H]1C5",
        "CC(=O)[O-].[Na+]",
    };
    int nm = (int)(sizeof(smis) / sizeof(smis[0]));
    const char** all_names = malloc((size_t)MAX_DESCRIPTORS * sizeof(*all_names));
    descriptor_value_t* all_vals = malloc((size_t)MAX_DESCRIPTORS * sizeof(*all_vals));
    ASSERT(all_names && all_vals, "alloc buffers");

    for (int m = 0; m < nm; m++) {
        molecule_t* mol = parse_mol(smis[m]);
        ASSERT(mol != NULL, "parse mol");

        descriptor_value_t fwd[35], rev[35];
        const char* rev_names[35];
        for (int i = 0; i < NUM_GE; i++) rev_names[i] = GE_NAMES[NUM_GE - 1 - i];

        ASSERT(descriptors_compute_batch(mol, GE_NAMES, NUM_GE, fwd) == CCHEM_OK, "fwd batch");
        ASSERT(descriptors_compute_batch(mol, rev_names, NUM_GE, rev) == CCHEM_OK, "rev batch");
        int all_count = descriptors_compute_all(mol, all_names, all_vals, MAX_DESCRIPTORS);
        ASSERT(all_count >= NUM_GE, "compute_all ok");

        for (int i = 0; i < NUM_GE; i++) {
            const descriptor_def_t* def = descriptor_get(GE_NAMES[i]);
            descriptor_value_t single = {0};
            ASSERT(descriptor_compute(mol, GE_NAMES[i], &single) == CCHEM_OK, "single ok");
            descriptor_value_t rv = rev[NUM_GE - 1 - i];
            const descriptor_value_t* av = NULL;
            for (int k = 0; k < all_count; k++) {
                if (strcmp(all_names[k], GE_NAMES[i]) == 0) {
                    av = &all_vals[k];
                    break;
                }
            }
            ASSERT(av != NULL, "present in compute_all");
            if (def->value_type == DESC_VALUE_DOUBLE) {
                if (isnan(single.d)) {
                    ASSERT(isnan(fwd[i].d) && isnan(rv.d) && isnan(av->d), "undefined in all modes");
                    continue;
                }
                ASSERT_NEAR(fwd[i].d, single.d, 1e-12, "fwd == single");
                ASSERT_NEAR(rv.d, single.d, 1e-12, "rev == single");
                ASSERT_NEAR(av->d, single.d, 1e-12, "all == single");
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
    if (rc == 0 && test_exact_graph_identities() != 0) rc = 1;
    if (rc == 0 && test_drugs_radicals_and_salts() != 0) rc = 1;
    if (rc == 0 && test_batch_and_all_consistency() != 0) rc = 1;
    descriptors_cleanup();
    if (rc == 0) {
        printf("test_general_ext: %d/%d assertions passed\n", tests_passed, tests_run);
    }
    return rc;
}
