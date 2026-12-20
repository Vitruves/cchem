/**
 * @file test_fingerprints.c
 * @brief Comprehensive unit tests for WaveFP and Bit-Parallel 2D Autocorrelation fingerprints
 */

#include <math.h>
#include <pthread.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "cchem/cchem.h"

#define CHECK(cond) do { \
    if (!(cond)) { \
        fprintf(stderr, "CHECK failed at %s:%d: %s\n", __FILE__, __LINE__, #cond); \
        exit(1); \
    } \
} while (0)

static molecule_t* parse_ok(const char* smi) {
    char err[256] = {0};
    molecule_t* mol = smiles_to_molecule(smi, err, sizeof(err));
    if (!mol) {
        fprintf(stderr, "Failed to parse SMILES '%s': %s\n", smi, err);
        exit(1);
    }
    return mol;
}

static double max_abs_diff(const float* a, const float* b, int n) {
    double m = 0.0;
    for (int i = 0; i < n; i++) {
        double d = fabs((double)a[i] - (double)b[i]);
        if (d > m) m = d;
    }
    return m;
}

static void assert_all_finite(const float* a, int n, const char* label) {
    for (int i = 0; i < n; i++) {
        if (!isfinite(a[i])) {
            fprintf(stderr, "Non-finite value at index %d for %s\n", i, label);
            exit(1);
        }
    }
}

static void test_api_contracts(void) {
    molecule_t* mol = parse_ok("CCO");
    float buf[1024];

    /* Size queries */
    CHECK(molecule_wave_fingerprint(mol, 3, 128, NULL, 0) == 1024);
    CHECK(molecule_wave_fingerprint(mol, 2, 64, NULL, 0) == 384);
    CHECK(molecule_wave_fingerprint(mol, 0, 64, NULL, 0) == 128);
    CHECK(molecule_autocorr2d_fingerprint(mol, NULL, 0) == CCHEM_AUTOCORR2D_FP_SIZE);

    /* Invalid inputs */
    CHECK(molecule_wave_fingerprint(NULL, 3, 128, buf, 1024) == CCHEM_ERROR_INVALID_INPUT);
    CHECK(molecule_wave_fingerprint(mol, -1, 128, buf, 1024) == CCHEM_ERROR_INVALID_INPUT);
    CHECK(molecule_wave_fingerprint(mol, CCHEM_WAVE_FP_MAX_RADIUS + 1, 128, buf, 1024) == CCHEM_ERROR_INVALID_INPUT);
    CHECK(molecule_wave_fingerprint(mol, 3, 32, buf, 1024) == CCHEM_ERROR_INVALID_INPUT);
    CHECK(molecule_wave_fingerprint(mol, 3, 96, buf, 1024) == CCHEM_ERROR_INVALID_INPUT);
    CHECK(molecule_wave_fingerprint(mol, 3, 128, buf, 512) == CCHEM_ERROR_INVALID_INPUT);
    CHECK(molecule_autocorr2d_fingerprint(NULL, buf, CCHEM_AUTOCORR2D_FP_SIZE) == CCHEM_ERROR_INVALID_INPUT);
    CHECK(molecule_autocorr2d_fingerprint(mol, buf, 100) == CCHEM_ERROR_INVALID_INPUT);

    /* Valid calls */
    CHECK(molecule_wave_fingerprint(mol, 3, 128, buf, 1024) == 1024);
    assert_all_finite(buf, 1024, "CCO wave");
    CHECK(molecule_autocorr2d_fingerprint(mol, buf, CCHEM_AUTOCORR2D_FP_SIZE) == CCHEM_AUTOCORR2D_FP_SIZE);
    assert_all_finite(buf, CCHEM_AUTOCORR2D_FP_SIZE, "CCO autocorr2d");

    molecule_free(mol);
    printf("  [PASS] API contracts & error handling\n");
}

static void test_invariance(void) {
    static const char* pairs[][2] = {
        { "CCO", "OCC" },
        { "CCO", "[H]OC([H])([H])C([H])([H])[H]" },
        { "c1ccccc1", "C1=CC=CC=C1" },
        { "c1ccncc1", "C1=CC=NC=C1" },
        { "c1ccc2[nH]ccc2c1", "C1=CC=C2NC=CC2=C1" },
        { "CC(=O)Oc1ccccc1C(=O)O", "O=C(O)c1ccccc1OC(=O)C" },
        { "CN1C=NC2=C1C(=O)N(C(=O)N2C)C", "Cn1cnc2c1c(=O)n(C)c(=O)n2C" },
        { "O=c1cccc[nH]1", "O=C1C=CC=CN1" },
    };
    const int n_pairs = (int)(sizeof(pairs) / sizeof(pairs[0]));

    for (int i = 0; i < n_pairs; i++) {
        molecule_t* a = parse_ok(pairs[i][0]);
        molecule_t* b = parse_ok(pairs[i][1]);

        float wa[1024], wb[1024];
        CHECK(molecule_wave_fingerprint(a, 3, 128, wa, 1024) == 1024);
        CHECK(molecule_wave_fingerprint(b, 3, 128, wb, 1024) == 1024);
        double dw = max_abs_diff(wa, wb, 1024);
        if (dw > 1e-4) {
            fprintf(stderr, "WaveFP invariance failed on '%s' vs '%s': max diff = %g\n",
                    pairs[i][0], pairs[i][1], dw);
            exit(1);
        }

        float aa[CCHEM_AUTOCORR2D_FP_SIZE], ab[CCHEM_AUTOCORR2D_FP_SIZE];
        CHECK(molecule_autocorr2d_fingerprint(a, aa, CCHEM_AUTOCORR2D_FP_SIZE) == CCHEM_AUTOCORR2D_FP_SIZE);
        CHECK(molecule_autocorr2d_fingerprint(b, ab, CCHEM_AUTOCORR2D_FP_SIZE) == CCHEM_AUTOCORR2D_FP_SIZE);
        double da = max_abs_diff(aa, ab, CCHEM_AUTOCORR2D_FP_SIZE);
        if (da > 1e-4) {
            fprintf(stderr, "Autocorr2D invariance failed on '%s' vs '%s': max diff = %g\n",
                    pairs[i][0], pairs[i][1], da);
            exit(1);
        }

        molecule_free(a);
        molecule_free(b);
    }
    printf("  [PASS] Invariance (atom order, explicit H, Kekule/aromatic)\n");
}

static void test_regioisomers_and_bioisosteres(void) {
    /* Regioisomers (ortho, meta, para dichlorobenzene) must be strictly distinguished */
    molecule_t* ortho = parse_ok("Clc1ccccc1Cl");
    molecule_t* meta  = parse_ok("Clc1cccc(Cl)c1");
    molecule_t* para  = parse_ok("Clc1ccc(Cl)cc1");

    float wo[1024], wm[1024], wp[1024];
    float ao[CCHEM_AUTOCORR2D_FP_SIZE], am[CCHEM_AUTOCORR2D_FP_SIZE], ap[CCHEM_AUTOCORR2D_FP_SIZE];
    CHECK(molecule_wave_fingerprint(ortho, 3, 128, wo, 1024) == 1024);
    CHECK(molecule_wave_fingerprint(meta,  3, 128, wm, 1024) == 1024);
    CHECK(molecule_wave_fingerprint(para,  3, 128, wp, 1024) == 1024);
    CHECK(molecule_autocorr2d_fingerprint(ortho, ao, CCHEM_AUTOCORR2D_FP_SIZE) == CCHEM_AUTOCORR2D_FP_SIZE);
    CHECK(molecule_autocorr2d_fingerprint(meta,  am, CCHEM_AUTOCORR2D_FP_SIZE) == CCHEM_AUTOCORR2D_FP_SIZE);
    CHECK(molecule_autocorr2d_fingerprint(para,  ap, CCHEM_AUTOCORR2D_FP_SIZE) == CCHEM_AUTOCORR2D_FP_SIZE);

    CHECK(fingerprint_l2_distance_sq(wo, wm, 1024) > 1.0);
    CHECK(fingerprint_l2_distance_sq(wo, wp, 1024) > 1.0);
    CHECK(fingerprint_l2_distance_sq(wm, wp, 1024) > 1.0);
    CHECK(fingerprint_l2_distance_sq(ao, am, CCHEM_AUTOCORR2D_FP_SIZE) > 0.1);
    CHECK(fingerprint_l2_distance_sq(ao, ap, CCHEM_AUTOCORR2D_FP_SIZE) > 0.1);
    CHECK(fingerprint_l2_distance_sq(am, ap, CCHEM_AUTOCORR2D_FP_SIZE) > 0.1);

    /* Self-similarity and bioisosteric smoothness */
    CHECK(fabs(fingerprint_cosine_similarity(wo, wo, 1024) - 1.0) < 1e-12);
    CHECK(fabs(fingerprint_tanimoto_continuous(wo, wo, 1024) - 1.0) < 1e-12);
    CHECK(fingerprint_l2_distance_sq(wo, wo, 1024) == 0.0);

    molecule_t* cl_bz  = parse_ok("Clc1ccccc1");
    molecule_t* br_bz  = parse_ok("Brc1ccccc1");
    molecule_t* alkane = parse_ok("CCCCCCCCCC");
    float w_cl[1024], w_br[1024], w_alk[1024];
    CHECK(molecule_wave_fingerprint(cl_bz,  3, 128, w_cl,  1024) == 1024);
    CHECK(molecule_wave_fingerprint(br_bz,  3, 128, w_br,  1024) == 1024);
    CHECK(molecule_wave_fingerprint(alkane, 3, 128, w_alk, 1024) == 1024);

    double sim_bio = fingerprint_cosine_similarity(w_cl, w_br, 1024);
    double sim_unr = fingerprint_cosine_similarity(w_cl, w_alk, 1024);
    double d2_bio  = fingerprint_l2_distance_sq(w_cl, w_br, 1024);
    double d2_unr  = fingerprint_l2_distance_sq(w_cl, w_alk, 1024);
    CHECK(sim_bio > 0.90);
    CHECK(sim_bio > sim_unr);
    CHECK(d2_bio > 0.0 && d2_unr > d2_bio * 10.0);

    molecule_free(ortho); molecule_free(meta); molecule_free(para);
    molecule_free(cl_bz); molecule_free(br_bz); molecule_free(alkane);
    printf("  [PASS] Regioisomer separation & bioisosteric continuity (Cl/Br cos=%.4f d2=%.1f vs alkane cos=%.4f d2=%.1f)\n",
           sim_bio, d2_bio, sim_unr, d2_unr);
}

static void test_edge_cases_and_large_molecules(void) {
    static const char* edges[] = {
        "[H]", "[H][H]", "C", "[Na+]", "[Na+].CC(=O)[O-]", "[He]", "[Xe]", "C[Se]C",
        "O=[N+]([O-])c1ccccc1", "[C-]#[O+]", "C[NH3+]"
    };
    float w[1024], a[CCHEM_AUTOCORR2D_FP_SIZE];
    for (size_t i = 0; i < sizeof(edges) / sizeof(edges[0]); i++) {
        molecule_t* mol = parse_ok(edges[i]);
        CHECK(molecule_wave_fingerprint(mol, 3, 128, w, 1024) == 1024);
        CHECK(molecule_autocorr2d_fingerprint(mol, a, CCHEM_AUTOCORR2D_FP_SIZE) == CCHEM_AUTOCORR2D_FP_SIZE);
        assert_all_finite(w, 1024, edges[i]);
        assert_all_finite(a, CCHEM_AUTOCORR2D_FP_SIZE, edges[i]);
        molecule_free(mol);
    }

    /* > 64 atoms (tests general BFS path in autocorr2d) and > 256 atoms (tests heap fallback in both!) */
    char big80[90], big300[320];
    memset(big80, 'C', 80); big80[80] = '\0';
    memset(big300, 'C', 300); big300[300] = '\0';

    molecule_t* m80  = parse_ok(big80);
    molecule_t* m300 = parse_ok(big300);
    CHECK(molecule_wave_fingerprint(m80, 3, 128, w, 1024) == 1024);
    assert_all_finite(w, 1024, "C80 wave");
    CHECK(molecule_autocorr2d_fingerprint(m80, a, CCHEM_AUTOCORR2D_FP_SIZE) == CCHEM_AUTOCORR2D_FP_SIZE);
    assert_all_finite(a, CCHEM_AUTOCORR2D_FP_SIZE, "C80 autocorr2d");

    CHECK(molecule_wave_fingerprint(m300, 3, 128, w, 1024) == 1024);
    assert_all_finite(w, 1024, "C300 wave");
    CHECK(molecule_autocorr2d_fingerprint(m300, a, CCHEM_AUTOCORR2D_FP_SIZE) == CCHEM_AUTOCORR2D_FP_SIZE);
    assert_all_finite(a, CCHEM_AUTOCORR2D_FP_SIZE, "C300 autocorr2d");

    molecule_free(m80);
    molecule_free(m300);
    printf("  [PASS] Edge cases, exotic elements & large-molecule heap paths (80 & 300 heavy atoms)\n");
}

typedef struct {
    const float* ref_wave;
    const float* ref_ac;
    int tid;
} thread_ctx_t;

static void* thread_worker(void* arg) {
    const thread_ctx_t* ctx = (const thread_ctx_t*)arg;
    float w[1024], a[CCHEM_AUTOCORR2D_FP_SIZE];
    for (int iter = 0; iter < 50; iter++) {
        molecule_t* mol = parse_ok("Cc1ccc(NC(=O)c2ccc(CN3CCN(C)CC3)cc2)cc1Nc1nccc(-c2cccnc2)n1");
        CHECK(molecule_wave_fingerprint(mol, 3, 128, w, 1024) == 1024);
        CHECK(molecule_autocorr2d_fingerprint(mol, a, CCHEM_AUTOCORR2D_FP_SIZE) == CCHEM_AUTOCORR2D_FP_SIZE);
        CHECK(max_abs_diff(w, ctx->ref_wave, 1024) < 1e-6);
        CHECK(max_abs_diff(a, ctx->ref_ac, CCHEM_AUTOCORR2D_FP_SIZE) < 1e-6);
        molecule_free(mol);
    }
    return NULL;
}

static void test_thread_safety(void) {
    molecule_t* mol = parse_ok("Cc1ccc(NC(=O)c2ccc(CN3CCN(C)CC3)cc2)cc1Nc1nccc(-c2cccnc2)n1");
    float ref_w[1024], ref_a[CCHEM_AUTOCORR2D_FP_SIZE];
    CHECK(molecule_wave_fingerprint(mol, 3, 128, ref_w, 1024) == 1024);
    CHECK(molecule_autocorr2d_fingerprint(mol, ref_a, CCHEM_AUTOCORR2D_FP_SIZE) == CCHEM_AUTOCORR2D_FP_SIZE);
    molecule_free(mol);

    pthread_t threads[4];
    thread_ctx_t ctxs[4];
    for (int i = 0; i < 4; i++) {
        ctxs[i].ref_wave = ref_w;
        ctxs[i].ref_ac   = ref_a;
        ctxs[i].tid      = i;
        CHECK(pthread_create(&threads[i], NULL, thread_worker, &ctxs[i]) == 0);
    }
    for (int i = 0; i < 4; i++) {
        CHECK(pthread_join(threads[i], NULL) == 0);
    }
    printf("  [PASS] Multi-threaded safety (4 concurrent pthreads x 50 iterations)\n");
}

int main(void) {
    printf("Running fingerprint tests (WaveFP & Autocorr2D)...\n");
    descriptors_init();
    test_api_contracts();
    test_invariance();
    test_regioisomers_and_bioisosteres();
    test_edge_cases_and_large_molecules();
    test_thread_safety();
    descriptors_cleanup();
    printf("All fingerprint tests passed!\n");
    return 0;
}
