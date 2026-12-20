#include <math.h>
#include <stdbool.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "cchem/cchem.h"
#include "cchem/canonicalizer/molecule.h"
#include "cchem/utils/descriptors.h"

static int g_pass = 0;
static int g_fail = 0;

#define CHECK(cond, msg) do { \
    if (cond) { g_pass++; } \
    else { fprintf(stderr, "FAIL: %s (line %d)\n", msg, __LINE__); g_fail++; } \
} while (0)

#define CHECK_NEAR(a, b, tol, msg) do { \
    double _a = (a), _b = (b); \
    if (isfinite(_a) && isfinite(_b) && fabs(_a - _b) <= (tol)) { g_pass++; } \
    else { fprintf(stderr, "FAIL: %s: got %.12g expected %.12g (tol %.3g, line %d)\n", \
                   msg, _a, _b, (double)(tol), __LINE__); g_fail++; } \
} while (0)

static double get_desc(const char* smiles, const char* name) {
    char err[256] = {0};
    molecule_t* mol = smiles_to_molecule(smiles, err, sizeof(err));
    if (!mol) {
        fprintf(stderr, "Parse failed for %s: %s\n", smiles, err);
        g_fail++;
        return NAN;
    }
    descriptor_value_t val = {0};
    cchem_status_t st = descriptor_compute(mol, name, &val);
    molecule_free(mol);
    if (st != CCHEM_OK) {
        fprintf(stderr, "Compute failed for %s on %s: %d\n", name, smiles, (int)st);
        g_fail++;
        return NAN;
    }
    return val.d;
}

static bool is_tensor_name(const char* name) {
    return strncmp(name, "RT_S_", 5) == 0 ||
           strncmp(name, "RT_Y_", 5) == 0 ||
           strncmp(name, "MP_H1_", 6) == 0 ||
           strncmp(name, "MP_H2_", 6) == 0 ||
           strncmp(name, "MP_H3_", 6) == 0 ||
           strncmp(name, "MP_D1_", 6) == 0 ||
           strncmp(name, "MP_D2_", 6) == 0 ||
           strncmp(name, "PQ_Yuk_", 7) == 0 ||
           strncmp(name, "PQ_BO_", 6) == 0;
}

static int collect_tensor_defs(const descriptor_def_t** out, int cap) {
    const descriptor_def_t* all[MAX_DESCRIPTORS];
    int n_all = descriptor_get_all(all, MAX_DESCRIPTORS);
    int k = 0;
    for (int i = 0; i < n_all && k < cap; i++) {
        if (is_tensor_name(all[i]->name)) {
            out[k++] = all[i];
        }
    }
    return k;
}

static void check_pair_invariance(const char* smi1, const char* smi2,
                                  const descriptor_def_t** defs, int n_defs,
                                  double tol, const char* label) {
    char err[256] = {0};
    molecule_t* m1 = smiles_to_molecule(smi1, err, sizeof(err));
    molecule_t* m2 = smiles_to_molecule(smi2, err, sizeof(err));
    CHECK(m1 != NULL && m2 != NULL, label);
    if (!m1 || !m2) {
        if (m1) molecule_free(m1);
        if (m2) molecule_free(m2);
        return;
    }
    descriptor_value_t v1[300], v2[300];
    cchem_status_t s1 = descriptors_compute_resolved(m1, defs, n_defs, v1);
    cchem_status_t s2 = descriptors_compute_resolved(m2, defs, n_defs, v2);
    CHECK(s1 == CCHEM_OK && s2 == CCHEM_OK, label);

    double max_diff = 0.0;
    const char* worst = "";
    int finite_ok = 1;
    for (int i = 0; i < n_defs; i++) {
        if (!isfinite(v1[i].d) || !isfinite(v2[i].d)) {
            finite_ok = 0;
            worst = defs[i]->name;
            break;
        }
        double d = fabs(v1[i].d - v2[i].d);
        if (d > max_diff) {
            max_diff = d;
            worst = defs[i]->name;
        }
    }
    if (!finite_ok || max_diff > tol) {
        fprintf(stderr, "FAIL: %s invariance max_diff=%.3e (worst=%s)\n", label, max_diff, worst);
        g_fail++;
    } else {
        g_pass++;
    }
    molecule_free(m1);
    molecule_free(m2);
}

int main(void) {
    descriptors_init();

    const descriptor_def_t* all[MAX_DESCRIPTORS];
    int total = descriptor_get_all(all, MAX_DESCRIPTORS);
    printf("Total registered descriptors: %d\n", total);
    CHECK(total > 3000, "Total registered descriptors > 3000");

    const descriptor_def_t* tdefs[300];
    int nt = collect_tensor_defs(tdefs, 300);
    printf("qsar_tensor descriptors found: %d\n", nt);
    CHECK(nt == 234, "Exactly 234 qsar_tensor descriptors registered");

    /* 1. Kinase 4-anilinoquinazoline (EGFR inhibitor) chemical accuracy checks */
    const char* egfr1 = "COc1cc2ncnc(Nc3ccc(F)c(Cl)c3)c2cc1OCC";
    /* 1,3-diazine N1-C2-N3: 2 aromatic N at d=2 -> E^T M E counts 2 */
    CHECK_NEAR(get_desc(egfr1, "RT_S_d2_0_0"), 2.0, 1e-12, "Quinazoline N1-N3 d=2 == 2");
    /* 4-aminoquinazoline hinge: AromN (0) to ExoNH (2) at d=2 == 1 */
    CHECK_NEAR(get_desc(egfr1, "RT_S_d2_0_2"), 1.0, 1e-12, "Quinazoline hinge AromN-ExoNH d=2 == 1");
    /* 3-Cl aniline: ExoNH (2) to HalHvy (8) at d=4 == 1 */
    CHECK_NEAR(get_desc(egfr1, "RT_S_d4_2_8"), 1.0, 1e-12, "Aniline ExoNH to meta-Cl d=4 == 1");
    /* Aromatic methoxy/ethoxy: AromCSub (6) to AliphO (10) at d=1 == 2 */
    CHECK_NEAR(get_desc(egfr1, "RT_S_d1_6_10"), 2.0, 1e-12, "Dialkoxy AromCSub-AliphO d=1 == 2");
    /* Yukawa coupling AromN-ExoNH > 0 */
    CHECK(get_desc(egfr1, "RT_Y_0_2") > 0.3, "Quinazoline Yukawa AromN-ExoNH > 0.3");

    /* 2. Covalent acrylamide warhead (Michael acceptor) */
    const char* acryl = "C=CC(=O)N1CCCC1";
    CHECK_NEAR(get_desc(acryl, "RT_S_d1_9_9"), 4.0, 1e-12, "Acrylamide UnsatC-UnsatC d=1 == 4");
    CHECK_NEAR(get_desc(acryl, "RT_S_d1_4_9"), 1.0, 1e-12, "Acrylamide C=O d=1 == 1");
    CHECK_NEAR(get_desc(acryl, "RT_S_d2_4_9"), 1.0, 1e-12, "Acrylamide O=C-C=C d=2 == 1");
    CHECK_NEAR(get_desc(acryl, "RT_S_d1_3_9"), 1.0, 1e-12, "Acrylamide N-C(=O) d=1 == 1");

    /* 3. Message Passing & PatchQuad physical consistency */
    CHECK_NEAR(get_desc("c1ccccc1", "MP_H2_Q_Span"), 0.0, 1e-12, "Benzene MP_H2_Q_Span == 0");
    CHECK_NEAR(get_desc("c1ccccc1", "MP_H2_TPSA_Span"), 0.0, 1e-12, "Benzene MP_H2_TPSA_Span == 0");
    CHECK(get_desc(egfr1, "MP_H2_TPSA_Span") > 0.1, "Amphiphilic EGFR MP_H2_TPSA_Span > 0.1");
    CHECK(get_desc(egfr1, "PQ_Yuk_Q_Span") > 0.0, "PQ_Yuk_Q_Span > 0");
    CHECK(get_desc(egfr1, "PQ_Yuk_EN_Hi1") > get_desc("c1ccccc1", "PQ_Yuk_EN_Hi1"),
          "Heteroatom EGFR PQ_Yuk_EN_Hi1 > benzene");
    CHECK(get_desc(egfr1, "PQ_BO_Lipo_Hi1") >= get_desc(egfr1, "PQ_BO_Lipo_Lo1"),
          "PQ_BO_Lipo Hi1 >= Lo1");
    CHECK(get_desc(egfr1, "PQ_BO_Q_Gap12") >= 0.0, "PQ_BO_Q_Gap12 >= 0");

    /* 4. Atom-order, Kekule, and explicit-H invariance across ALL 234 descriptors */
    check_pair_invariance(
        "COc1cc2ncnc(Nc3ccc(F)c(Cl)c3)c2cc1OCC",
        "CCOc1cc2c(Nc3ccc(F)c(Cl)c3)ncnc2cc1OC",
        tdefs, nt, 1e-8, "Atom-order EGFR quinazoline");
    check_pair_invariance(
        "C=CC(=O)N1CCCC(n2c(NC(=O)c3cccc(C(F)(F)F)c3)nc3cc(C)ccc32)C1",
        "Cc1ccc2c(c1)nc(NC(=O)c1cccc(C(F)(F)F)c1)n2C1CCCN(C(=O)C=C)C1",
        tdefs, nt, 1e-8, "Atom-order covalent acrylamide EGFR");
    check_pair_invariance(
        "c1ccc2ncncc2c1",
        "C1=CC=C2N=CN=CC2=C1",
        tdefs, nt, 1e-8, "Kekule quinazoline");
    check_pair_invariance(
        "CN(C)c1cc2ncnc(Nc3cccc(Br)c3)c2cn1",
        "CN(C)c1cc2ncnc([NH]c3cccc(Br)c3)c2cn1",
        tdefs, nt, 1e-8, "Explicit-H quinazoline");
    check_pair_invariance(
        "c1ccccc1O",
        "[H]Oc1c([H])c([H])c([H])c([H])c1[H]",
        tdefs, nt, 1e-8, "Explicit-H phenol");

    /* 5. Batch vs Solo exact agreement (< 1e-12) */
    {
        char err[256] = {0};
        molecule_t* mol = smiles_to_molecule(egfr1, err, sizeof(err));
        CHECK(mol != NULL, "Batch/solo mol parsed");
        descriptor_value_t batch_v[300];
        CHECK(descriptors_compute_resolved(mol, tdefs, nt, batch_v) == CCHEM_OK, "Batch compute ok");
        double max_bs = 0.0;
        for (int i = 0; i < nt; i++) {
            descriptor_value_t solo_v = {0};
            CHECK(descriptor_compute(mol, tdefs[i]->name, &solo_v) == CCHEM_OK, "Solo compute ok");
            double d = fabs(batch_v[i].d - solo_v.d);
            if (d > max_bs) max_bs = d;
        }
        CHECK(max_bs <= 1e-12, "Batch == Solo exact match across all 234 descriptors");
        molecule_free(mol);
    }

    /* 6. Edge cases: single atom, diatomic, disconnected salt, huge n=150 & n=280 heap fallback */
    const char* edges[] = {
        "C", "[Na+]", "CO", "O=O",
        "CN(C)c1cc2ncnc(Nc3cccc(Br)c3)c2cn1.Cl",
        "C1=CC=CC=C1.O.O"
    };
    for (size_t e = 0; e < sizeof(edges) / sizeof(edges[0]); e++) {
        char err[256] = {0};
        molecule_t* mol = smiles_to_molecule(edges[e], err, sizeof(err));
        CHECK(mol != NULL, "Edge case parsed");
        descriptor_value_t vals[300];
        CHECK(descriptors_compute_resolved(mol, tdefs, nt, vals) == CCHEM_OK, "Edge case computed");
        bool all_fin = true;
        for (int i = 0; i < nt; i++) {
            if (!isfinite(vals[i].d)) { all_fin = false; break; }
        }
        CHECK(all_fin, "Edge case 100% finite");
        molecule_free(mol);
    }

    /* Giant polymers n=150 (heap mat & heap dbuf) and n=280 (> QTENS_MAX_SPECTRAL guard) */
    for (int len = 150; len <= 280; len += 130) {
        char* smi = malloc((size_t)len + 16);
        for (int i = 0; i < len; i++) smi[i] = (i % 7 == 0) ? 'O' : 'C';
        smi[len] = '\0';
        char err[256] = {0};
        molecule_t* mol = smiles_to_molecule(smi, err, sizeof(err));
        CHECK(mol != NULL, "Giant polymer parsed");
        descriptor_value_t vals[300];
        CHECK(descriptors_compute_resolved(mol, tdefs, nt, vals) == CCHEM_OK, "Giant polymer computed");
        bool all_fin = true;
        for (int i = 0; i < nt; i++) {
            if (!isfinite(vals[i].d)) { all_fin = false; break; }
        }
        CHECK(all_fin, "Giant polymer 100% finite");
        molecule_free(mol);
        free(smi);
    }

    printf("test_qsar_tensor: %d passed, %d failed\n", g_pass, g_fail);
    descriptors_cleanup();
    return g_fail == 0 ? 0 : 1;
}
