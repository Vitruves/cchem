/* Unit tests for classic RDKit descriptors (rdkit_classic.c + rdkit_fragments.c)
 * and Rogers-Hahn Morgan fingerprint (molecule_morgan_fingerprint). */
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

#define CHECK_NEAR(a, b, tol, msg) CHECK(fabs((double)(a) - (double)(b)) <= (tol), msg)

static double get_d(const char* smi, const char* name) {
    char err[256] = {0};
    molecule_t* mol = smiles_to_molecule(smi, err, sizeof(err));
    if (!mol) { fprintf(stderr, "Parse fail: %s\n", smi); g_fail++; return NAN; }
    const descriptor_def_t* def = descriptor_get(name);
    if (!def) { fprintf(stderr, "Missing descriptor: %s\n", name); molecule_free(mol); g_fail++; return NAN; }
    descriptor_value_t v = {0};
    cchem_status_t st = descriptor_compute(mol, name, &v);
    molecule_free(mol);
    if (st != CCHEM_OK) { fprintf(stderr, "Compute fail: %s\n", name); g_fail++; return NAN; }
    return def->value_type == DESC_VALUE_INT ? (double)v.i : v.d;
}

static void check_invariance(const char* s1, const char* s2, const char* const* names, int n) {
    char err[256] = {0};
    molecule_t* m1 = smiles_to_molecule(s1, err, sizeof(err));
    molecule_t* m2 = smiles_to_molecule(s2, err, sizeof(err));
    CHECK(m1 && m2, "Parse invariance pair");
    if (!m1 || !m2) { if (m1) molecule_free(m1); if (m2) molecule_free(m2); return; }
    descriptor_value_t* v1 = calloc((size_t)n, sizeof(*v1));
    descriptor_value_t* v2 = calloc((size_t)n, sizeof(*v2));
    descriptors_compute_batch(m1, names, n, v1);
    descriptors_compute_batch(m2, names, n, v2);
    double md = 0.0;
    for (int i = 0; i < n; i++) {
        const descriptor_def_t* d = descriptor_get(names[i]);
        double a = d->value_type == DESC_VALUE_INT ? (double)v1[i].i : v1[i].d;
        double b = d->value_type == DESC_VALUE_INT ? (double)v2[i].i : v2[i].d;
        if (!isfinite(a) || !isfinite(b)) { md = 1e9; break; }
        double diff = fabs(a - b);
        if (diff > md) md = diff;
    }
    CHECK(md < 1e-8, "Classic RDKit descriptors invariant across SMILES rewrites");
    free(v1); free(v2);
    molecule_free(m1); molecule_free(m2);
}

int main(void) {
    descriptors_init();

    /* Verify exact reference values from RDKit 2026.09.1 */
    CHECK_NEAR(get_d("CCO", "Chi0n"), 2.154320376686506, 1e-6, "CCO Chi0n");
    CHECK_NEAR(get_d("CCO", "Chi1n"), 1.023334547101906, 1e-6, "CCO Chi1n");
    CHECK_NEAR(get_d("CCO", "Chi2n"), 0.316227766016838, 1e-6, "CCO Chi2n");
    CHECK_NEAR(get_d("c1ccccc1", "FpDensityMorgan1"), 1.0 / 3.0, 1e-9, "benzene FpDensityMorgan1");
    CHECK_NEAR(get_d("c1ccccc1", "FpDensityMorgan2"), 0.5, 1e-9, "benzene FpDensityMorgan2");
    CHECK_NEAR(get_d("c1ccccc1", "FpDensityMorgan3"), 2.0 / 3.0, 1e-9, "benzene FpDensityMorgan3");
    CHECK_NEAR(get_d("C1CC1", "FpDensityMorgan2"), 1.0, 1e-9, "cyclopropane FpDensityMorgan2");
    CHECK_NEAR(get_d("C1CC1", "FpDensityMorgan3"), 1.0, 1e-9, "cyclopropane FpDensityMorgan3");
    CHECK_NEAR(get_d("c1ccccc1", "AvgIpc"), 1.719973094021975, 1e-6, "benzene AvgIpc");
    CHECK_NEAR(get_d("c1ccccc1", "Ipc"), 34.3994618804395, 1e-4, "benzene Ipc");
    CHECK_NEAR(get_d("C1CC1", "AvgIpc"), 1.459147917027245, 1e-6, "cyclopropane AvgIpc");
    CHECK_NEAR(get_d("CC(=O)Oc1ccccc1C(=O)O", "NHOHCount"), 1.0, 1e-9, "aspirin NHOHCount");
    CHECK_NEAR(get_d("CC(=O)Oc1ccccc1C(=O)O", "NOCount"), 4.0, 1e-9, "aspirin NOCount");
    CHECK_NEAR(get_d("CC(=O)Oc1ccccc1C(=O)O", "fr_benzene"), 1.0, 1e-9, "aspirin fr_benzene");
    CHECK_NEAR(get_d("CC(=O)Oc1ccccc1C(=O)O", "fr_ester"), 1.0, 1e-9, "aspirin fr_ester");
    CHECK_NEAR(get_d("CC(=O)Oc1ccccc1C(=O)O", "fr_Ar_COO"), 1.0, 1e-9, "aspirin fr_Ar_COO");
    CHECK_NEAR(get_d("CC(=O)Oc1ccccc1C(=O)O", "fr_C_O"), 2.0, 1e-9, "aspirin fr_C_O");
    CHECK_NEAR(get_d("CC(=O)Oc1ccccc1C(=O)O", "fr_C_O_noCOO"), 1.0, 1e-9, "aspirin fr_C_O_noCOO");
    CHECK_NEAR(get_d("CC(=O)Nc1ccc(O)cc1", "NumAmideBonds"), 1.0, 1e-9, "paracetamol NumAmideBonds");
    CHECK_NEAR(get_d("CC(=O)Nc1ccc(O)cc1", "fr_phenol"), 1.0, 1e-9, "paracetamol fr_phenol");
    CHECK_NEAR(get_d("CC(=O)Nc1ccc(O)cc1", "fr_amide"), 1.0, 1e-9, "paracetamol fr_amide");
    CHECK_NEAR(get_d("c1ccc(Cl)cc1", "fr_halogen"), 1.0, 1e-9, "chlorobenzene fr_halogen");
    CHECK_NEAR(get_d("C1CCNCC1", "NumSaturatedHeterocycles"), 1.0, 1e-9, "piperidine sat het");
    CHECK_NEAR(get_d("C1CCNCC1", "fr_piperdine"), 1.0, 1e-9, "piperidine fr_piperdine");

    /* Verify Morgan fingerprint API & invariance */
    {
        char err[256] = {0};
        molecule_t* m1 = smiles_to_molecule("CC(=O)Oc1ccccc1C(=O)O", err, sizeof(err));
        molecule_t* m2 = smiles_to_molecule("O=C(O)c1ccccc1OC(=O)C", err, sizeof(err));
        uint64_t b1[256], b2[256];
        int c1 = molecule_morgan_fingerprint(m1, 2, b1, 256);
        int c2 = molecule_morgan_fingerprint(m2, 2, b2, 256);
        CHECK(c1 > 0 && c1 == c2, "Morgan fingerprint count matches across SMILES order");
        molecule_free(m1); molecule_free(m2);
    }

    /* Invariance across atom order, Kekule, explicit H */
    const char* sample[] = {
        "MaxAbsEStateIndex", "MinAbsEStateIndex", "MaxAbsPartialCharge", "MinAbsPartialCharge",
        "Chi0n", "Chi1n", "Chi2n", "Chi3n", "Chi4n",
        "FpDensityMorgan1", "FpDensityMorgan2", "FpDensityMorgan3",
        "Ipc", "AvgIpc", "NHOHCount", "NOCount", "NumAmideBonds", "Phi",
        "fr_benzene", "fr_ester", "fr_Ar_COO", "fr_C_O", "fr_amide", "fr_phenol", "fr_halogen"
    };
    int ns = (int)(sizeof(sample) / sizeof(sample[0]));
    check_invariance("CC(=O)Oc1ccccc1C(=O)O", "O=C(O)c1ccccc1OC(=O)C", sample, ns);
    check_invariance("c1ccccc1", "C1=CC=CC=C1", sample, ns);
    check_invariance("CCO", "[H]OC([H])([H])C([H])([H])[H]", sample, ns);

    printf("test_rdkit_classic: %d passed, %d failed\n", g_pass, g_fail);
    return g_fail ? 1 : 0;
}
