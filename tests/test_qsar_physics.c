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

static double get_desc(const char* smiles, const char* name) {
    char err[256] = {0};
    molecule_t* mol = smiles_to_molecule(smiles, err, sizeof(err));
    if (!mol) { fprintf(stderr, "Parse failed: %s\n", smiles); g_fail++; return NAN; }
    descriptor_value_t val = {0};
    cchem_status_t st = descriptor_compute(mol, name, &val);
    molecule_free(mol);
    if (st != CCHEM_OK) { fprintf(stderr, "Compute failed: %s\n", name); g_fail++; return NAN; }
    return val.d;
}

static bool is_physics_name(const char* name) {
    return strncmp(name, "Ricci_", 6) == 0 ||
           strncmp(name, "Phonon_", 7) == 0 ||
           strncmp(name, "SpecDim_", 8) == 0 ||
           strncmp(name, "PersHom_", 8) == 0 ||
           strncmp(name, "SolvGB_", 7) == 0;
}

static int collect_physics_defs(const descriptor_def_t** out, int cap) {
    const descriptor_def_t* all[MAX_DESCRIPTORS];
    int n_all = descriptor_get_all(all, MAX_DESCRIPTORS);
    int k = 0;
    for (int i = 0; i < n_all && k < cap; i++) {
        if (is_physics_name(all[i]->name)) out[k++] = all[i];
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
    if (!m1 || !m2) { if (m1) molecule_free(m1); if (m2) molecule_free(m2); return; }
    descriptor_value_t v1[200], v2[200];
    CHECK(descriptors_compute_resolved(m1, defs, n_defs, v1) == CCHEM_OK, label);
    CHECK(descriptors_compute_resolved(m2, defs, n_defs, v2) == CCHEM_OK, label);
    double max_d = 0.0;
    const char* worst = "";
    bool ok = true;
    for (int i = 0; i < n_defs; i++) {
        if (!isfinite(v1[i].d) || !isfinite(v2[i].d)) { ok = false; worst = defs[i]->name; break; }
        double d = fabs(v1[i].d - v2[i].d);
        if (d > max_d) { max_d = d; worst = defs[i]->name; }
    }
    if (!ok || max_d > tol) {
        fprintf(stderr, "FAIL: %s invariance max_diff=%.3e (worst=%s)\n", label, max_d, worst);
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
    CHECK(total >= 3349, "Total registered descriptors >= 3349");

    const descriptor_def_t* pdefs[200];
    int np = collect_physics_defs(pdefs, 200);
    printf("qsar_physics descriptors found: %d\n", np);
    CHECK(np == 128, "Exactly 128 qsar_physics descriptors registered");

    /* 1. Physical sanity checks across all 5 untouched domains */
    /* Ricci curvature: cyclopropane (triangle, positive!) > linear hexane (negative bottlenecks!) */
    CHECK(get_desc("C1CC1", "Ricci_OR_Mean") > get_desc("CCCCCC", "Ricci_OR_Mean"),
          "Cyclopropane OR curvature > n-hexane");
    CHECK(get_desc("c1ccc(CCc2ccccc2)cc1", "Ricci_OR_Min") < 0.0,
          "Bibenzyl linker has negative Ollivier-Ricci bottleneck");

    /* Phonons & Thermal B-factors: rigid adamantane stiffer (higher w1, lower BFac_Max) than n-decane */
    CHECK(get_desc("C1C2CC3CC1CC(C2)C3", "Phonon_W1") > get_desc("CCCCCCCCCC", "Phonon_W1"),
          "Adamantane breathing frequency w1 > n-decane");
    CHECK(get_desc("CCCCCCCCCC", "Phonon_BFac_Max") > get_desc("c1ccccc1", "Phonon_BFac_Max"),
          "Floppy n-decane B-factor max > rigid benzene");
    CHECK(get_desc("CCCCCCCCCC", "Phonon_Svib_HighT") > get_desc("c1ccccc1", "Phonon_Svib_HighT"),
          "Floppy n-decane vibrational entropy > rigid benzene");

    /* Spectral dimension: globular adamantane > linear chain */
    CHECK(get_desc("C1C2CC3CC1CC(C2)C3", "SpecDim_Ds20") > get_desc("CCCCCCCCCC", "SpecDim_Ds20"),
          "Adamantane spectral dimension > linear decane");
    CHECK(get_desc("c1ccccc1", "SpecDim_CTQW_15") >= 0.0 && get_desc("c1ccccc1", "SpecDim_CTQW_15") <= 1.0 + 1e-9,
          "CTQW return fidelity bounded in [0, 1]");

    /* 0D Persistent Homology: two separated OH groups (HOCCCCOH) have L2 > 0 vs single OH (CCCCOH) L2 == 0 */
    CHECK(get_desc("OCCCCO", "PersHom_TPSA_L2") > 10.0,
          "1,4-butanediol has 2nd polar TPSA peak L2 > 10");
    CHECK(get_desc("CCCCO", "PersHom_TPSA_L2") < 1e-9,
          "1-butanol has single polar TPSA peak L2 == 0");

    /* 2D Generalized-Born solvation: polar urea has much more favorable (negative) TotalE than hexane */
    CHECK(get_desc("NC(=O)N", "SolvGB_TotalE") < get_desc("CCCCCC", "SolvGB_TotalE"),
          "Urea GB solvation energy more negative than hexane");
    CHECK(get_desc("C1C2CC3CC1CC(C2)C3", "SolvGB_BornR_Mean") > get_desc("CC", "SolvGB_BornR_Mean"),
          "Larger caged adamantane has larger mean Born radius than ethane");

    /* 2. Strict invariance (atom-order, Kekule, explicit-H) across ALL 128 descriptors */
    check_pair_invariance(
        "COc1cc2ncnc(Nc3ccc(F)c(Cl)c3)c2cc1OCC",
        "CCOc1cc2c(Nc3ccc(F)c(Cl)c3)ncnc2cc1OC",
        pdefs, np, 1e-8, "Atom-order EGFR quinazoline");
    check_pair_invariance(
        "c1ccc2ncncc2c1",
        "C1=CC=C2N=CN=CC2=C1",
        pdefs, np, 1e-8, "Kekule quinazoline");
    check_pair_invariance(
        "c1ccccc1O",
        "[H]Oc1c([H])c([H])c([H])c([H])c1[H]",
        pdefs, np, 1e-8, "Explicit-H phenol");

    /* 3. Batch == Solo exact match (< 1e-12) */
    {
        char err[256] = {0};
        molecule_t* mol = smiles_to_molecule("COc1cc2ncnc(Nc3ccc(F)c(Cl)c3)c2cc1OCC", err, sizeof(err));
        CHECK(mol != NULL, "Batch/solo mol parsed");
        descriptor_value_t bv[200];
        CHECK(descriptors_compute_resolved(mol, pdefs, np, bv) == CCHEM_OK, "Batch ok");
        double max_bs = 0.0;
        for (int i = 0; i < np; i++) {
            descriptor_value_t sv = {0};
            CHECK(descriptor_compute(mol, pdefs[i]->name, &sv) == CCHEM_OK, "Solo ok");
            double d = fabs(bv[i].d - sv.d);
            if (d > max_bs) max_bs = d;
        }
        CHECK(max_bs <= 1e-12, "Batch == Solo exact match across all 128 descriptors");
        molecule_free(mol);
    }

    /* 4. Edge cases + heap fallback (n=150 & n=250) */
    const char* edges[] = {"C", "[Na+]", "CO", "O=O", "CCO.Cl", "c1ccccc1.O.O"};
    for (size_t e = 0; e < sizeof(edges) / sizeof(edges[0]); e++) {
        char err[256] = {0};
        molecule_t* mol = smiles_to_molecule(edges[e], err, sizeof(err));
        CHECK(mol != NULL, "Edge parsed");
        descriptor_value_t v[200];
        CHECK(descriptors_compute_resolved(mol, pdefs, np, v) == CCHEM_OK, "Edge computed");
        bool fin = true;
        for (int i = 0; i < np; i++) if (!isfinite(v[i].d)) { fin = false; break; }
        CHECK(fin, "Edge 100% finite");
        molecule_free(mol);
    }
    for (int len = 150; len <= 250; len += 100) {
        char* smi = malloc((size_t)len + 16);
        for (int i = 0; i < len; i++) smi[i] = (i % 6 == 0) ? 'O' : 'C';
        smi[len] = '\0';
        char err[256] = {0};
        molecule_t* mol = smiles_to_molecule(smi, err, sizeof(err));
        CHECK(mol != NULL, "Giant polymer parsed");
        descriptor_value_t v[200];
        CHECK(descriptors_compute_resolved(mol, pdefs, np, v) == CCHEM_OK, "Giant polymer computed");
        bool fin = true;
        for (int i = 0; i < np; i++) if (!isfinite(v[i].d)) { fin = false; break; }
        CHECK(fin, "Giant polymer 100% finite");
        molecule_free(mol);
        free(smi);
    }

    printf("test_qsar_physics: %d passed, %d failed\n", g_pass, g_fail);
    descriptors_cleanup();
    return g_fail == 0 ? 0 : 1;
}
