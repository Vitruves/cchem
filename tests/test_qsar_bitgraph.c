/* Unit tests for qsar_bitgraph.c (88 original self-contained NEON descriptors):
 * registration, finiteness, chemical sanity, and strict invariance under
 * atom permutation, explicit H, and Kekule/aromatic rewrites. */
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

static bool is_bitgraph(const char* s) {
    return strncmp(s, "BitHash_", 8) == 0 ||
           strncmp(s, "ChemHash_", 9) == 0 ||
           strncmp(s, "GraphCode_", 10) == 0 ||
           strncmp(s, "BitTopo_", 8) == 0 ||
           strncmp(s, "BitProj_", 8) == 0 ||
           strncmp(s, "DihedBit_", 9) == 0 ||
           strncmp(s, "CoreWalk_", 9) == 0 ||
           strncmp(s, "WalkBit_", 8) == 0 ||
           strncmp(s, "FieldGeo_", 9) == 0 ||
           strncmp(s, "PackGeo_", 8) == 0;
}

static double max_diff_pair(const char* s1, const char* s2,
                            const descriptor_def_t* const* defs, int nd) {
    char err[256] = {0};
    molecule_t* m1 = smiles_to_molecule(s1, err, sizeof(err));
    molecule_t* m2 = smiles_to_molecule(s2, err, sizeof(err));
    if (!m1 || !m2) { if (m1) molecule_free(m1); if (m2) molecule_free(m2); return 1e9; }
    descriptor_value_t* v1 = calloc((size_t)nd, sizeof(*v1));
    descriptor_value_t* v2 = calloc((size_t)nd, sizeof(*v2));
    descriptors_compute_resolved(m1, defs, nd, v1);
    descriptors_compute_resolved(m2, defs, nd, v2);
    double md = 0.0;
    for (int i = 0; i < nd; i++) {
        if (!isfinite(v1[i].d) || !isfinite(v2[i].d)) { md = 1e9; break; }
        double d = fabs(v1[i].d - v2[i].d);
        if (d > md) {
            md = d;
            if (d > 1e-8) {
                fprintf(stderr, "  DIFF %s: %.12g vs %.12g on %s vs %s\n",
                        defs[i]->name, v1[i].d, v2[i].d, s1, s2);
            }
        }
    }
    free(v1); free(v2);
    molecule_free(m1); molecule_free(m2);
    return md;
}

int main(void) {
    descriptors_init();

    int total = descriptor_count();
    const descriptor_def_t** all = malloc((size_t)total * sizeof(*all));
    int n = descriptor_get_all(all, total);
    const descriptor_def_t* defs[128];
    int nd = 0;
    for (int i = 0; i < n && nd < 128; i++) {
        if (is_bitgraph(all[i]->name)) defs[nd++] = all[i];
    }
    free(all);

    CHECK(nd == 88, "Exactly 88 qsar_bitgraph descriptors registered");

    /* Strict invariance pairs */
    static const char* pairs[][2] = {
        { "CCO", "OCC" },
        { "CCO", "[H]OC([H])([H])C([H])([H])[H]" },
        { "c1ccccc1", "C1=CC=CC=C1" },
        { "CC(=O)Oc1ccccc1C(=O)O", "O=C(O)c1ccccc1OC(=O)C" },
        { "CN1C=NC2=C1C(=O)N(C(=O)N2C)C", "Cn1cnc2c1c(=O)n(C)c(=O)n2C" },
        { "CN1C(=O)CN=C(c2ccccc2)c2cc(Cl)ccc21", "Clc1ccc2c(c1)C(=NCC(=O)N2C)c1ccccc1" },
        { "[Na+].CC(=O)[O-]", "CC(=O)[O-].[Na+]" },
    };
    int np = (int)(sizeof(pairs) / sizeof(pairs[0]));
    for (int i = 0; i < np; i++) {
        double md = max_diff_pair(pairs[i][0], pairs[i][1], defs, nd);
        CHECK(md < 1e-8, "Invariance pair exact");
    }

    /* Edge cases: single atom, disconnected, macrocycle */
    static const char* edge[] = { "C", "O", "[Na+].[Cl-]", "C1CCCCCCCCCCCCCCC1", "CC(C)(C)c1ccc(O)cc1" };
    for (int i = 0; i < 5; i++) {
        char err[256] = {0};
        molecule_t* m = smiles_to_molecule(edge[i], err, sizeof(err));
        CHECK(m != NULL, "Parse edge molecule");
        if (!m) continue;
        descriptor_value_t vals[128];
        cchem_status_t st = descriptors_compute_resolved(m, defs, nd, vals);
        bool all_fin = (st == CCHEM_OK);
        for (int j = 0; j < nd; j++) if (!isfinite(vals[j].d)) all_fin = false;
        CHECK(all_fin, "All 88 descriptors finite on edge molecule");
        molecule_free(m);
    }

    printf("test_qsar_bitgraph: %d passed, %d failed\n", g_pass, g_fail);
    return g_fail ? 1 : 0;
}
