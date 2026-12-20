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

static int collect_binding_defs(const descriptor_def_t** out, int cap) {
    const descriptor_def_t* all[MAX_DESCRIPTORS];
    int n_all = descriptor_get_all(all, MAX_DESCRIPTORS);
    int k = 0;
    for (int i = 0; i < n_all && k < cap; i++) {
        if (strncmp(all[i]->name, "StericOcc_", 10) == 0) out[k++] = all[i];
    }
    return k;
}

static double max_abs_diff_pair(const char* smi_a, const char* smi_b,
                                const descriptor_def_t* const* defs, int nd) {
    char err[256] = {0};
    molecule_t* ma = smiles_to_molecule(smi_a, err, sizeof(err));
    molecule_t* mb = smiles_to_molecule(smi_b, err, sizeof(err));
    if (!ma || !mb) {
        if (ma) molecule_free(ma);
        if (mb) molecule_free(mb);
        return 1e9;
    }
    descriptor_value_t va[64], vb[64];
    descriptors_compute_resolved(ma, defs, nd, va);
    descriptors_compute_resolved(mb, defs, nd, vb);
    double md = 0.0;
    for (int i = 0; i < nd; i++) {
        if (!isfinite(va[i].d) || !isfinite(vb[i].d)) { md = 1e9; break; }
        double d = fabs(va[i].d - vb[i].d);
        if (d > md) md = d;
    }
    molecule_free(ma);
    molecule_free(mb);
    return md;
}

int main(void) {
    descriptors_init();

    const descriptor_def_t* defs[64];
    int nd = collect_binding_defs(defs, 64);
    CHECK(nd == 16, "Expected exactly 16 StericOcc_ descriptors");

    /* 1. Physical sanity: ortho vs meta vs para positional isomers (xylene / chloroaniline) */
    double ov_o = get_desc("Cc1ccccc1C", "StericOcc_OrthoVol");
    double mv_m = get_desc("Cc1cccc(C)c1", "StericOcc_MetaVol");
    double pv_p = get_desc("Cc1ccc(C)cc1", "StericOcc_ParaVol");
    CHECK(ov_o > 0.1 && get_desc("Cc1ccc(C)cc1", "StericOcc_OrthoVol") == 0.0, "o-xylene has OrthoVol > 0, p-xylene == 0");
    CHECK(mv_m > 0.1 && get_desc("Cc1ccccc1C", "StericOcc_MetaVol") == 0.0, "m-xylene has MetaVol > 0, o-xylene == 0");
    CHECK(pv_p > 0.1 && get_desc("Cc1ccccc1C", "StericOcc_ParaVol") == 0.0, "p-xylene has ParaVol > 0, o-xylene == 0");
    CHECK(get_desc("Cc1ccc(C)cc1", "StericOcc_ParaToOrthoRatio") >
          get_desc("Cc1ccccc1C", "StericOcc_ParaToOrthoRatio") * 5.0,
          "p-xylene has much larger ParaToOrthoRatio than o-xylene");

    /* Para electronic push-pull: 4-nitroaniline > 4-chlorotoluene > p-xylene */
    double pp_na = get_desc("Nc1ccc([N+](=O)[O-])cc1", "StericOcc_ParaPushPull");
    double pp_xy = get_desc("Cc1ccc(C)cc1", "StericOcc_ParaPushPull");
    CHECK(pp_na > pp_xy + 0.5, "4-nitroaniline has strong para push-pull > p-xylene");

    /* Biaryl dihedral twist: 2,2'-dimethylbiphenyl > unsubstituted biphenyl */
    double tw_di = get_desc("Cc1ccccc1-c1ccccc1C", "StericOcc_BiarylTwist");
    double tw_bi = get_desc("c1ccc(-c2ccccc2)cc1", "StericOcc_BiarylTwist");
    CHECK(tw_di > tw_bi + 1.0, "2,2'-dimethylbiphenyl has stronger biaryl twist than biphenyl");

    /* Warhead steric crowding: tert-butylamine > methylamine */
    double ba_tb = get_desc("CC(C)(C)N", "StericOcc_BaseAlphaCrowd");
    double ba_me = get_desc("CN", "StericOcc_BaseAlphaCrowd");
    double qw_tb = get_desc("CC(C)(C)N", "StericOcc_QuatNearWarhead");
    CHECK(ba_tb > ba_me + 3.0, "tert-butylamine has much higher BaseAlphaCrowd than methylamine");
    CHECK(qw_tb >= 1.0, "tert-butylamine has quaternary carbon next to warhead");

    /* 2. Atom-order permutation invariance */
    const char* perm_pairs[][2] = {
        { "C=CC(=O)Nc1ccc2ncnc(Nc3cc(F)c(Cl)c(Cl)c3)c2c1", "Clc1cc(Nc2ncnc3ccc(NC(=O)C=C)cc23)cc(F)c1Cl" },
        { "Cc1ccccc1-c1ccccc1C", "Cc1ccccc1c1ccccc1C" },
        { "O(C)c1cc(ccc1)C([NH2+]CC(O)C(NC(=O)c1ccccc1)Cc1ccccc1)(C)C", "COc1cccc(C(C)(C)[NH2+]CC(O)C(Cc2ccccc2)NC(=O)c2ccccc2)c1" }
    };
    for (int i = 0; i < 3; i++) {
        CHECK(max_abs_diff_pair(perm_pairs[i][0], perm_pairs[i][1], defs, nd) < 1e-8,
              "Atom-order permutation invariance < 1e-8");
    }

    /* 3. Kekule vs aromatic invariance */
    const char* kek_pairs[][2] = {
        { "Cc1ccc(C)cc1", "CC1=CC=C(C)C=C1" },
        { "Nc1ccc([N+](=O)[O-])cc1", "NC1=CC=C([N+](=O)[O-])C=C1" },
        { "Cc1ccccc1-c1ccccc1C", "CC1=CC=CC=C1C1=CC=CC=C1C" }
    };
    for (int i = 0; i < 3; i++) {
        CHECK(max_abs_diff_pair(kek_pairs[i][0], kek_pairs[i][1], defs, nd) < 1e-8,
              "Kekule vs aromatic invariance < 1e-8");
    }

    /* 4. Explicit vs implicit H invariance */
    const char* expl_pairs[][2] = {
        { "CC(C)(C)N", "[H]N([H])C(C([H])([H])[H])(C([H])([H])[H])C([H])([H])[H]" },
        { "Cc1ccc(C)cc1", "Cc1c([H])c([H])c(C)c([H])c1[H]" },
        { "Nc1ccc([N+](=O)[O-])cc1", "[H]N([H])c1c([H])c([H])c([N+](=O)[O-])c([H])c1[H]" }
    };
    for (int i = 0; i < 3; i++) {
        CHECK(max_abs_diff_pair(expl_pairs[i][0], expl_pairs[i][1], defs, nd) < 1e-8,
              "Explicit vs implicit H invariance < 1e-8");
    }

    /* 5. Batch == Solo equivalence */
    {
        char err[256] = {0};
        molecule_t* m = smiles_to_molecule("C=CC(=O)Nc1ccc2ncnc(Nc3cc(F)c(Cl)c(Cl)c3)c2c1", err, sizeof(err));
        CHECK(m != NULL, "Parse EGFR ligand");
        descriptor_value_t batch[64];
        descriptors_compute_resolved(m, defs, nd, batch);
        double md = 0.0;
        for (int i = 0; i < nd; i++) {
            descriptor_value_t solo = {0};
            descriptor_compute(m, defs[i]->name, &solo);
            double d = fabs(batch[i].d - solo.d);
            if (d > md) md = d;
        }
        CHECK(md < 1e-12, "Batch == Solo exact match < 1e-12");
        molecule_free(m);
    }

    /* 6. Edge cases & giant polymers (n=150, 250) */
    const char* edges[] = { "C", "N", "[Na+].[Cl-]", "c1ccccc1" };
    for (int e = 0; e < 4; e++) {
        char err[256] = {0};
        molecule_t* m = smiles_to_molecule(edges[e], err, sizeof(err));
        CHECK(m != NULL, "Parse edge");
        if (m) {
            descriptor_value_t vals[64];
            descriptors_compute_resolved(m, defs, nd, vals);
            bool ok = true;
            for (int i = 0; i < nd; i++) if (!isfinite(vals[i].d)) ok = false;
            CHECK(ok, "All edge values finite");
            molecule_free(m);
        }
    }
    int sizes[2] = { 150, 250 };
    for (int s = 0; s < 2; s++) {
        char big[512];
        int len = sizes[s];
        for (int i = 0; i < len; i++) big[i] = (i % 12 == 0) ? 'N' : 'C';
        big[len] = '\0';
        char err[256] = {0};
        molecule_t* m = smiles_to_molecule(big, err, sizeof(err));
        CHECK(m != NULL, "Parse giant polymer");
        if (m) {
            descriptor_value_t vals[64];
            descriptors_compute_resolved(m, defs, nd, vals);
            bool ok = true;
            for (int i = 0; i < nd; i++) if (!isfinite(vals[i].d)) ok = false;
            CHECK(ok, "All giant-polymer values finite");
            molecule_free(m);
        }
    }

    printf("test_qsar_binding: %d passed, %d failed\n", g_pass, g_fail);
    return (g_fail == 0) ? 0 : 1;
}
