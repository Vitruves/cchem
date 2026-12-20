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
    if (st != CCHEM_OK || !isfinite(val.d)) {
        fprintf(stderr, "Compute failed or non-finite: %s on %s\n", name, smiles);
        g_fail++;
        return NAN;
    }
    return val.d;
}

static bool is_frontier(const char* s) {
    return strncmp(s, "Chiral3D_", 9) == 0 ||
           strncmp(s, "MetabSOM_", 9) == 0 ||
           strncmp(s, "TautPka_", 8) == 0 ||
           strncmp(s, "AnisoNC_", 8) == 0 ||
           strncmp(s, "InfoWalk_", 9) == 0 ||
           strncmp(s, "TopoShape_", 10) == 0;
}

static void collect_frontier_defs(const descriptor_def_t** out, int* count, int cap) {
    int total = descriptor_count();
    const descriptor_def_t** all = malloc((size_t)total * sizeof(*all));
    int n = descriptor_get_all(all, total);
    int k = 0;
    for (int i = 0; i < n && k < cap; i++) {
        if (is_frontier(all[i]->name)) out[k++] = all[i];
    }
    free(all);
    *count = k;
}

static double max_diff_smiles(const char* s1, const char* s2,
                              const descriptor_def_t* const* defs, int nd) {
    char err[256] = {0};
    molecule_t* m1 = smiles_to_molecule(s1, err, sizeof(err));
    molecule_t* m2 = smiles_to_molecule(s2, err, sizeof(err));
    if (!m1 || !m2) {
        if (m1) molecule_free(m1);
        if (m2) molecule_free(m2);
        return 1e9;
    }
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
                fprintf(stderr, "  DIFF %s: %.12g vs %.12g (diff=%.3e) on %s vs %s\n",
                        defs[i]->name, v1[i].d, v2[i].d, d, s1, s2);
            }
        }
    }
    free(v1); free(v2);
    molecule_free(m1); molecule_free(m2);
    return md;
}

int main(void) {
    descriptors_init();

    const descriptor_def_t* defs[256];
    int nd = 0;
    collect_frontier_defs(defs, &nd, 256);
    CHECK(nd == 104, "Exactly 104 qsar_frontier descriptors registered");

    /* 1. Chiral3D_ physical sanity */
    CHECK(get_desc("CC(N)C(=O)O", "Chiral3D_StereoDensity") > 0.1,
          "Alanine has stereogenic center");
    CHECK(get_desc("OC1CCCCC1Br", "Chiral3D_RingStereoFrac") > 0.9,
          "2-bromocyclohexanol stereocenters are in ring");
    CHECK(get_desc("OC1CCCCC1Br", "Chiral3D_AdjStereoPairs") >= 1.0,
          "2-bromocyclohexanol has vicinal stereocenter pair");
    CHECK(get_desc("c1ccc(Cc2ccccc2)cc1", "Chiral3D_Sp3ElbowFrac") > 0.5,
          "Diphenylmethane has inter-ring sp3 elbow");
    CHECK(get_desc("c1ccc(Oc2ccccc2)cc1", "Chiral3D_ElbowPolMean") >
          get_desc("c1ccc(Cc2ccccc2)cc1", "Chiral3D_ElbowPolMean"),
          "Diphenyl ether elbow has higher polarity than diphenylmethane");
    CHECK(get_desc("c1ccc(-c2ccccc2)cc1", "Chiral3D_Sp3ElbowFrac") == 0.0,
          "Biphenyl has zero sp3 elbow");

    /* 2. MetabSOM_ physical sanity */
    CHECK(get_desc("Cc1ccccc1", "MetabSOM_MinBDE") < 91.0,
          "Toluene has benzylic C-H BDE < 91 kcal/mol");
    CHECK(get_desc("Fc1ccc(F)cc1", "MetabSOM_AromBlockRatio") > 1.5,
          "1,4-Difluorobenzene has high aromatic halogen blocking ratio");
    CHECK(get_desc("CN1CCCCC1", "MetabSOM_AlphaN_CH") >= 3.0,
          "N-methylpiperidine has >= 3 alpha-N C-H soft spots");
    CHECK(get_desc("CN1CCCCC1", "MetabSOM_DealkylRatio") > 0.5,
          "N-methylpiperidine soft spots are dominated by N-dealkylation");

    /* 3. TautPka_ physical sanity */
    CHECK(get_desc("NCC(=O)O", "TautPka_ZwitterFrac74") > 0.5,
          "Glycine is predominantly zwitterionic at pH 7.4");
    CHECK(get_desc("NCC(=O)O", "TautPka_AcidBaseDist") > 1.0,
          "Glycine has nonzero acid-base topological distance");
    CHECK(get_desc("CC(=O)CC(=O)C", "TautPka_KetoEnolCnt") >= 2.0,
          "Acetylacetone has keto-enol tautomer motifs");
    CHECK(get_desc("NC(=N)c1ccccc1", "TautPka_AmidineShiftCnt") >= 1.0,
          "Benzamidine has amidine 1,3-H tautomer shift");
    CHECK(get_desc("c1ccncc1", "TautPka_PosFrac50") > 0.4,
          "Pyridine is substantially protonated at endosomal pH 5.0");

    /* 4. AnisoNC_ physical sanity */
    CHECK(get_desc("COc1ccccc1", "AnisoNC_QuadMin") < -0.35,
          "Anisole has electron-rich negative aryl quadrupole");
    CHECK(get_desc("c1cncnc1", "AnisoNC_QuadMax") > 0.2,
          "Pyrimidine has electron-poor positive aryl quadrupole");
    CHECK(get_desc("COc1ccc(-c2cncnc2)cc1", "AnisoNC_QuadSpan") > 0.5,
          "Anisyl-pyrimidine has strong quadrupole span");
    CHECK(get_desc("COc1ccc(-c2cncnc2)cc1", "AnisoNC_QuadGradMax") > 0.2,
          "Anisyl-pyrimidine has strong inter-ring quadrupole gradient");
    CHECK(get_desc("c1cncnc1", "AnisoNC_PolarCH_Cnt") >= 1.0,
          "Pyrimidine has activated polarized C-H donors");
    CHECK(get_desc("COCCSC", "AnisoNC_ChalcLock14") >= 1.0,
          "2-methoxyethyl methyl sulfide has 1,4-S...O chalcogen lock");
    CHECK(get_desc("NCCc1ccccc1", "AnisoNC_CationPi_Pot") > 0.05,
          "Phenethylamine has positive cation-pi folding potential");

    /* 5. InfoWalk_ physical sanity */
    CHECK(get_desc("CC(C)Cc1ccc(C(C)C(=O)O)cc1", "InfoWalk_PR_Top1Pol") > 0.05,
          "Ibuprofen has focused polar PageRank peak");
    CHECK(get_desc("CC(C)Cc1ccc(C(C)C(=O)O)cc1", "InfoWalk_PR_AromSpill") > 0.05,
          "Ibuprofen has nonzero aromatic PageRank spill");
    CHECK(get_desc("c1ccccc1", "InfoWalk_NB_Ret6") > 0.5,
          "Benzene has exact 6-step non-backtracking closed returns");
    CHECK(get_desc("c1ccc2ccccc2c1", "InfoWalk_NB_RetAsym") > 0.01,
          "Naphthalene has asymmetric per-edge 6-step return distribution");
    CHECK(get_desc("COc1ccc([N+](=O)[O-])cc1", "InfoWalk_PR_CosEwgEdg") > 0.1,
          "4-Nitroanisole has strong push-pull EWG-EDG PageRank overlap");

    /* 6. TopoShape_ physical sanity */
    CHECK(get_desc("COc1cc2ncnc(Nc3ccc(F)c(Cl)c3)c2cc1OCCCN1CCOCC1", "TopoShape_FrondLenMean") > 1.0,
          "Gefitinib has multi-atom acyclic fronds off 2-core");
    CHECK(get_desc("COc1cc2ncnc(Nc3ccc(F)c(Cl)c3)c2cc1OCCCN1CCOCC1", "TopoShape_CoreMassFrac") > 0.1,
          "Gefitinib has well-defined inner core mass fraction");
    CHECK(get_desc("OCCCCCc1ccccc1", "TopoShape_RimPolarRatio") > 0.5,
          "5-phenylpentan-1-ol places polarity on outer radial rim");

    /* 7. Strict atom-order permutation invariance (< 1e-8) */
    CHECK(max_diff_smiles(
            "COc1cc2ncnc(Nc3ccc(F)c(Cl)c3)c2cc1OCCCN1CCOCC1",
            "O1CCN(CCCOc2cc3c(Nc4ccc(F)c(Cl)c4)ncnc3cc2OC)CC1", defs, nd) < 1e-8,
          "Atom-order invariance on Gefitinib");
    CHECK(max_diff_smiles(
            "CC(C)Cc1ccc(C(C)C(=O)O)cc1",
            "OC(=O)C(C)c1ccc(CC(C)C)cc1", defs, nd) < 1e-8,
          "Atom-order invariance on Ibuprofen");
    CHECK(max_diff_smiles(
            "CC1(C)SC2C(NC(=O)Cc3ccccc3)C(=O)N2C1C(=O)O",
            "OC(=O)C1N2C(=O)C(NC(=O)Cc3ccccc3)C2SC1(C)C", defs, nd) < 1e-8,
          "Atom-order invariance on Penicillin G");
    CHECK(max_diff_smiles(
            "CN1CCC23c4c5ccc(O)c4OC2C(O)C=CC3C1C5",
            "Oc1ccc2c3c1OC1C(O)C=CC4C(C2)N(C)CCC341", defs, nd) < 1e-8,
          "Atom-order invariance on Morphine");

    /* 8. Kekule & explicit-H invariance (< 1e-8) */
    CHECK(max_diff_smiles(
            "COc1ccc(-c2cncnc2)cc1",
            "COC1=CC=C(C2=CN=CN=C2)C=C1", defs, nd) < 1e-8,
          "Kekule vs aromatic invariance on anisyl-pyrimidine");
    CHECK(max_diff_smiles(
            "CC(N)C(=O)O",
            "[CH3][CH]([NH2])C(=O)[OH]", defs, nd) < 1e-8,
          "Explicit-H vs implicit-H invariance on Alanine");

    /* 9. Batch vs solo exact parity (< 1e-12) */
    {
        char err[256] = {0};
        molecule_t* mol = smiles_to_molecule(
            "COc1cc2ncnc(Nc3ccc(F)c(Cl)c3)c2cc1OCCCN1CCOCC1", err, sizeof(err));
        descriptor_value_t* batch = calloc((size_t)nd, sizeof(*batch));
        descriptors_compute_resolved(mol, defs, nd, batch);
        double max_bs = 0.0;
        for (int i = 0; i < nd; i++) {
            descriptor_value_t solo = {0};
            descriptor_compute(mol, defs[i]->name, &solo);
            double d = fabs(batch[i].d - solo.d);
            if (d > max_bs) max_bs = d;
        }
        CHECK(max_bs < 1e-12, "Batch == solo exact parity (< 1e-12)");
        free(batch);
        molecule_free(mol);
    }

    /* 10. Edge cases + heap fallback (n > 128 and n = 250) */
    const char* edges[] = { "C", "[Na+]", "O", "CC(=O)[O-].[Na+]", "C#N" };
    bool edge_ok = true;
    for (int e = 0; e < 5; e++) {
        char err[256] = {0};
        molecule_t* mol = smiles_to_molecule(edges[e], err, sizeof(err));
        if (!mol) { edge_ok = false; continue; }
        descriptor_value_t* v = calloc((size_t)nd, sizeof(*v));
        descriptors_compute_resolved(mol, defs, nd, v);
        for (int i = 0; i < nd; i++) if (!isfinite(v[i].d)) edge_ok = false;
        free(v);
        molecule_free(mol);
    }
    CHECK(edge_ok, "Edge cases (single atom, ions, salts, nitrile) finite");

    /* Giant molecule n = 200 (exercises heap allocation path > QFR_STACK_ATOMS=128) */
    {
        char giant[512];
        int pos = 0;
        for (int i = 0; i < 200; i++) giant[pos++] = (i % 15 == 0) ? 'O' : 'C';
        giant[pos] = '\0';
        char err[256] = {0};
        molecule_t* mol = smiles_to_molecule(giant, err, sizeof(err));
        bool ok_g = (mol != NULL);
        if (mol) {
            descriptor_value_t* v = calloc((size_t)nd, sizeof(*v));
            descriptors_compute_resolved(mol, defs, nd, v);
            for (int i = 0; i < nd; i++) if (!isfinite(v[i].d)) ok_g = false;
            free(v);
            molecule_free(mol);
        }
        CHECK(ok_g, "Giant polymer n=200 heap path finite and safe");
    }

    printf("test_qsar_frontier: %d passed, %d failed\n", g_pass, g_fail);
    return g_fail == 0 ? 0 : 1;
}
