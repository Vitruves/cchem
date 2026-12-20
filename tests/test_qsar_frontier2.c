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

static bool is_frontier2(const char* s) {
    return strncmp(s, "Hodge_", 6) == 0 ||
           strncmp(s, "WaterShell_", 11) == 0 ||
           strncmp(s, "RotFlex_", 8) == 0 ||
           strncmp(s, "MotifGeo_", 9) == 0 ||
           strncmp(s, "SpecMom_", 8) == 0 ||
           strncmp(s, "GraphDyn_", 9) == 0;
}

static void collect_frontier2_defs(const descriptor_def_t** out, int* count, int cap) {
    int total = descriptor_count();
    const descriptor_def_t** all = malloc((size_t)total * sizeof(*all));
    int n = descriptor_get_all(all, total);
    int k = 0;
    for (int i = 0; i < n && k < cap; i++) {
        if (is_frontier2(all[i]->name)) out[k++] = all[i];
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
    collect_frontier2_defs(defs, &nd, 256);
    CHECK(nd == 107, "Exactly 107 qsar_frontier2 descriptors registered");

    /* 1. HodgeFlow_ physical sanity */
    CHECK(get_desc("CCCCO", "Hodge_CurlEnergy_BOQ") < 1e-9,
          "Acyclic butanol has zero Helmholtz-Hodge cyclic curl");
    CHECK(get_desc("c1ccccc1", "Hodge_CurlEnergy_BOQ") < 1e-9,
          "Symmetric benzene has zero Helmholtz-Hodge cyclic curl");
    CHECK(get_desc("O=c1cc[nH]c(=O)[nH]1", "Hodge_CurlFrac_TPSAEwg") > 1e-4,
          "Uracil heterocycle has nonzero cyclic curl in polar*dEWG flow");
    CHECK(get_desc("CCCCO", "Hodge_SignCut_Lipo") > 0.0,
          "Butanol has an amphiphilic lipophilic/hydrophilic sign boundary");

    /* 2. WaterShell_ physical sanity */
    CHECK(get_desc("CCCCCCCC", "WaterShell_DewetRiskIdx") > 0.99,
          "Octane is 100% dewetting hydrophobic core");
    CHECK(get_desc("OCC(O)CO", "WaterShell_DewetRiskIdx") < 0.01,
          "Glycerol has zero dry hydrophobic core");
    CHECK(get_desc("CCCCCCCCO", "WaterShell_HydroMaxPatchFrac") > 0.9,
          "Octanol has a single contiguous hydrophobic patch");
    CHECK(get_desc("OCCOCCO", "WaterShell_WaterBridge3_Dens") > 0.1,
          "Diethylene glycol has d=3 water-bridgeable polar pairs");

    /* 3. RotFlex_ physical sanity */
    CHECK(get_desc("c1ccc2c(O)ccnc2c1", "RotFlex_LockedHBD_HBA_Frac") > 0.99,
          "Rigid hydroxyquinoline locks HBD-HBA with 0 rotors");
    CHECK(get_desc("OCCCCCCN", "RotFlex_LockedHBD_HBA_Frac") < 0.01,
          "Flexible 6-aminohexanol has 0% rigidly locked HBD-HBA pairs");
    CHECK(get_desc("OCCCCCCN", "RotFlex_MeanRot_HBD_HBA") >= 4.0,
          "6-aminohexanol separates HBD and HBA by >=4 rotors");
    CHECK(get_desc("c1ccc(CCCc2ccccc2)cc1", "RotFlex_RigidBodyVolRatio") > 0.9,
          "1,3-Diphenylpropane has symmetric dumbbell rigid-body volume ratio ~1");

    /* 4. MotifGeo_ physical sanity */
    CHECK(get_desc("Cc1ccccc1C", "MotifGeo_RingSubstOrthoFrac") > 0.99,
          "o-Xylene has 100% ortho ring substituent pairs");
    CHECK(get_desc("Cc1cccc(C)c1", "MotifGeo_RingSubstMetaFrac") > 0.99,
          "m-Xylene has 100% meta ring substituent pairs");
    CHECK(get_desc("Cc1ccc(C)cc1", "MotifGeo_RingSubstParaFrac") > 0.99,
          "p-Xylene has 100% para ring substituent pairs");
    CHECK(get_desc("c1ccncc1", "MotifGeo_RingN_LonePairExp") > 0.99,
          "Pyridine has 100% exposed sp2 ring-N lone pair");
    CHECK(get_desc("Fc1ccccc1", "MotifGeo_HalAromVsAliph") > 0.99,
          "Fluorobenzene has 100% aromatic-attached halogen");
    CHECK(get_desc("CCCF", "MotifGeo_HalAromVsAliph") < 0.01,
          "1-Fluoropropane has 0% aromatic-attached halogen");

    /* 5. SpecMoment_ physical sanity */
    CHECK(get_desc("CC(C)Cc1ccc(C(C)C(=O)O)cc1", "SpecMom_Rayleigh_Rad") > 0.01,
          "Ibuprofen has positive Rayleigh smoothness for radial depth");
    CHECK(get_desc("CC(C)Cc1ccc(C(C)C(=O)O)cc1", "SpecMom_Freq_Lipo") > 0.1,
          "Ibuprofen has positive spectral frequency centroid for LogP");
    CHECK(fabs(get_desc("COc1ccc([N+](=O)[O-])cc1", "SpecMom_GradCos_LipoTPSA")) <= 1.0 + 1e-9,
          "Bond-gradient cosine bounded in [-1, 1]");

    /* 6. GraphDyn_ physical sanity */
    CHECK(get_desc("c1ccccc1", "GraphDyn_ArticFrac") == 0.0,
          "Benzene is 2-connected and has zero Tarjan articulation cut-vertices");
    CHECK(get_desc("c1ccc(-c2ccccc2)cc1", "GraphDyn_ArticFrac") > 0.1,
          "Biphenyl has 2 Tarjan articulation cut-vertices (2/12)");
    CHECK(get_desc("CC(C)(C)C", "GraphDyn_LeafParentDegMean") > 3.9,
          "Neopentane leaf parents have degree 4");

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
    /* Symmetric mass-tied dimer invariance */
    CHECK(max_diff_smiles(
            "Oc1ccc(CCc2ccc(O)cc2)cc1",
            "c1cc(O)ccc1CCc2ccc(O)cc2", defs, nd) < 1e-8,
          "Atom-order invariance on symmetric homodimer");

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

    /* 10. Edge cases & giant polymer (n=200 > QF2_STACK_ATOMS=128) */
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

    printf("test_qsar_frontier2: %d passed, %d failed\n", g_pass, g_fail);
    return g_fail == 0 ? 0 : 1;
}
