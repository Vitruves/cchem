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

static bool is_chemphys(const char* s) {
    return strncmp(s, "VSEPR_", 6) == 0 ||
           strncmp(s, "Strain_", 7) == 0 ||
           strncmp(s, "NBO_", 4) == 0 ||
           strncmp(s, "HSAB_", 5) == 0 ||
           strncmp(s, "CovMet_", 7) == 0 ||
           strncmp(s, "PiCirc_", 7) == 0 ||
           strncmp(s, "SterCone_", 9) == 0 ||
           strncmp(s, "DipVSEPR_", 9) == 0 ||
           strncmp(s, "GordyVib_", 9) == 0 ||
           strncmp(s, "ChemSite_", 9) == 0;
}

static void collect_defs(const descriptor_def_t** out, int* count, int cap) {
    int total = descriptor_count();
    const descriptor_def_t** all = malloc((size_t)total * sizeof(*all));
    int n = descriptor_get_all(all, total);
    int k = 0;
    for (int i = 0; i < n && k < cap; i++) {
        if (is_chemphys(all[i]->name)) out[k++] = all[i];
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

    const descriptor_def_t* defs[128];
    int nd = 0;
    collect_defs(defs, &nd, 128);
    CHECK(nd == 50, "Exactly 50 qsar_chemphys champion descriptors registered");

    /* Physical sanity across all 10 specialized chemistry domains */
    CHECK(get_desc("CC(C)(C)C", "VSEPR_TolmanOmega_Mean") >
          get_desc("C#CC#C", "VSEPR_TolmanOmega_Mean"),
          "Neopentane has larger VSEPR Tolman solid-angle crowding than diacetylene");
    CHECK(get_desc("Cc1ccccc1", "VSEPR_SN_Trans43_Frac") > 0.05,
          "Toluene has SN=4 to SN=3 transition bond");
    CHECK(get_desc("C1CC1C2CCCCC2", "Strain_Baeyer_Gini") > 0.3,
          "Cyclopropylcyclohexane concentrates Baeyer strain on 3-ring");
    CHECK(get_desc("CC(=O)NC", "NBO_NPiStar_Dens") > 0.1,
          "N-methylacetamide has strong amide n->pi* delocalization");
    CHECK(get_desc("O=C(O)c1ccccc1O", "HSAB_Omega_RimDiff") > 0.0,
          "Salicylic acid places high Parr electrophilicity on outer rim");
    CHECK(get_desc("C#CC#C", "CovMet_Contraction_Mean") >
          get_desc("CCCCCC", "CovMet_Contraction_Mean"),
          "Alkyne has stronger Schomaker-Stevenson covalent contraction than alkane");
    CHECK(get_desc("c1ccccc1", "PiCirc_ClarSextet_Frac") > 0.99,
          "Benzene is 100% Clar aromatic sextet");
    CHECK(get_desc("CC(C)(C)c1ccccc1", "SterCone_Bmin_Std") >
          get_desc("N#Cc1ccccc1", "SterCone_Bmin_Std"),
          "tert-Butylbenzene has higher Sterimol B1 dispersion than cyanobenzene");
    CHECK(get_desc("ClC(Cl)(Cl)Cl", "DipVSEPR_CancelRatio") <
          get_desc("CCl", "DipVSEPR_CancelRatio") - 0.3,
          "Symmetric CCl4 cancels central VSEPR tetrahedral dipoles vs CCl");
    CHECK(get_desc("CC(=O)C", "DipVSEPR_CancelRatio") > 0.3,
          "Acetone retains net VSEPR carbonyl dipole");
    CHECK(get_desc("c1ccccc1", "GordyVib_K_RingRatio") == 1.0 &&
          get_desc("Cc1ccccc1", "GordyVib_K_RingRatio") > 1.1,
          "Aromatic ring bonds are stiffer than acyclic C-C in Gordy force constant");
    CHECK(get_desc("OCC(=O)O", "ChemSite_ProtH_Mean") > 0.8,
          "Glycolic acid has strong pure Pauling-EN protic H acidity");

    /* Strict atom-order permutation invariance (< 1e-8) */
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
    CHECK(max_diff_smiles(
            "Oc1ccc(CCc2ccc(O)cc2)cc1",
            "c1cc(O)ccc1CCc2ccc(O)cc2", defs, nd) < 1e-8,
          "Atom-order invariance on symmetric homodimer");

    /* Kekule & explicit-H invariance (< 1e-8) */
    CHECK(max_diff_smiles(
            "COc1ccc(-c2cncnc2)cc1",
            "COC1=CC=C(C2=CN=CN=C2)C=C1", defs, nd) < 1e-8,
          "Kekule vs aromatic invariance on anisyl-pyrimidine");
    CHECK(max_diff_smiles(
            "CC(N)C(=O)O",
            "[CH3][CH]([NH2])C(=O)[OH]", defs, nd) < 1e-8,
          "Explicit-H vs implicit-H invariance on Alanine");

    /* Batch == solo exact parity (< 1e-12) */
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

    /* Edge cases + giant polymer (n=200 > QCP_STACK_ATOMS=128) */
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
    CHECK(edge_ok, "Edge cases finite");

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

    printf("test_qsar_chemphys: %d passed, %d failed\n", g_pass, g_fail);
    return g_fail == 0 ? 0 : 1;
}
