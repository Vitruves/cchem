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

static bool is_qtf_name(const char* name) {
    return strncmp(name, "Torsion2D_", 10) == 0 ||
           strncmp(name, "WalkAsym_", 9) == 0 ||
           strncmp(name, "Kirchhoff_", 10) == 0 ||
           strncmp(name, "RingDual_", 9) == 0;
}

static int collect_qtf_defs(const descriptor_def_t** out, int cap) {
    const descriptor_def_t* all[MAX_DESCRIPTORS];
    int n_all = descriptor_get_all(all, MAX_DESCRIPTORS);
    int k = 0;
    for (int i = 0; i < n_all && k < cap; i++) {
        if (is_qtf_name(all[i]->name)) out[k++] = all[i];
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
    int nd = collect_qtf_defs(defs, 64);
    CHECK(nd == 28, "Expected exactly 28 qsar_topo_fields descriptors");

    /* 1. Physical sanity: Torsion2D hinge partition & barriers */
    double bal_diphen = get_desc("c1ccccc1CCc2ccccc2", "Torsion2D_HingeBalMax");
    double bal_tolu   = get_desc("CCc1ccccc1", "Torsion2D_HingeBalMax");
    CHECK(bal_diphen > 0.99 && bal_diphen > bal_tolu + 0.15,
          "Symmetric bibenzyl has central hinge balance ~1.0 > ethylbenzene");
    double bar_amide = get_desc("CC(=O)NC", "Torsion2D_BarrierMax");
    double bar_alk   = get_desc("CCCCCC", "Torsion2D_BarrierMax");
    CHECK(bar_amide >= 17.5 && bar_alk <= 3.5, "Amide barrier 18 kcal/mol >> alkane 3 kcal/mol");
    double pol_amph  = get_desc("CCCCCC(=O)O", "Torsion2D_PolarHingeMax");
    double pol_alk   = get_desc("CCCCCCCC", "Torsion2D_PolarHingeMax");
    CHECK(pol_amph > pol_alk + 0.05, "Amphiphilic hexanoic acid has positive PolarHingeMax");

    /* 2. Physical sanity: WalkAsym core vs periphery hitting-time depth */
    /* Central ether (CCCCCC-O-CCCCCC) has polar O at core (low depth), whereas
     * terminal alcohol (CCCCCCCCCCCC-O) has polar O at periphery (high depth)! */
    double d_core_pol = get_desc("CCCCCCOCCCCCC", "WalkAsym_CorePolDepth");
    double d_term_pol = get_desc("CCCCCCCCCCCCO", "WalkAsym_CorePolDepth");
    CHECK(d_term_pol > d_core_pol + 0.8,
          "Terminal alcohol has much higher peripheral CorePolDepth than central ether");

    /* 3. Physical sanity: Kirchhoff Sobolev H^-1 & cyclic rigidity */
    double rig_naph = get_desc("c1ccc2ccccc2c1", "Kirchhoff_Rigid_RR");
    double rig_biph = get_desc("c1ccc(CCCc2ccccc2)cc1", "Kirchhoff_Rigid_RR");
    CHECK(rig_naph > 0.0 && rig_naph < rig_biph,
          "Fused naphthalene has lower R_eff/d (higher cyclic redundancy) than linked rings");
    CHECK(get_desc("c1ccc(CCN)cc1", "Kirchhoff_Reff_PR") > 0.5,
          "Phenethylamine has positive Base-Arom effective resistance");

    /* 4. Physical sanity: RingDual spiro, free pi-stacking, max comp */
    CHECK(fabs(get_desc("C1CCC2(C1)CCCC2", "RingDual_SpiroAtoms") - 1.0) < 1e-9,
          "Spiro[4.4]nonane has exactly 1 spiro atom");
    CHECK(fabs(get_desc("c1ccc2ccccc2c1", "RingDual_SpiroAtoms")) < 1e-9,
          "Naphthalene has 0 spiro atoms");
    CHECK(fabs(get_desc("c1ccccc1", "RingDual_FreePiFrac") - 1.0) < 1e-9,
          "Benzene has 100% free pi-stacking atoms");
    CHECK(fabs(get_desc("Clc1c(Cl)c(Cl)c(Cl)c(Cl)c1Cl", "RingDual_FreePiFrac")) < 1e-9,
          "Hexachlorobenzene has 0% free pi-stacking atoms");

    /* 5. Atom-order permutation invariance */
    const char* perm_pairs[][2] = {
        { "CC(=O)Oc1ccccc1C(=O)O", "O=C(O)c1ccccc1OC(=O)C" },
        { "C=CC(=O)Nc1ccc2ncnc(Nc3cc(F)c(Cl)c(Cl)c3)c2c1", "Clc1cc(Nc2ncnc3ccc(NC(=O)C=C)cc23)cc(F)c1Cl" },
        { "C1CCC2(C1)CCN(CC2)c3ccccc3", "c1ccc(N2CCC3(CCCC3)CC2)cc1" }
    };
    for (int i = 0; i < 3; i++) {
        CHECK(max_abs_diff_pair(perm_pairs[i][0], perm_pairs[i][1], defs, nd) < 1e-8,
              "Atom-order permutation invariance < 1e-8");
    }

    /* 6. Kekule vs aromatic invariance */
    const char* kek_pairs[][2] = {
        { "c1ccc2ccccc2c1", "C1=CC=C2C=CC=CC2=C1" },
        { "c1ccc2[nH]ccc2c1", "C1=CC=C2NC=CC2=C1" },
        { "COc1ccc(CCN)cc1", "COC1=CC=C(CCN)C=C1" }
    };
    for (int i = 0; i < 3; i++) {
        CHECK(max_abs_diff_pair(kek_pairs[i][0], kek_pairs[i][1], defs, nd) < 1e-8,
              "Kekule vs aromatic invariance < 1e-8");
    }

    /* 7. Explicit vs implicit H invariance */
    const char* expl_pairs[][2] = {
        { "CCCCCCOCCCCCC", "[H]C([H])([H])CCCCCOCCCCCC" },
        { "CC(=O)Nc1ccc(O)cc1", "[H]Oc1ccc(N([H])C(=O)C([H])([H])[H])cc1" },
        { "C1CCC2(C1)CCCC2", "[H]C1([H])CCC2(C1)CCCC2" }
    };
    for (int i = 0; i < 3; i++) {
        CHECK(max_abs_diff_pair(expl_pairs[i][0], expl_pairs[i][1], defs, nd) < 1e-8,
              "Explicit vs implicit H invariance < 1e-8");
    }

    /* 8. Batch == Solo equivalence */
    {
        char err[256] = {0};
        molecule_t* m = smiles_to_molecule("COc1cc2ncnc(Nc3ccc(F)c(Cl)c3)c2cc1OCCCN1CCOCC1", err, sizeof(err));
        CHECK(m != NULL, "Parse gefitinib");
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

    /* 9. Edge cases & giant polymers (n=150, 250) */
    const char* edges[] = { "C", "O", "[Na+].[Cl-]", "CC(=O)[O-].[Na+]", "c1ccccc1" };
    for (int e = 0; e < 5; e++) {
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
        for (int i = 0; i < len; i++) big[i] = (i % 12 == 0) ? 'O' : 'C';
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

    printf("test_qsar_topo_fields: %d passed, %d failed\n", g_pass, g_fail);
    return (g_fail == 0) ? 0 : 1;
}
