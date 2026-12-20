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

static bool is_infogeo_name(const char* name) {
    return strncmp(name, "HBShield_", 9) == 0 ||
           strncmp(name, "DipoleRes_", 10) == 0 ||
           strncmp(name, "Crystal_", 8) == 0 ||
           strncmp(name, "COSMO_", 6) == 0 ||
           strncmp(name, "PLap_", 5) == 0;
}

static int collect_infogeo_defs(const descriptor_def_t** out, int cap) {
    const descriptor_def_t* all[MAX_DESCRIPTORS];
    int n_all = descriptor_get_all(all, MAX_DESCRIPTORS);
    int k = 0;
    for (int i = 0; i < n_all && k < cap; i++) {
        if (is_infogeo_name(all[i]->name)) out[k++] = all[i];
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
    descriptor_value_t va[128], vb[128];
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

    const descriptor_def_t* defs[128];
    int nd = collect_infogeo_defs(defs, 128);
    CHECK(nd == 56, "Expected exactly 56 qsar_infogeo descriptors");

    /* 1. Physical sanity: IMHB & RAHB shielding (ortho vs para nitrophenol, 8-HQ-2-COOH) */
    double rahb_ortho = get_desc("c1ccc(c(c1)[N+](=O)[O-])O", "HBShield_RAHB_Score");
    double rahb_para  = get_desc("c1cc(ccc1[N+](=O)[O-])O",   "HBShield_RAHB_Score");
    double stpsa_ortho = get_desc("c1ccc(c(c1)[N+](=O)[O-])O", "HBShield_ShieldedTPSA");
    double stpsa_para  = get_desc("c1cc(ccc1[N+](=O)[O-])O",   "HBShield_ShieldedTPSA");
    CHECK(rahb_ortho > rahb_para + 0.1, "2-nitrophenol has stronger RAHB than 4-nitrophenol");
    CHECK(stpsa_ortho > stpsa_para + 1.0, "2-nitrophenol shields more TPSA than 4-nitrophenol");

    double hq_p5   = get_desc("OC(=O)c1ccc2cccc(O)c2n1", "HBShield_Pairs5");
    double hq_sfr  = get_desc("OC(=O)c1ccc2cccc(O)c2n1", "HBShield_ShieldFrac");
    CHECK(hq_p5 >= 2.0, "8-hydroxyquinoline-2-COOH has >=2 5-ring IMHB pairs");
    CHECK(hq_sfr > 0.15, "8-hydroxyquinoline-2-COOH shields >15% of TPSA");

    double zw_sb   = get_desc("CC(N)(COP(=O)(O)O)C(=O)O", "HBShield_SaltBridge_E");
    CHECK(zw_sb > 0.2, "Zwitterion has positive salt-bridge energy");

    /* 2. Physical sanity: Hypervalent semi-polar dipoles & lactam resonance */
    double po_cnt  = get_desc("CCOP(=O)(OCC)OCC", "DipoleRes_HyperPO");
    double po_hba  = get_desc("CCOP(=O)(OCC)OCC", "DipoleRes_HyperHBA");
    double so_cnt  = get_desc("CS(=O)(=O)C", "DipoleRes_HyperSO");
    double so_hyd  = get_desc("CS(=O)(=O)C", "DipoleRes_HydrDipoleE");
    CHECK(fabs(po_cnt - 1.0) < 1e-9, "Triethyl phosphate has HyperPO == 1");
    CHECK(po_hba > 0.9, "Triethyl phosphate has strong HyperHBA");
    CHECK(fabs(so_cnt - 2.0) < 1e-9, "DMSO2 has HyperSO == 2");
    CHECK(so_hyd < -1.0, "DMSO2 has strong negative Onsager dipole hydration energy");

    double ura_lac  = get_desc("c1c(c(=O)[nH]c(=O)[nH]1)I", "DipoleRes_LactamRes");
    double ura_coop = get_desc("c1c(c(=O)[nH]c(=O)[nH]1)I", "DipoleRes_CoopHB");
    CHECK(ura_lac > 1.0, "5-iodouracil has strong lactam resonance");
    CHECK(ura_coop >= 2.0, "5-iodouracil has >=2 cooperative H-bond motifs");

    double glc_poly = get_desc("OC[C@H]1OC(O)[C@H](O)[C@@H](O)[C@@H]1O", "DipoleRes_PolyolCoop");
    CHECK(glc_poly >= 3.0, "Glucose has >=3 vicinal polyol OH pairs");

    /* 3. Physical sanity: 1-WL symmetry & Carnelley crystal packing */
    double bz_orb  = get_desc("c1ccccc1", "Crystal_WL_Orbits");
    double bz_sym  = get_desc("c1ccccc1", "Crystal_SymRatio");
    double bz_mof  = get_desc("c1ccccc1", "Crystal_MaxOrbitFrac");
    CHECK(fabs(bz_orb - 1.0) < 1e-9, "Benzene has exactly 1 WL orbit");
    CHECK(fabs(bz_sym - 6.0) < 1e-9, "Benzene has WL symmetry ratio 6");
    CHECK(fabs(bz_mof - 1.0) < 1e-9, "Benzene has MaxOrbitFrac == 1");

    double pcb_sym = get_desc("Clc1c(Cl)c(Cl)c(c(Cl)c1Cl)c2c(Cl)c(Cl)c(Cl)c(Cl)c2Cl", "Crystal_SymRatio");
    double pcb_hal = get_desc("Clc1c(Cl)c(Cl)c(c(Cl)c1Cl)c2c(Cl)c(Cl)c(Cl)c(Cl)c2Cl", "Crystal_PolyHalArom");
    double pcb_cls = get_desc("Clc1c(Cl)c(Cl)c(c(Cl)c1Cl)c2c(Cl)c(Cl)c(Cl)c(Cl)c2Cl", "Crystal_HalogenClust");
    CHECK(pcb_sym >= 3.0, "Decachlorobiphenyl has high symmetry ratio >= 3");
    CHECK(pcb_hal >= 10.0, "Decachlorobiphenyl has high PolyHalArom >= 10");
    CHECK(pcb_cls >= 5.0, "Decachlorobiphenyl has strong halogen clustering");

    double c18_run = get_desc("CCCCCCCCCCCCCCCCCCO", "Crystal_MaxAliphRun");
    CHECK(c18_run >= 16.0, "1-octadecanol has MaxAliphRun >= 16");

    /* 4. Physical sanity: COSMO-RS & PLap */
    double hyd_etoh = get_desc("CCO", "COSMO_dG_Hyd_Tot");
    double hyd_hex  = get_desc("CCCCCC", "COSMO_dG_Hyd_Tot");
    CHECK(hyd_etoh < hyd_hex - 3.0, "Ethanol is much better hydrated than hexane in COSMO-RS");

    double cheeg_ibu = get_desc("CC(C)Cc1ccc(cc1)C(C)C(=O)O", "PLap_Lipo_Cheeger");
    CHECK(cheeg_ibu > 0.1 && isfinite(cheeg_ibu), "Ibuprofen PLap_Lipo_Cheeger is positive finite");

    /* 5. Atom-order permutation invariance */
    const char* perm_pairs[][2] = {
        { "CC(=O)Oc1ccccc1C(=O)O", "O=C(O)c1ccccc1OC(=O)C" },
        { "Cn1cnc2c1c(=O)n(C)c(=O)n2C", "O=c1c2c(ncn2C)n(C)c(=O)n1C" },
        { "OC(=O)c1ccc2cccc(O)c2n1", "Oc1cccc2ccc(C(=O)O)nc12" },
        { "CCOP(=O)(OCC)OCC", "O=P(OCC)(OCC)OCC" },
        { "Cc1ccc(cc1)S(=O)(=O)N", "NS(=O)(=O)c1ccc(C)cc1" }
    };
    for (int p = 0; p < 5; p++) {
        double md = max_abs_diff_pair(perm_pairs[p][0], perm_pairs[p][1], defs, nd);
        CHECK(md < 1e-8, "Atom-order permutation invariance < 1e-8");
    }

    /* 6. Kekule vs aromatic invariance */
    const char* kek_pairs[][2] = {
        { "c1ccccc1", "C1=CC=CC=C1" },
        { "c1ccc2[nH]ccc2c1", "C1=CC=C2NC=CC2=C1" },
        { "c1ccncc1", "C1=CC=NC=C1" },
        { "OC(=O)c1ccc2cccc(O)c2n1", "OC(=O)C1=CC=C2C=CC=C(O)C2=N1" }
    };
    for (int k = 0; k < 4; k++) {
        double md = max_abs_diff_pair(kek_pairs[k][0], kek_pairs[k][1], defs, nd);
        CHECK(md < 1e-8, "Kekule vs aromatic invariance < 1e-8");
    }

    /* 7. Explicit vs implicit H invariance */
    const char* explh_pairs[][2] = {
        { "CCO", "[H]OC([H])([H])C([H])([H])[H]" },
        { "c1ccc(c(c1)[N+](=O)[O-])O", "[H]Oc1c([N+](=O)[O-])c([H])c([H])c([H])c1[H]" },
        { "OC(=O)c1ccc2cccc(O)c2n1", "[H]OC(=O)c1c([H])c([H])c2c([H])c([H])c([H])c(O[H])c2n1" },
        { "c1c(c(=O)[nH]c(=O)[nH]1)I", "[H]n1c(=O)n([H])c(=O)c(I)c1[H]" },
        { "CC(C)Cc1ccc(cc1)C(C)C(=O)O", "[H]OC(=O)C([H])(C([H])([H])[H])c1ccc(CC([H])(C)C)cc1" }
    };
    for (int h = 0; h < 5; h++) {
        double md = max_abs_diff_pair(explh_pairs[h][0], explh_pairs[h][1], defs, nd);
        CHECK(md < 1e-8, "Explicit vs implicit H invariance < 1e-8");
    }

    /* 8. Batch == Solo equivalence */
    {
        char err[256] = {0};
        molecule_t* m = smiles_to_molecule("CC(=O)Nc1ccc(O)cc1", err, sizeof(err));
        CHECK(m != NULL, "Parse acetaminophen");
        descriptor_value_t batch[128];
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

    /* 9. Edge cases: single atoms, disconnected salts, and giant polymers (n=150, 250) */
    const char* edges[] = {
        "C", "O", "N", "[Na+]", "[Cl-]", "CC(=O)[O-].[Na+]",
        "c1ccccc1.O.O"
    };
    for (int e = 0; e < 7; e++) {
        char err[256] = {0};
        molecule_t* m = smiles_to_molecule(edges[e], err, sizeof(err));
        CHECK(m != NULL, "Parse edge molecule");
        if (m) {
            descriptor_value_t vals[128];
            descriptors_compute_resolved(m, defs, nd, vals);
            bool all_fin = true;
            for (int i = 0; i < nd; i++) if (!isfinite(vals[i].d)) all_fin = false;
            CHECK(all_fin, "All edge-case descriptors finite");
            molecule_free(m);
        }
    }

    /* Giant polymer chains (n=150, n=250) testing heap-fallback paths */
    int sizes[2] = { 150, 250 };
    for (int s = 0; s < 2; s++) {
        char big[512];
        int len = sizes[s];
        for (int i = 0; i < len; i++) big[i] = (i % 15 == 0) ? 'O' : 'C';
        big[len] = '\0';
        char err[256] = {0};
        molecule_t* m = smiles_to_molecule(big, err, sizeof(err));
        CHECK(m != NULL, "Parse giant polymer");
        if (m) {
            descriptor_value_t vals[128];
            descriptors_compute_resolved(m, defs, nd, vals);
            bool all_fin = true;
            for (int i = 0; i < nd; i++) if (!isfinite(vals[i].d)) all_fin = false;
            CHECK(all_fin, "All giant-polymer descriptors finite");
            molecule_free(m);
        }
    }

    printf("test_qsar_infogeo: %d passed, %d failed\n", g_pass, g_fail);
    return (g_fail == 0) ? 0 : 1;
}
