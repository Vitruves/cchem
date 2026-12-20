/* Reference values from RDKit 2026.09.1. No RDKit dependency at test time. */
#include "cchem/compat.h"
#include "cchem/cchem.h"
#include <math.h>
#include <pthread.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define CHECK(condition) do { \
    if (!(condition)) { \
        fprintf(stderr, "%s:%d: %s\n", __FILE__, __LINE__, #condition); \
        exit(EXIT_FAILURE); \
    } \
} while (0)
#define LENGTH(a) (int)(sizeof(a) / sizeof((a)[0]))

static double number(const descriptor_def_t* def, descriptor_value_t value) {
    return def->value_type == DESC_VALUE_INT ? (double)value.i : value.d;
}

static void check_close(const char* name, double actual, double expected) {
    if ((isnan(expected) && isnan(actual)) ||
        fabs(actual - expected) <= 1e-8 * fmax(1, fabs(expected))) return;
    fprintf(stderr, "%s: got %.15g, expected %.15g\n", name, actual, expected);
    exit(EXIT_FAILURE);
}

static void load(molecule_t* mol, const char* text) {
    char error[256];
    if (smiles_to_molecule_reuse(mol, text, error, sizeof(error)) != CCHEM_OK) {
        fprintf(stderr, "Cannot parse %s: %s\n", text, error);
        exit(EXIT_FAILURE);
    }
}

static void check_value(const molecule_t* mol, const char* name, double expected) {
    descriptor_value_t result;
    CHECK(descriptor_compute(mol, name, &result) == CCHEM_OK);
    check_close(name, number(descriptor_get(name), result), expected);
}

static void references(molecule_t* mol) {
    load(mol, "CCO");
    check_value(mol, "MolecularWeight", 46.069);
    check_value(mol, "ExactMass", 46.041864812);
    check_value(mol, "WCLogP", -0.0014);
    check_value(mol, "MolarRefractivity", 12.7598);
    check_value(mol, "LabuteASA", 19.898426894);
    check_value(mol, "MinPartialCharge", -0.39666371478);
    check_value(mol, "MaxPartialCharge", 0.040220581749);
    check_value(mol, "BCUTm_hi1", 16.248991329327918);
    check_value(mol, "BCUTc_lo1", -1.52235869276019);
    check_value(mol, "BCUTl_hi1", 1.296242638214104);
    check_value(mol, "BCUTmr_lo1", 0.3184056131739115);
    check_value(mol, "MQN1", 2);
    check_value(mol, "MQN10", 1);
    check_value(mol, "MQN12", 3);
    check_value(mol, "MQN22", 1);
    check_value(mol, "WienerIndex", 4);
    check_value(mol, "NarumiKatayama", 2);
    check_value(mol, "Gutman", 6);
    check_value(mol, "Schultz", 10);
    check_value(mol, "DegreeAssortativity", -1);
    check_value(mol, "MaxBetweenness", 1);
    check_value(mol, "SpectralRadius", sqrt(2));
    check_value(mol, "GraphEnergy", 2 * sqrt(2));
    check_value(mol, "MaxEigenvectorCentrality", 1 / sqrt(2));
    check_value(mol, "AlgebraicConnectivity", 1);

    load(mol, "CC(=O)Oc1ccccc1C(=O)O");
    check_value(mol, "HBondAcceptorCount", 3);
    check_value(mol, "HBondDonorCount", 1);
    check_value(mol, "RotatableBondCount", 2);
    check_value(mol, "Ro5Violations", 0);
    check_value(mol, "EtherCount", 0);
    check_value(mol, "TPSA", 63.6);
    check_value(mol, "BertzCT", 343.22286773);
    check_value(mol, "FractionCSP3", 1.0 / 9);
    load(mol, "O=S(=O)(N)c1ccc(N)cc1");
    check_value(mol, "TPSA", 86.18);
    check_value(mol, "ClassicalTPSA", 94.56);
    load(mol, "Cc1no[n+]([O-])c1C");
    check_value(mol, "NitroCount", 0);
    check_value(mol, "AcidicOxygenCount", 0);
    load(mol, "CO[N+](=O)[O-]");
    check_value(mol, "NitroCount", 0);
    load(mol, "CN(=O)=O");
    check_value(mol, "NitroCount", 1);
    check_value(mol, "FunctionalDiversity", 1);
    load(mol, "CC(=O)N");
    check_value(mol, "BasicNitrogenCount", 0);
    check_value(mol, "DonorAcceptorBalance", 0);
    check_value(mol, "TotalPharmacophorePoints", 3);
    check_value(mol, "FunctionalDiversity", 1);
    load(mol, "NC(=N)N");
    check_value(mol, "BasicNitrogenCount", 1);
    check_value(mol, "StronglyBasicCount", 1);
    load(mol, "CC#N");
    check_value(mol, "BasicNitrogenCount", 0);
    load(mol, "CNC(=S(C)I)N");
    check_value(mol, "HallKierAlpha", 0.87);
    check_value(mol, "MinPartialCharge", -0.28783413614);
    load(mol, "CNC(=S)N");
    check_value(mol, "HallKierAlpha", -0.31);
    load(mol, "CNS#CNCO");
    check_value(mol, "HallKierAlpha", -0.12);
    check_value(mol, "MinPartialCharge", -0.38041691979);
    load(mol, "CO[P+](=O)OC");
    check_value(mol, "HallKierAlpha", 0.02);
    check_value(mol, "MaxPartialCharge", 0.69630519503);
    load(mol, "O=[P+]1OC2=CC=CC=C2C2=CC=CC=C21");
    check_value(mol, "AromaticRingCount", 3);
    check_value(mol, "WCLogP", 4.3284);
    load(mol, "N#Cc1sc2c(=O)c3ccccc3c(=O)c=2sc1C#N");
    check_value(mol, "WCLogP", 2.15134);
    load(mol, "[C-]#[O+]");
    check_value(mol, "WCLogP", -0.03751);
    load(mol, "CCCCOP(C)(=O)OCCCC");
    check_value(mol, "EState_VSA5", 0);
    load(mol, "[13CH3][NH3+]");
    check_value(mol, "ExactMass", 33.052830452);
    check_value(mol, "MolecularWeight", 33.05835484);
    load(mol, "CC(=O)[O-]");
    check_value(mol, "ExactMass", 59.013852916);
    check_value(mol, "MinPartialCharge", -0.55047702801);
    check_value(mol, "ccLogP", NAN);
    const char* radicals[] = {"[c]1ccccc1", "[n+]1ccccc1", "C[S]", "C[P]", "C[PH]",
                              "C[P+](C)C", "C[O]"};
    for (int i = 0; i < LENGTH(radicals); i++) {
        load(mol, radicals[i]);
        check_value(mol, "ccLogP", NAN);
        check_value(mol, "ccLogD74", NAN);
        check_value(mol, "CLogS", NAN);
    }
    load(mol, "C1=CC=CC=C1");
    check_value(mol, "BertzComplexity", 71.961005058);
    check_value(mol, "GraphGirth", 6);
    check_value(mol, "VertexConnectivity", 2);
    load(mol, "C12C3C4C1C1C2C3C41");
    check_value(mol, "RingCount", 6);
    check_value(mol, "GraphGirth", 4);
    check_value(mol, "VertexConnectivity", 3);
    check_value(mol, "EdgeConnectivity", 3);
    load(mol, "C1CC1C1CC1");
    check_value(mol, "EdgeConnectivity", 1);
    check_value(mol, "GraphGirth", 3);
    load(mol, "C1CC2(CC1)CCC2");
    check_value(mol, "VertexConnectivity", 1);
    check_value(mol, "EdgeConnectivity", 2);
    load(mol, "CC.CCC");
    check_value(mol, "ComponentCount", 2);
    check_value(mol, "GraphMeanPathLength", 5.0 / 4);
    char chain[81];
    memset(chain, 'C', 80);
    chain[80] = 0;
    load(mol, chain);
    check_value(mol, "GraphDiameter", 79);
    check_value(mol, "GraphRadius", 40);
    check_value(mol, "MaxBetweenness", 39 * 40);
}

static void charged_and_hypervalent_sites(molecule_t* mol) {
    /* Check atom typing, hybridization and charge sharing together. An
     * alternative traversal must not change the fragment assigned to H. */
    static const char* names[] = {
        "MolecularWeight", "WCLogP", "MolarRefractivity", "TPSA",
        "HallKierAlpha", "MaxPartialCharge", "MinPartialCharge", "HBondAcceptorCount"
    };
    static const struct {
        const char* smiles;
        const char* alternative;
        double values[8];
    } cases[] = {
        {"C1=C[N+](=O)[C-](C)C=C1", "C[c-]1cccc[n+]1=O",
         {109.128, .62842, 30.139, 22.97, -1.05, .1296938963, -.1583671899, 1}},
        {"C[O+]=C", "C=[O+]C",
         {45.061, -.0194, 13.045, 11.3, -.33, .2727004465, -.2735602246, 0}},
        {"O=C[OH+]N", "N[OH+]C=O",
         {62.048, -.9736, 12.0379, 55.89, -.57, .5267918894, -.4713028054, 2}},
        {"[OH3+]", NULL,
         {19.023, -.9219, 4.8715, 33, -.04, -.4572221982, -.4572221982, 0}},
        {"OCl(=O)(=O)=O", "[O-][Cl+3]([O-])([O-])O",
         {100.457, -4.124, 2.2188, 89.41, .13, .0776511663, -.1833325413, 4}},
        {"Cl(=O)O", "O[Cl+][O-]",
         {68.459, -1.746, 2.2188, 43.29, .21, .3274546685, -.5059540914, 2}},
        {"Br(=O)(=O)[O-]", "[O-][Br+2]([O-])[O-]",
         {127.901, -3.567, 0, 69.18, .36, .2160488964, -.4053496321, 3}},
        {"OI(=O)=O", "O[I+2]([O-])[O-]",
         {175.909, -5.931, 2.2188, 66.35, .61, .50346838, -.3959070816, 3}},
        {"O=I(=O)c1ccccc1", "c1ccccc1I(=O)=O",
         {236.008, 2.0536, 40.532, 34.14, -.45, .3403216676, -.2296841172, 2}},
        {"CIC", "C[IH]C",
         {157.982, .949, 27.263, 0, .73, -.0306951300, -.2215751304, 0}},
        {"C[S](=O)=O", "O=[S](C)=O",
         {79.1, -.5047, 14.8438, 34.14, -.18, .184333256, -.1898502846, 2}},
        {"[S-]C(=S)C", "CC(=S)[S-]",
         {91.18, .8806, 25.637, 0, .31, -.0583483131, -.4331005494, 2}},
        {"NC(=[S+]C)C", "C[S+]=C(C)N",
         {90.171, -.1927, 28.1574, 26.02, .05, .2401677567, -.2578684139, 0}},
        {"CP(=O)=O", "O=P(C)=O",
         {78.007, .7891, 14.217, 34.14, -.1, .312047969, -.2376650899, 2}}
    };
    for (int i = 0; i < LENGTH(cases); i++) {
        const char* forms[] = {cases[i].smiles, cases[i].alternative};
        for (int j = 0; j < LENGTH(forms) && forms[j]; j++) {
            load(mol, forms[j]);
            for (int k = 0; k < LENGTH(names); k++)
                check_value(mol, names[k], cases[i].values[k]);
        }
    }
    load(mol, "CIC");
    check_value(mol, "HalogenBondDonors", 1);
    load(mol, "CC1=[O+][Mg]2([O+]=C(C)C1)[O+]=C(C)CC(=[O+]2)C");
    check_value(mol, "NumRadicalElectrons", 2);
    check_value(mol, "Sp3Fraction", 7.0 / 15);
    check_value(mol, "MaxPartialCharge", 1.9248386910724409);
    load(mol, "C1CN[Ni]23(N1)(NCCN2)NCCN3");
    check_value(mol, "Sp3Fraction", 12.0 / 13);
    load(mol, "CC1=C2C=CC=CC2=CCN1");
    check_value(mol, "AromPiElec", 4);
    check_value(mol, "PiElectronDensity", 8.0 / 11);
    check_value(mol, "ETA_BetaNS", 6);
    load(mol, "O=C[OH+]N");
    check_value(mol, "HydroxylCount", 0);
    check_value(mol, "CarboxylCount", 0);
    check_value(mol, "AcidicOxygenCount", 0);
    check_value(mol, "TotalAcidicFunctions", 0);
    load(mol, "CC(=O)O[H]");
    check_value(mol, "HydroxylCount", 1);
    check_value(mol, "CarboxylCount", 1);
    check_value(mol, "TotalAcidicFunctions", 1);
}

static void topology_and_sites(molecule_t* mol) {
    load(mol, "CC(C)CC");
    check_value(mol, "Chi4pc", 1.0 / sqrt(6));
    check_value(mol, "Chi3c", 1.0 / sqrt(6));
    check_value(mol, "Chi4p", 0);
    load(mol, "CC(C)(C)C");
    check_value(mol, "Chi3Cluster", 2);
    check_value(mol, "Chi4pc", 0);
    check_value(mol, "Chi4c", .5);
    load(mol, "C1CC1");
    check_value(mol, "Chi3Path", 0);
    check_value(mol, "Chi3p", 0);
    load(mol, "C1CCC1");
    check_value(mol, "Chi4p", 0);
    check_value(mol, "LipophilicChainLength", 2);
    load(mol, "CC(=NO)C");
    check_value(mol, "WeaklyAcidicCount", 1);
    check_value(mol, "MeanAcidicPotential", 9.5);
    load(mol, "CC(=O)N(O)C");
    check_value(mol, "TotalAcidicFunctions", 1);
    load(mol, "CC(=O)N(OC)C");
    check_value(mol, "TotalAcidicFunctions", 0);
    load(mol, "CN(C)CC(=O)O");
    check_value(mol, "IonizableDensity", 2.0 / 7);
    check_value(mol, "ChargeablePathSum", 3);
    load(mol, "NCCO.CC(=O)N");
    check_value(mol, "ChargeablePathSum", 0);
    check_value(mol, "IonizableDensity", 1.0 / 8);
    load(mol, "[H]OC([H])=O");
    check_value(mol, "BIC", 1);
    load(mol, "O=CO");
    check_value(mol, "BIC", 1);
    char chain[521];
    memset(chain, 'C', 520);
    chain[520] = 0;
    load(mol, chain);
    check_value(mol, "LipophilicChainLength", 519);
    memset(chain, 'O', 520);
    load(mol, chain);
    check_value(mol, "PolarClusterSize", 520);
    for (int i = 0; i < 520; i++) chain[i] = i % 2 ? 'C' : 'N';
    load(mol, chain);
    check_value(mol, "ChargeablePathSum", 260.0 * (260*260 - 1) / 3);
}

static int compare_ids(const void* a, const void* b) {
    uint64_t x = *(const uint64_t*)a, y = *(const uint64_t*)b;
    return (x > y) - (x < y);
}

static void stereo_and_cycles(molecule_t* mol) {
    load(mol, "F/C=C/F");
    check_value(mol, "StereoDoubleBondCount", 1);
    check_value(mol, "StereocenterCount", 1);
    load(mol, "FC=CF");
    check_value(mol, "StereoDoubleBondCount", 0);
    check_value(mol, "StereocenterCount", 1);
    load(mol, "F/C(F)=C/F");
    check_value(mol, "StereocenterCount", 0);
    check_value(mol, "StereoDoubleBondCount", 0);
    load(mol, "C=C=CC");
    check_value(mol, "StereocenterCount", 1);
    check_value(mol, "StereoDoubleBondCount", 0);
    load(mol, "C1=CCCCCC1");
    check_value(mol, "StereocenterCount", 0);
    load(mol, "C1=CCCCCCC1");
    check_value(mol, "StereocenterCount", 1);
    load(mol, "CC1CCC(C)CC1");
    check_value(mol, "StereocenterCount", 2);
    load(mol, "CC1CCC(F)(F)CC1");
    check_value(mol, "StereocenterCount", 0);
    load(mol, "C[C@](C)(O)F");
    check_value(mol, "ChiralCenters", 0);
    check_value(mol, "StereoVolume", 0);
    load(mol, "[2H]C[C@](C)(O)F");
    check_value(mol, "ChiralCenterCount", 1);
    check_value(mol, "ChiralCarbonFraction", 1.0 / 3);
    load(mol, "Cc1c(F)cc(Cl)cc1");
    check_value(mol, "AromTopo_OrthoSub", 1);
    check_value(mol, "AromTopo_MetaSub", 1);
    check_value(mol, "AromTopo_ParaSub", 1);
    check_value(mol, "AromDens_Volume", 0.39165747518);
    check_value(mol, "AromDens_Surface", 0.59387830829);
    check_value(mol, "AromCharge_Sum", 0.05003726384);
    check_value(mol, "AromEState_Mean", 0.90650205761);
    load(mol, "c1cc[nH]c1");
    check_value(mol, "AromPiElec", 6);
    load(mol, "c1ccc2cc3ccccc3cc2c1");
    check_value(mol, "Arom_AnthraceneL", 1);
    check_value(mol, "Arom_PhenanthreneL", 0);
    check_value(mol, "Arom_Fused2", 0);
    check_value(mol, "Arom_Fused3", 1);
    load(mol, "c1ccc2c(c1)ccc1ccccc12");
    check_value(mol, "Arom_AnthraceneL", 0);
    check_value(mol, "Arom_PhenanthreneL", 1);
    load(mol, "c1ccc2cc3cc4ccccc4cc3cc2c1");
    check_value(mol, "Arom_Fused4Plus", 1);
    check_value(mol, "AromTopo_MaxFused", 4);
    load(mol, "c1ccccc1CCc2ccccc2");
    check_value(mol, "AromTopo_Distance", 3);
    load(mol, "c1ccccc1.c1ccccc1");
    check_value(mol, "AromTopo_Distance", 0);
}

static void eta_and_pharmacophores(molecule_t* mol) {
    load(mol, "CCO");
    check_value(mol, "ETA_Alpha", 4.0/3);
    check_value(mol, "ETA_Shape_P", .625);
    check_value(mol, "ETA_BetaS", 1.25);
    check_value(mol, "ETA_Eta", 1.387425886722793);
    load(mol, "c1ccccc1");
    check_value(mol, "ETA_BetaNS", 6);
    check_value(mol, "ETA_Epsilon_4", 13.0/30);
    check_value(mol, "ETA_Eta", 5.0/3);
    load(mol, "CCN1C(=O)CS/C1=N/Nc1nncc2ccccc12");
    check_value(mol, "ETA_Epsilon_4", .5691056910569104);
    load(mol, "C12=CC=CC=C1C=NN=C2N\\N=C3\\SCC(=O)N3CC");
    check_value(mol, "ETA_Epsilon_4", .5691056910569104);
    load(mol, "C.C");
    check_value(mol, "ETA_Alpha", NAN);

    load(mol, "OCCO");
    check_value(mol, "Pharm2D_DD_3", 1);
    check_value(mol, "Pharm2D_AA_3", 1);
    check_value(mol, "Pharm2D_DA_3", 1);  /* Both orientations, one pair. */
    load(mol, "OCc1ccccc1");
    check_value(mol, "Pharm2D_DR_2", 1);
    check_value(mol, "Pharm2D_AR_2", 1);
    check_value(mol, "Pharm2D_AR_3", 0);
    load(mol, "c1ccccc1-c2ccccc2");
    check_value(mol, "Pharm2D_RR_1", 1);
    load(mol, "c1ccc2ccccc2c1");
    check_value(mol, "Pharm2D_RR_1", 0);
    load(mol, "Fc1ccc(Cl)cc1");
    check_value(mol, "Pharm2D_XR_1", 2);
    check_value(mol, "Pharm2D_XX_5", 1);
    load(mol, "NCC(=O)O");
    check_value(mol, "Pharm2D_PN_3", 1);
    load(mol, "[NH3+]CC(=O)[O-]");
    check_value(mol, "Pharm2D_PN_3", 1);
    load(mol, "C[N+](=O)[O-]");
    check_value(mol, "Pharm2D_PN_1", 0);
    load(mol, "CN.CC(=O)O");
    check_value(mol, "Pharm2D_PN_3", 0);
    load(mol, "OCCCCCCCCCO");
    check_value(mol, "Pharm2D_DA_10", 1);
    load(mol, "OCCCCCCCCCCO");
    check_value(mol, "Pharm2D_DA_10", 0);
    load(mol, "CCCCNc1n[s+](O)nc1Nc1ccc(F)cc1");
    check_value(mol, "WCLogP", 3.456);
    check_value(mol, "MolarRefractivity", 74.9252);
    check_value(mol, "HallKierAlpha", -1.73);
    check_value(mol, "MaxPartialCharge", .39000950707081483);
    load(mol, "Cc1cc(CCC(=O)O)[nH]c1/C=C1\\C(=O)Nc2ncnc(Nc3ccc(F)c(Cl)c3)c21");
    check_value(mol, "TPSA", 120);
    check_value(mol, "CNS_MPO", 2);
    load(mol, "C(CC1[NH]C(=C(C)C=1)/C=C3C2=C(N=CN=C2NC/3=O)NC4C=CC(=C(C=4)Cl)F)C(=O)O");
    check_value(mol, "CNS_MPO", 2);
    /* Its Crippen increments sum to exactly 5. Only the mass exceeds
     * a Lipinski limit, even if a different traversal rounds logP up. */
    load(mol, "C=CC(=O)Nc1cccc(-n2c(=O)c(Cc3ccccc3)cc3cnc(Nc4ccc(N5CCN(C)CC5)cc4OC)nc32)c1");
    check_value(mol, "WCLogP", 5);
    check_value(mol, "Ro5Violations", 1);
}

static void energetics_and_text(molecule_t* mol) {
    const char* forms[] = {"CCO", "[H]OCC", "[2H]OCC", "C(C)O"};
    for (int i = 0; i < LENGTH(forms); i++) {
        load(mol, forms[i]);
        check_value(mol, "KierFlexibility", 1.9338666666666668);
        check_value(mol, "TerminalMassFraction", (12.011 + 15.999) / (24.022 + 15.999));
        check_value(mol, "LinearCenterOfMass", 1.6998825616551312);
        check_value(mol, "LocalDipolePotential", .89);
        check_value(mol, "WeightedElemSum", 8.54);
        check_value(mol, "MolarRefractivityEnergy", 12.7598);
        check_value(mol, "StringLength", (double)strlen(forms[i]));
    }
    load(mol, "CCCC");
    check_value(mol, "FoldingPotential", 0);
    load(mol, "CC(C)C");
    check_value(mol, "FoldingPotential", .1);
    load(mol, "CC(C)C.CC");
    check_value(mol, "FoldingPotential", 1.0 / 11);
    load(mol, "ClCBr");
    check_value(mol, "CarbonCharRatio", .2);
    check_value(mol, "WeightedElemSum", 3.16 + 2.55 + 2.96);
    check_value(mol, "HeteroCharSum", 'C' + 'l' + 'B' + 'r');
    char text[542];
    memset(text, 'C', 540);
    text[540] = 'N';
    text[541] = 0;
    load(mol, text);
    check_value(mol, "HashAliphatic", .6483096608426422);
    check_value(mol, "HashFull0", .9677671184763312);
    check_value(mol, "StringLength", 541);
}

static void fingerprints(molecule_t* mol) {
    uint64_t ids[9], other[9];
    load(mol, "CCO");
    CHECK(molecule_circular_fingerprint(mol, 2, NULL, 0) == 9);
    CHECK(molecule_circular_fingerprint(mol, -1, ids, 9) == CCHEM_ERROR_INVALID_INPUT);
    CHECK(molecule_circular_fingerprint(mol, 9, ids, 9) == CCHEM_ERROR_INVALID_INPUT);
    CHECK(molecule_circular_fingerprint(mol, 2, ids, 8) == CCHEM_ERROR_INVALID_INPUT);
    CHECK(molecule_circular_fingerprint(mol, 2, ids, 9) == 9);
    qsort(ids, 9, sizeof(*ids), compare_ids);
    load(mol, "[H]OCC");
    CHECK(molecule_circular_fingerprint(mol, 2, other, 9) == 9);
    qsort(other, 9, sizeof(*other), compare_ids);
    CHECK(memcmp(ids, other, sizeof(ids)) == 0);
    load(mol, "COC");
    CHECK(molecule_circular_fingerprint(mol, 2, other, 9) == 9);
    qsort(other, 9, sizeof(*other), compare_ids);
    CHECK(memcmp(ids, other, sizeof(ids)) != 0);
    load(mol, "CCO");
    CHECK(molecule_pharmacophore_fingerprint(mol, 2, NULL, 0) == 9);
    CHECK(molecule_pharmacophore_fingerprint(mol, 2, ids, 8) == CCHEM_ERROR_INVALID_INPUT);
    CHECK(molecule_pharmacophore_fingerprint(mol, 2, ids, 9) == 9);
    CHECK(ids[0] == 16 && ids[1] == 0 && ids[2] == 3);
    load(mol, "[H]OCC");
    CHECK(molecule_pharmacophore_fingerprint(mol, 2, other, 9) == 9);
    qsort(ids, 9, sizeof(*ids), compare_ids);
    qsort(other, 9, sizeof(*other), compare_ids);
    CHECK(memcmp(ids, other, sizeof(ids)) == 0);
}

/* Read every registered value both alone and in a permuted batch.
 * Includes nested inference, direct and cached module functions. */
static void registry(molecule_t* mol, const char* smiles) {
    load(mol, smiles);
    const char* names[MAX_DESCRIPTORS];
    const descriptor_def_t* defs[MAX_DESCRIPTORS];
    descriptor_value_t all[MAX_DESCRIPTORS], reversed[MAX_DESCRIPTORS];
    int n = descriptors_compute_all(mol, names, all, MAX_DESCRIPTORS);
    CHECK(n == descriptor_count() && n >= 1910);
    for (int i = 0; i < n; i++) {
        const descriptor_def_t* def = descriptor_get(names[i]);
        CHECK(def && strcmp(def->name, names[i]) == 0);
        defs[n - i - 1] = def;
        double expected = number(def, all[i]);
        check_value(mol, def->name, expected);
        char text[32], *end;
        CHECK(descriptor_format_value(def, &all[i], text, sizeof(text)) == text);
        double parsed = strtod(text, &end);
        CHECK(end != text && !*end);
        CHECK(parsed == expected || (isnan(parsed) && isnan(expected)));
    }
    CHECK(descriptors_compute_resolved(mol, defs, n, reversed) == CCHEM_OK);
    for (int i = 0; i < n; i++) {
        const descriptor_def_t* def = defs[i];
        check_close(def->name, number(def, reversed[i]), number(def, all[n - i - 1]));
    }
    defs[1] = NULL;
    CHECK(descriptors_compute_resolved(mol, defs, 2, reversed) == CCHEM_ERROR_INVALID_INPUT);
    CHECK(descriptor_cache_generation() == 0);
}

static void* repeated_predictions(void* arg) {
    (void)arg;
    molecule_t* mol = molecule_create();
    CHECK(mol);
    const char* names[] = {"ccLogD74", "CarbonCount", "ccLogP", "CLogS", "WCLogP", "ccLogD74"};
    const char* smiles[] = {"CCO", "c1ccccc1", "[H]OC([H])([H])C([H])([H])[H]", "CC(=O)[O-].[Na+]"};
    /* Frozen native predictions are regression fixtures, not experimental labels. */
    const double expected[][6] = {
        {-0.1725648130, 2, -0.2498985111, 0.9524688298, -0.0014, -0.1725648130},
        {1.9509794004, 6, 2.1696084738, -1.8589983673, 1.6866, 1.9509794004},
        {-0.1725648130, 2, -0.2498985111, 0.9524688298, -0.0014, -0.1725648130},
        {NAN, 2, NAN, NAN, -4.2398, NAN}
    };
    for (int round = 0; round < 8; round++) {
        for (int i = 0; i < LENGTH(smiles); i++) {
            load(mol, smiles[i]);
            descriptor_value_t values[LENGTH(names)];
            CHECK(descriptors_compute_batch(mol, names, LENGTH(names), values) == CCHEM_OK);
            for (int j = 0; j < LENGTH(names); j++)
                check_close(names[j], number(descriptor_get(names[j]), values[j]), expected[i][j]);
            check_value(mol, "ccLogP", expected[i][2]);
        }
    }
    molecule_free(mol);
    return NULL;
}

int main(void) {
    descriptors_init();
    molecule_t* mol = molecule_create();
    CHECK(mol);
    references(mol);
    charged_and_hypervalent_sites(mol);
    topology_and_sites(mol);
    stereo_and_cycles(mol);
    eta_and_pharmacophores(mol);
    energetics_and_text(mol);
    fingerprints(mol);
    registry(mol, "CCO");
    registry(mol, "CC(=O)Oc1ccccc1C(=O)O");
    registry(mol, "CC(=O)[O-].[Na+]");
    molecule_free(mol);
    pthread_t workers[4];
    for (int i = 0; i < LENGTH(workers); i++)
        CHECK(pthread_create(&workers[i], NULL, repeated_predictions, NULL) == 0);
    for (int i = 0; i < LENGTH(workers); i++)
        CHECK(pthread_join(workers[i], NULL) == 0);
    descriptors_cleanup();
    return EXIT_SUCCESS;
}
