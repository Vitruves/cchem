/**
 * @file test_parser.c
 * @brief Tests for SMILES parser
 */

#include <stdio.h>
#include <string.h>
#include <assert.h>
#include "cchem/cchem.h"

static int tests_passed = 0;
static int tests_failed = 0;

#define TEST(name) static void test_##name(void)
#define RUN_TEST(name) do { \
    printf("  Testing %s... ", #name); \
    test_##name(); \
    printf("OK\n"); \
} while(0)

#define ASSERT_EQ(a, b) do { \
    if ((a) != (b)) { \
        printf("FAILED: %s != %s (line %d)\n", #a, #b, __LINE__); \
        tests_failed++; \
        return; \
    } \
} while(0)

#define ASSERT_TRUE(x) ASSERT_EQ(!!(x), 1)
#define ASSERT_FALSE(x) ASSERT_EQ(!!(x), 0)
#define ASSERT_NOT_NULL(x) ASSERT_TRUE((x) != NULL)
#define ASSERT_NULL(x) ASSERT_TRUE((x) == NULL)

TEST(single_atom) {
    char error_buf[256];
    molecule_t* mol = smiles_to_molecule("C", error_buf, sizeof(error_buf));

    ASSERT_NOT_NULL(mol);
    ASSERT_EQ(mol->num_atoms, 1);
    ASSERT_EQ(mol->num_bonds, 0);
    ASSERT_EQ(mol->atoms[0].element, ELEM_C);

    molecule_free(mol);
    tests_passed++;
}

TEST(simple_chain) {
    char error_buf[256];
    molecule_t* mol = smiles_to_molecule("CCCC", error_buf, sizeof(error_buf));

    ASSERT_NOT_NULL(mol);
    ASSERT_EQ(mol->num_atoms, 4);
    ASSERT_EQ(mol->num_bonds, 3);

    /* Check all atoms are carbon */
    for (int i = 0; i < 4; i++) {
        ASSERT_EQ(mol->atoms[i].element, ELEM_C);
    }

    /* Check connectivity */
    ASSERT_EQ(mol->atoms[0].num_neighbors, 1);
    ASSERT_EQ(mol->atoms[1].num_neighbors, 2);
    ASSERT_EQ(mol->atoms[2].num_neighbors, 2);
    ASSERT_EQ(mol->atoms[3].num_neighbors, 1);

    molecule_free(mol);
    tests_passed++;
}

TEST(branched_chain) {
    char error_buf[256];
    /* Isobutane: CC(C)C */
    molecule_t* mol = smiles_to_molecule("CC(C)C", error_buf, sizeof(error_buf));

    ASSERT_NOT_NULL(mol);
    ASSERT_EQ(mol->num_atoms, 4);
    ASSERT_EQ(mol->num_bonds, 3);

    /* Central carbon should have 3 neighbors */
    ASSERT_EQ(mol->atoms[1].num_neighbors, 3);

    molecule_free(mol);
    tests_passed++;
}

TEST(double_bond) {
    char error_buf[256];
    molecule_t* mol = smiles_to_molecule("C=C", error_buf, sizeof(error_buf));

    ASSERT_NOT_NULL(mol);
    ASSERT_EQ(mol->num_atoms, 2);
    ASSERT_EQ(mol->num_bonds, 1);
    ASSERT_EQ(mol->bonds[0].type, BOND_DOUBLE);

    molecule_free(mol);
    tests_passed++;
}

TEST(triple_bond) {
    char error_buf[256];
    molecule_t* mol = smiles_to_molecule("C#C", error_buf, sizeof(error_buf));

    ASSERT_NOT_NULL(mol);
    ASSERT_EQ(mol->num_atoms, 2);
    ASSERT_EQ(mol->num_bonds, 1);
    ASSERT_EQ(mol->bonds[0].type, BOND_TRIPLE);

    molecule_free(mol);
    tests_passed++;
}

TEST(benzene_kekulized) {
    char error_buf[256];
    /* Kekulized benzene */
    molecule_t* mol = smiles_to_molecule("C1=CC=CC=C1", error_buf, sizeof(error_buf));

    ASSERT_NOT_NULL(mol);
    ASSERT_EQ(mol->num_atoms, 6);
    ASSERT_EQ(mol->num_bonds, 6);

    /* All atoms should be in ring */
    for (int i = 0; i < 6; i++) {
        ASSERT_TRUE(mol->atoms[i].ring_count > 0);
    }

    molecule_free(mol);
    tests_passed++;
}

TEST(benzene_aromatic) {
    char error_buf[256];
    /* Aromatic benzene */
    molecule_t* mol = smiles_to_molecule("c1ccccc1", error_buf, sizeof(error_buf));

    ASSERT_NOT_NULL(mol);
    ASSERT_EQ(mol->num_atoms, 6);
    ASSERT_EQ(mol->num_bonds, 6);

    /* All atoms should be aromatic */
    for (int i = 0; i < 6; i++) {
        ASSERT_TRUE(mol->atoms[i].aromatic);
    }

    molecule_free(mol);
    tests_passed++;
}

TEST(charged_atoms) {
    char error_buf[256];
    /* Sodium cation */
    molecule_t* mol = smiles_to_molecule("[Na+]", error_buf, sizeof(error_buf));

    ASSERT_NOT_NULL(mol);
    ASSERT_EQ(mol->num_atoms, 1);
    ASSERT_EQ(mol->atoms[0].element, ELEM_Na);
    ASSERT_EQ(mol->atoms[0].charge, 1);

    molecule_free(mol);

    /* Chloride anion */
    mol = smiles_to_molecule("[Cl-]", error_buf, sizeof(error_buf));
    ASSERT_NOT_NULL(mol);
    ASSERT_EQ(mol->atoms[0].element, ELEM_Cl);
    ASSERT_EQ(mol->atoms[0].charge, -1);

    molecule_free(mol);
    tests_passed++;
}

TEST(disconnected_fragments) {
    char error_buf[256];
    /* NaCl */
    molecule_t* mol = smiles_to_molecule("[Na+].[Cl-]", error_buf, sizeof(error_buf));

    ASSERT_NOT_NULL(mol);
    ASSERT_EQ(mol->num_atoms, 2);
    ASSERT_EQ(mol->num_bonds, 0);
    ASSERT_EQ(mol->num_fragments, 2);

    molecule_free(mol);
    tests_passed++;
}

TEST(cyclopropane) {
    char error_buf[256];
    molecule_t* mol = smiles_to_molecule("C1CC1", error_buf, sizeof(error_buf));

    ASSERT_NOT_NULL(mol);
    ASSERT_EQ(mol->num_atoms, 3);
    ASSERT_EQ(mol->num_bonds, 3);

    /* All atoms in ring */
    for (int i = 0; i < 3; i++) {
        ASSERT_TRUE(mol->atoms[i].ring_count > 0);
    }

    molecule_free(mol);
    tests_passed++;
}

TEST(naphthalene) {
    char error_buf[256];
    /* Naphthalene - fused rings */
    molecule_t* mol = smiles_to_molecule("c1ccc2ccccc2c1", error_buf, sizeof(error_buf));

    ASSERT_NOT_NULL(mol);
    ASSERT_EQ(mol->num_atoms, 10);
    ASSERT_EQ(mol->num_bonds, 11);

    molecule_free(mol);
    tests_passed++;
}

TEST(isotope) {
    char error_buf[256];
    molecule_t* mol = smiles_to_molecule("[13C]", error_buf, sizeof(error_buf));

    ASSERT_NOT_NULL(mol);
    ASSERT_EQ(mol->atoms[0].isotope, 13);

    molecule_free(mol);
    tests_passed++;
}

TEST(explicit_hydrogen) {
    char error_buf[256];
    molecule_t* mol = smiles_to_molecule("[CH4]", error_buf, sizeof(error_buf));

    ASSERT_NOT_NULL(mol);
    ASSERT_EQ(mol->atoms[0].h_count, 4);

    molecule_free(mol);
    tests_passed++;
}

TEST(chirality) {
    char error_buf[256];
    /* L-alanine */
    molecule_t* mol = smiles_to_molecule("C[C@H](N)C(=O)O", error_buf, sizeof(error_buf));

    ASSERT_NOT_NULL(mol);
    /* Check that chirality is preserved */
    ASSERT_EQ(mol->atoms[1].chirality, CHIRALITY_CW);

    molecule_free(mol);
    tests_passed++;
}

TEST(invalid_smiles) {
    char error_buf[256];

    const char* invalid[] = {
        "", "C1CC", "C(C", "CXC", "C=", "-C", "C==C", "C1C1", "C11",
        "C()", "C(.C)", "C.", ".C", "C..C", "C C", "CC(C=)", "C$C",
        "C=1CCCCC/1", "C/1CCCCC=1", "C#1CCCCC\\1", "C\\1CCCCC#1",
        "[CH5]", "C(C)(C)(C)(C)C", "[NH4]", "CFC", "C[OH2]C",
        "C/C=C\\\\\\C", "C/C=C//C", "[NH4][Pt]", "[OH3][Fe]",
        "C=N(=C)[Co]", "C=N(C)[Si]", "C=O[B]",
        "[999999999999999C]", "[C+99999999999999]", "[C:]", "[CH99999999999999]",
        "cc", "c1cccc1", "c1cc1", "c1ccccc1=O", "c1ccccc1=C", "c1c[cH2]ccc1"
    };
    for (size_t i = 0; i < sizeof(invalid)/sizeof(*invalid); i++) {
        error_buf[0] = 0;
        molecule_t* mol = smiles_to_molecule(invalid[i], error_buf, sizeof(error_buf));
        if (mol) printf("Accepted invalid input '%s' ", invalid[i]);
        ASSERT_NULL(mol);
        ASSERT_TRUE(error_buf[0]);
    }
    tests_passed++;
}

TEST(valence_and_aromatic_bonds) {
    char error_buf[256];
    const char* valid[] = {
        "C(=O)N", "N(=O)(=O)c1ccccc1", "[NH4+]", "C1CC.C1", " [H]OC ",
        "C-1CCCCC/1", "C\\1CCCCC-1", "C=1CCCCC=1",
        "[cH-]1cccc1", "O=c1cccc[nH]1", "C1=c2ccc3cc2=C(C1)CCCCC3",
        "CC1=c2ccncc2=C(C)C2C1=Nc1ccccc12", "CN=C1CN(O)C(c2ccccc2)=c2cc(Cl)ccc2=N1"
    };
    molecule_t* mol = molecule_create();
    ASSERT_NOT_NULL(mol);
    for (size_t i = 0; i < sizeof(valid)/sizeof(*valid); i++) {
        cchem_status_t result = smiles_to_molecule_reuse(mol, valid[i], error_buf, sizeof(error_buf));
        if (result != CCHEM_OK) printf("Rejected '%s' (%s) ", valid[i], error_buf);
        ASSERT_EQ(result, CCHEM_OK);
    }
    molecule_free(mol);
    tests_passed++;
}

TEST(ethanol) {
    char error_buf[256];
    molecule_t* mol = smiles_to_molecule("CCO", error_buf, sizeof(error_buf));

    ASSERT_NOT_NULL(mol);
    ASSERT_EQ(mol->num_atoms, 3);
    ASSERT_EQ(mol->num_bonds, 2);

    ASSERT_EQ(mol->atoms[0].element, ELEM_C);
    ASSERT_EQ(mol->atoms[1].element, ELEM_C);
    ASSERT_EQ(mol->atoms[2].element, ELEM_O);

    molecule_free(mol);
    tests_passed++;
}

TEST(acetic_acid) {
    char error_buf[256];
    molecule_t* mol = smiles_to_molecule("CC(=O)O", error_buf, sizeof(error_buf));

    ASSERT_NOT_NULL(mol);
    ASSERT_EQ(mol->num_atoms, 4);
    ASSERT_EQ(mol->num_bonds, 3);

    /* Check for double bond */
    bool has_double = false;
    for (int i = 0; i < mol->num_bonds; i++) {
        if (mol->bonds[i].type == BOND_DOUBLE) {
            has_double = true;
            break;
        }
    }
    ASSERT_TRUE(has_double);

    molecule_free(mol);
    tests_passed++;
}

TEST(multiple_rings) {
    char error_buf[256];
    /* Bicyclo compound */
    molecule_t* mol = smiles_to_molecule("C1CC2CCC1C2", error_buf, sizeof(error_buf));

    ASSERT_NOT_NULL(mol);
    ASSERT_EQ(mol->num_atoms, 7);

    molecule_free(mol);
    tests_passed++;
}

TEST(stereo_double_bond) {
    char error_buf[256];
    /* (E)-2-butene */
    molecule_t* mol = smiles_to_molecule("C/C=C/C", error_buf, sizeof(error_buf));

    ASSERT_NOT_NULL(mol);
    ASSERT_EQ(mol->num_atoms, 4);
    ASSERT_EQ(mol->num_bonds, 3);

    molecule_free(mol);
    tests_passed++;
}

TEST(halogens) {
    char error_buf[256];
    molecule_t* mol = smiles_to_molecule("C(Br)(Cl)(F)I", error_buf, sizeof(error_buf));

    ASSERT_NOT_NULL(mol);
    ASSERT_EQ(mol->num_atoms, 5);
    ASSERT_EQ(mol->atoms[1].element, ELEM_Br);
    ASSERT_EQ(mol->atoms[2].element, ELEM_Cl);
    ASSERT_EQ(mol->atoms[3].element, ELEM_F);
    ASSERT_EQ(mol->atoms[4].element, ELEM_I);

    molecule_free(mol);
    tests_passed++;
}

TEST(escaped_backslash_and_metal_coordination) {
    char error_buf[256];
    const char* valid[] = {
        /* Escaped backslash down-bonds (as in MoleculeNet ClinTox) */
        "C/C=C\\\\C",
        "C[C@H](/C=C/[C@H](C1CC1)O)[C@H]2CC[C@@H]\\\\3[C@@]2(CCC/C3=C\\\\C=C/4\\\\C[C@H](C[C@@H](C4=C)O)O)C",
        /* Coordinate (dative) single bonds to metals */
        "[NH3][Pt]([NH3])(Cl)Cl",
        "[OH2][Fe]",
        "C=O[Fe]",
        "C=N(C)[Co]",
        /* Hydroxocobalamin & cyanocobalamin (Vitamin B12) */
        "Cc1cc2c(cc1C)N3C=N2[Co+]456(N7=C8[C@H](C(C7=CC9=N4C(=C(C1=N5[C@@]([C@@H]2N6C(=C8C)[C@@]([C@H]2CC(=O)N)(CCC(=O)NC[C@H](OP(=O)(O[C@@H]2[C@H](O[C@H]3[C@@H]2O)CO)[O-])C)C)([C@@]([C@@H]1CCC(=O)N)(C)CC(=O)N)C)C)[C@@]([C@@H]9CCC(=O)N)(C)CC(=O)N)(C)C)CCC(=O)N)O",
        "Cc1cc2c(cc1C)N3C=N2[Co]456(N7=C8[C@H](C(C7=CC9=N4C(=C(C1=N5[C@@]([C@@H]2N6C(=C8C)[C@@]([C@H]2CC(=O)N)(CCC(=O)NC[C@H](OP(=O)(O[C@@H]2[C@H](O[C@H]3[C@@H]2O)CO)O)C)C)([C@@]([C@@H]1CCC(=O)N)(C)CC(=O)N)C)C)[C@@]([C@@H]9CCC(=O)N)(C)CC(=O)N)(C)C)CCC(=O)N)C#N"
    };
    for (size_t i = 0; i < sizeof(valid)/sizeof(*valid); i++) {
        error_buf[0] = 0;
        molecule_t* mol = smiles_to_molecule(valid[i], error_buf, sizeof(error_buf));
        if (!mol) printf("Rejected valid input %zu (%s) ", i, error_buf);
        ASSERT_NOT_NULL(mol);
        molecule_free(mol);
    }

    /* Escaped "\\" must canonicalize identically to single "\". */
    char* single_bs = smiles_canonicalize("C/C=C\\C", NULL, error_buf, sizeof(error_buf));
    char* double_bs = smiles_canonicalize("C/C=C\\\\C", NULL, error_buf, sizeof(error_buf));
    ASSERT_NOT_NULL(single_bs);
    ASSERT_NOT_NULL(double_bs);
    ASSERT_EQ(strcmp(single_bs, double_bs), 0);
    free(single_bs);
    free(double_bs);

    tests_passed++;
}

int main(void) {
    printf("Running parser tests...\n\n");

    RUN_TEST(single_atom);
    RUN_TEST(simple_chain);
    RUN_TEST(branched_chain);
    RUN_TEST(double_bond);
    RUN_TEST(triple_bond);
    RUN_TEST(benzene_kekulized);
    RUN_TEST(benzene_aromatic);
    RUN_TEST(charged_atoms);
    RUN_TEST(disconnected_fragments);
    RUN_TEST(cyclopropane);
    RUN_TEST(naphthalene);
    RUN_TEST(isotope);
    RUN_TEST(explicit_hydrogen);
    RUN_TEST(chirality);
    RUN_TEST(invalid_smiles);
    RUN_TEST(valence_and_aromatic_bonds);
    RUN_TEST(ethanol);
    RUN_TEST(acetic_acid);
    RUN_TEST(multiple_rings);
    RUN_TEST(stereo_double_bond);
    RUN_TEST(halogens);
    RUN_TEST(escaped_backslash_and_metal_coordination);

    printf("\n");
    printf("Tests passed: %d\n", tests_passed);
    printf("Tests failed: %d\n", tests_failed);

    return tests_failed > 0 ? 1 : 0;
}
