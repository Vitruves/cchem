/**
 * @file test_molecule.c
 * @brief Tests for molecule data structure
 */

#include <stdio.h>
#include <string.h>
#include <math.h>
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

#define ASSERT_NEAR(a, b, eps) do { \
    if (!(fabs((a) - (b)) <= (eps))) { \
        printf("FAILED: %s != %s (line %d)\n", #a, #b, __LINE__); \
        tests_failed++; \
        return; \
    } \
} while(0)

#define ASSERT_TRUE(x) ASSERT_EQ(!!(x), 1)
#define ASSERT_FALSE(x) ASSERT_EQ(!!(x), 0)
#define ASSERT_NOT_NULL(x) ASSERT_TRUE((x) != NULL)

TEST(create_molecule) {
    molecule_t* mol = molecule_create();
    ASSERT_NOT_NULL(mol);
    ASSERT_EQ(mol->num_atoms, 0);
    ASSERT_EQ(mol->num_bonds, 0);

    molecule_free(mol);
    tests_passed++;
}

TEST(add_atoms) {
    molecule_t* mol = molecule_create();

    int idx1 = molecule_add_atom(mol, ELEM_C);
    int idx2 = molecule_add_atom(mol, ELEM_O);
    int idx3 = molecule_add_atom(mol, ELEM_N);

    ASSERT_EQ(idx1, 0);
    ASSERT_EQ(idx2, 1);
    ASSERT_EQ(idx3, 2);
    ASSERT_EQ(mol->num_atoms, 3);

    ASSERT_EQ(mol->atoms[0].element, ELEM_C);
    ASSERT_EQ(mol->atoms[1].element, ELEM_O);
    ASSERT_EQ(mol->atoms[2].element, ELEM_N);

    molecule_free(mol);
    tests_passed++;
}

TEST(add_bonds) {
    molecule_t* mol = molecule_create();

    molecule_add_atom(mol, ELEM_C);
    molecule_add_atom(mol, ELEM_C);
    molecule_add_atom(mol, ELEM_C);

    int bond1 = molecule_add_bond(mol, 0, 1, BOND_SINGLE);
    int bond2 = molecule_add_bond(mol, 1, 2, BOND_DOUBLE);

    ASSERT_EQ(bond1, 0);
    ASSERT_EQ(bond2, 1);
    ASSERT_EQ(mol->num_bonds, 2);

    ASSERT_EQ(mol->bonds[0].type, BOND_SINGLE);
    ASSERT_EQ(mol->bonds[1].type, BOND_DOUBLE);

    /* Check connectivity */
    ASSERT_EQ(mol->atoms[0].num_neighbors, 1);
    ASSERT_EQ(mol->atoms[1].num_neighbors, 2);
    ASSERT_EQ(mol->atoms[2].num_neighbors, 1);

    molecule_free(mol);
    tests_passed++;
}

TEST(get_bond_between) {
    molecule_t* mol = molecule_create();

    molecule_add_atom(mol, ELEM_C);
    molecule_add_atom(mol, ELEM_O);
    molecule_add_bond(mol, 0, 1, BOND_DOUBLE);

    bond_t* bond = molecule_get_bond_between(mol, 0, 1);
    ASSERT_NOT_NULL(bond);
    ASSERT_EQ(bond->type, BOND_DOUBLE);

    /* Both directions should work */
    bond = molecule_get_bond_between(mol, 1, 0);
    ASSERT_NOT_NULL(bond);

    /* Non-existent bond */
    molecule_add_atom(mol, ELEM_C);
    bond = molecule_get_bond_between(mol, 0, 2);
    ASSERT_TRUE(bond == NULL);

    molecule_free(mol);
    tests_passed++;
}

TEST(clone_molecule) {
    char error_buf[256];
    molecule_t* mol = smiles_to_molecule("c1ccccc1", error_buf, sizeof(error_buf));
    ASSERT_NOT_NULL(mol);

    molecule_t* clone = molecule_clone(mol);
    ASSERT_NOT_NULL(clone);

    ASSERT_EQ(clone->num_atoms, mol->num_atoms);
    ASSERT_EQ(clone->num_bonds, mol->num_bonds);

    /* Atoms should match */
    for (int i = 0; i < mol->num_atoms; i++) {
        ASSERT_EQ(clone->atoms[i].element, mol->atoms[i].element);
        ASSERT_EQ(clone->atoms[i].aromatic, mol->atoms[i].aromatic);
    }

    molecule_free(mol);
    molecule_free(clone);
    tests_passed++;
}

TEST(find_fragments) {
    char error_buf[256];

    /* Single fragment */
    molecule_t* mol = smiles_to_molecule("CCCC", error_buf, sizeof(error_buf));
    ASSERT_NOT_NULL(mol);
    ASSERT_EQ(mol->num_fragments, 1);
    molecule_free(mol);

    /* Two fragments */
    mol = smiles_to_molecule("CC.CC", error_buf, sizeof(error_buf));
    ASSERT_NOT_NULL(mol);
    ASSERT_EQ(mol->num_fragments, 2);
    molecule_free(mol);

    /* Three fragments */
    mol = smiles_to_molecule("C.C.C", error_buf, sizeof(error_buf));
    ASSERT_NOT_NULL(mol);
    ASSERT_EQ(mol->num_fragments, 3);
    molecule_free(mol);

    tests_passed++;
}

TEST(find_rings) {
    char error_buf[256];

    /* No rings */
    molecule_t* mol = smiles_to_molecule("CCCC", error_buf, sizeof(error_buf));
    ASSERT_NOT_NULL(mol);
    molecule_find_rings(mol);
    ASSERT_EQ(mol->num_rings, 0);
    molecule_free(mol);

    /* Single ring (benzene) */
    mol = smiles_to_molecule("c1ccccc1", error_buf, sizeof(error_buf));
    ASSERT_NOT_NULL(mol);
    molecule_find_rings(mol);
    ASSERT_EQ(mol->num_rings, 1);
    ASSERT_EQ(mol->rings[0].size, 6);
    molecule_free(mol);

    /* Three-membered ring */
    mol = smiles_to_molecule("C1CC1", error_buf, sizeof(error_buf));
    ASSERT_NOT_NULL(mol);
    molecule_find_rings(mol);
    ASSERT_EQ(mol->num_rings, 1);
    ASSERT_EQ(mol->rings[0].size, 3);
    molecule_free(mol);

    tests_passed++;
}

TEST(is_connected) {
    char error_buf[256];

    /* Connected molecule */
    molecule_t* mol = smiles_to_molecule("CCCC", error_buf, sizeof(error_buf));
    ASSERT_NOT_NULL(mol);
    ASSERT_TRUE(molecule_is_connected(mol));
    molecule_free(mol);

    /* Disconnected molecule */
    mol = smiles_to_molecule("C.C", error_buf, sizeof(error_buf));
    ASSERT_NOT_NULL(mol);
    ASSERT_FALSE(molecule_is_connected(mol));
    molecule_free(mol);

    tests_passed++;
}

TEST(heavy_atom_count) {
    char error_buf[256];

    molecule_t* mol = smiles_to_molecule("CCO", error_buf, sizeof(error_buf));
    ASSERT_NOT_NULL(mol);
    ASSERT_EQ(molecule_num_heavy_atoms(mol), 3);
    molecule_free(mol);

    /* With explicit hydrogen */
    mol = smiles_to_molecule("[H]C([H])([H])O[H]", error_buf, sizeof(error_buf));
    ASSERT_NOT_NULL(mol);
    /* Should have 2 heavy atoms (C and O), rest are H */
    ASSERT_EQ(molecule_num_heavy_atoms(mol), 2);
    ASSERT_EQ(atom_get_degree(&mol->atoms[1]), 4);
    ASSERT_EQ(atom_get_heavy_degree(&mol->atoms[1]), 1);
    ASSERT_EQ(atom_get_degree(&mol->atoms[4]), 2);
    ASSERT_EQ(atom_get_heavy_degree(&mol->atoms[4]), 1);
    atom_t carbon = mol->atoms[1];
    ASSERT_EQ(atom_remove_neighbor(&carbon, 0), CCHEM_OK);
    ASSERT_EQ(atom_get_degree(&carbon), 3);
    ASSERT_EQ(atom_get_heavy_degree(&carbon), 1);
    ASSERT_EQ(atom_remove_neighbor(&carbon, 4), CCHEM_OK);
    ASSERT_EQ(atom_get_heavy_degree(&carbon), 0);
    molecule_free(mol);

    mol = molecule_create();
    ASSERT_NOT_NULL(mol);
    ASSERT_EQ(molecule_add_atom(mol, ELEM_H), 0);
    molecule_calc_implicit_h(mol);
    ASSERT_EQ(mol->atoms[0].implicit_h_count, 0);
    ASSERT_NEAR(molecule_calc_weight(mol), 1.008, 1e-12);
    ASSERT_EQ(molecule_add_atom(mol, ELEM_O), 1);
    ASSERT_EQ(molecule_add_bond(mol, 0, 1, BOND_SINGLE), 0);
    molecule_calc_implicit_h(mol);
    ASSERT_EQ(atom_get_heavy_degree(&mol->atoms[0]), 1);
    ASSERT_EQ(atom_get_heavy_degree(&mol->atoms[1]), 0);
    ASSERT_EQ(atom_get_degree(&mol->atoms[1]), 2);
    ASSERT_NEAR(molecule_calc_weight(mol), 18.015, 1e-12);
    mol->atoms[0].element = ELEM_F;
    molecule_calc_implicit_h(mol);
    ASSERT_EQ(atom_get_heavy_degree(&mol->atoms[1]), 1);
    ASSERT_NEAR(mol->molecular_weight, 36.005, 1e-12);
    molecule_free(mol);

    tests_passed++;
}

TEST(edit_graph) {
    descriptors_init();
    const char* names[] = {"FragmentCount", "UnsaturationCount", "HydrogenCount",
                           "SingleBondCount", "DoubleBondCount"};
    descriptor_value_t v[5];
    molecule_t* mol = smiles_to_molecule("C.O", NULL, 0);
    ASSERT_NOT_NULL(mol);
    ASSERT_EQ(molecule_num_fragments(mol), 2);
    ASSERT_FALSE(molecule_is_connected(mol));

    ASSERT_EQ(molecule_add_bond(mol, 0, 1, BOND_SINGLE), 0);
    molecule_calc_implicit_h(mol);
    ASSERT_TRUE(molecule_is_connected(mol));
    ASSERT_EQ(descriptors_compute_batch(mol, names, 5, v), CCHEM_OK);
    ASSERT_EQ(v[0].i, 1);
    ASSERT_EQ(v[1].i, 0);
    ASSERT_EQ(v[2].i, 4);
    ASSERT_EQ(v[3].i, 1);
    ASSERT_EQ(v[4].i, 0);
    ASSERT_NEAR(mol->molecular_weight, 32.042, 1e-12);

    ASSERT_EQ(molecule_add_bond(mol, 1, 0, BOND_DOUBLE), 0);
    ASSERT_EQ(mol->atoms[0].total_bond_order, 2);
    ASSERT_EQ(mol->atoms[1].total_bond_order, 2);
    molecule_calc_implicit_h(mol);
    ASSERT_EQ(molecule_find_rings(mol), CCHEM_OK);
    ASSERT_EQ(descriptors_compute_batch(mol, names, 5, v), CCHEM_OK);
    ASSERT_EQ(v[0].i, 1);
    ASSERT_EQ(v[1].i, 1);
    ASSERT_EQ(v[2].i, 2);
    ASSERT_EQ(v[3].i, 0);
    ASSERT_EQ(v[4].i, 1);
    ASSERT_NEAR(mol->molecular_weight, 30.026, 1e-12);

    /* A clone has exactly enough capacity for the original graph. */
    molecule_t* copy = molecule_clone(mol);
    ASSERT_NOT_NULL(copy);
    ASSERT_EQ(molecule_add_atom_full(copy, &copy->atoms[1]), 2);
    molecule_calc_implicit_h(copy);
    ASSERT_FALSE(molecule_is_connected(copy));
    ASSERT_EQ(molecule_num_fragments(copy), 2);
    ASSERT_EQ(copy->atoms[2].num_neighbors, 0);
    ASSERT_EQ(copy->atoms[2].implicit_h_count, 2);
    ASSERT_NEAR(copy->molecular_weight, 48.041, 1e-12);
    ASSERT_EQ(molecule_get_fragment_info(copy, NULL, NULL, NULL), CCHEM_OK);
    ASSERT_EQ(copy->fragment_ids[2], 1);
    ASSERT_EQ(molecule_num_fragments(mol), 1);
    molecule_free(copy);
    molecule_free(mol);
    descriptors_cleanup();
    tests_passed++;
}

TEST(batch_view) {
    const char* inputs[] = {"[H]C([H])([H])O[H]", "CC(=O)NC", "C/C=C/C", "CCCC",
                            "C#CC#N", "C1=CC=CC=C1", "[2H]O[2H]", "[NH4+]", "[HH]", "[3*]C"};
    const char* names[] = {"HeavyAtomCount", "HydrogenCount", "SingleBondCount", "DoubleBondCount",
                           "TripleBondCount", "AromaticBondCount", "RotatableBondCount", "NetCharge"};
    descriptors_init();
    arena_t* arena = arena_create_default();
    ASSERT_NOT_NULL(arena);
    mol_soa_t view;
    for (size_t i = 0; i < sizeof(inputs) / sizeof(*inputs); i++) {
        molecule_t* mol = smiles_to_molecule(inputs[i], NULL, 0);
        ASSERT_NOT_NULL(mol);
        arena_reset(arena);
        ASSERT_TRUE(mol_soa_init(&view, mol, arena));
        descriptor_value_t v[8];
        ASSERT_EQ(descriptors_compute_batch(mol, names, 8, v), CCHEM_OK);
        ASSERT_EQ(view.num_heavy_atoms, v[0].i);
        ASSERT_EQ(view.count_H + view.total_implicit_h, v[1].i);
        ASSERT_EQ(view.count_single_bonds, v[2].i);
        ASSERT_EQ(view.count_double_bonds, v[3].i);
        ASSERT_EQ(view.count_triple_bonds, v[4].i);
        ASSERT_EQ(view.count_aromatic_bonds, v[5].i);
        ASSERT_EQ(view.count_rotatable_bonds, v[6].i);
        ASSERT_EQ(view.total_charge, v[7].i);
        ASSERT_EQ(mol->total_charge, v[7].i);
        molecule_reset(mol);
        ASSERT_TRUE(mol_soa_init(&view, mol, arena));
        ASSERT_EQ(view.count_H + view.total_implicit_h, 0);
        ASSERT_EQ(view.total_charge, 0);
        molecule_free(mol);
    }
    arena_free(arena);
    descriptors_cleanup();
    tests_passed++;
}

TEST(molecular_weight) {
    const double e = 0.000548579909;
    const struct { const char* smiles; double avg, heavy, exact; } cases[] = {
        {"C", 16.043, 12.011, 16.031300128},
        {"O", 18.015, 15.999, 18.010564684},
        {"[H]O[H]", 18.015, 15.999, 18.010564684},
        {"[2H]O[2H]", 20.027203556, 15.999, 20.023118176},
        {"[3H]", 3.016049278, 0, 3.016049278},
        {"[3*]C", 15.035, 12.011, 15.023475096},
        {"[999C]", 999, 999, 999},
        {"[H+]", 1.008, 0, 1.007825032 - e},
        {"[H-]", 1.008, 0, 1.007825032 + e},
        {"[O-2]", 15.999, 15.999, 15.99491462 + 2*e},
        {"[13CH3]CO", 47.06135484, 41.01335484, 47.045219652},
        {"[Na+].[Cl-]", 58.443, 58.443, 57.95862196},
        {"[NH4+]", 18.039, 14.007, 14.003074 + 4*1.007825032 - e}
    };
    for (size_t i = 0; i < sizeof(cases) / sizeof(*cases); i++) {
        molecule_t* mol = smiles_to_molecule(cases[i].smiles, NULL, 0);
        ASSERT_NOT_NULL(mol);
        ASSERT_NEAR(molecule_calc_weight(mol), cases[i].avg, 1e-12);
        ASSERT_EQ(mol->molecular_weight, molecule_calc_weight(mol));
        ASSERT_EQ(mol->total_charge, molecule_calc_charge(mol));
        ASSERT_NEAR(molecule_calc_heavy_weight(mol), cases[i].heavy, 1e-12);
        ASSERT_NEAR(molecule_exact_mass(mol), cases[i].exact, 1e-12);
        molecule_free(mol);
    }

    tests_passed++;
}

TEST(validate_molecule) {
    char error_buf[256];
    molecule_t* mol = smiles_to_molecule("c1ccccc1", error_buf, sizeof(error_buf));
    ASSERT_NOT_NULL(mol);

    ASSERT_EQ(molecule_validate(mol), CCHEM_OK);

    molecule_free(mol);
    tests_passed++;
}

TEST(implicit_hydrogen) {
    char error_buf[256];
    ASSERT_EQ(element_default_valence(ELEM_B, -1), 4);
    ASSERT_EQ(element_default_valence(ELEM_C, -1), 3);
    ASSERT_EQ(element_default_valence(ELEM_C, 1), 3);
    ASSERT_EQ(element_default_valence(ELEM_N, 1), 4);
    ASSERT_EQ(element_default_valence(ELEM_O, -1), 1);
    ASSERT_EQ(element_default_valence(ELEM_F, -1), 0);

    /* Methane - carbon should have 4 implicit H */
    molecule_t* mol = smiles_to_molecule("C", error_buf, sizeof(error_buf));
    ASSERT_NOT_NULL(mol);
    ASSERT_EQ(mol->atoms[0].implicit_h_count, 4);
    molecule_free(mol);

    /* Methanol - OH has 1 implicit H */
    mol = smiles_to_molecule("CO", error_buf, sizeof(error_buf));
    ASSERT_NOT_NULL(mol);
    ASSERT_EQ(mol->atoms[1].implicit_h_count, 1); /* O atom */
    molecule_free(mol);

    /* Ammonia - N has 3 implicit H */
    mol = smiles_to_molecule("N", error_buf, sizeof(error_buf));
    ASSERT_NOT_NULL(mol);
    ASSERT_EQ(mol->atoms[0].implicit_h_count, 3);
    molecule_free(mol);

    tests_passed++;
}

TEST(atom_neighbors) {
    char error_buf[256];
    molecule_t* mol = smiles_to_molecule("CC(C)C", error_buf, sizeof(error_buf));
    ASSERT_NOT_NULL(mol);

    /* Central carbon (index 1) should have 3 neighbors */
    ASSERT_EQ(mol->atoms[1].num_neighbors, 3);
    ASSERT_TRUE(atom_is_bonded_to(&mol->atoms[1], 0));
    ASSERT_TRUE(atom_is_bonded_to(&mol->atoms[1], 2));
    ASSERT_TRUE(atom_is_bonded_to(&mol->atoms[1], 3));

    /* End carbons should have 1 neighbor */
    ASSERT_EQ(mol->atoms[0].num_neighbors, 1);
    ASSERT_EQ(mol->atoms[2].num_neighbors, 1);
    ASSERT_EQ(mol->atoms[3].num_neighbors, 1);

    molecule_free(mol);
    tests_passed++;
}

TEST(bond_order) {
    molecule_t* mol = molecule_create();

    molecule_add_atom(mol, ELEM_C);
    molecule_add_atom(mol, ELEM_C);

    ASSERT_EQ(bond_from_smiles_char('$'), BOND_NONE);
    ASSERT_EQ(molecule_add_bond(mol, 0, 1, BOND_NONE), -1);
    ASSERT_EQ(molecule_add_bond(mol, 0, 1, (bond_type_t)99), -1);
    ASSERT_EQ(mol->num_bonds, 0);
    ASSERT_EQ(molecule_num_fragments(mol), 2);
    molecule_add_bond(mol, 0, 1, BOND_SINGLE);
    ASSERT_EQ(molecule_add_bond(mol, 0, 1, BOND_NONE), -1);
    ASSERT_EQ(bond_get_int_order(&mol->bonds[0]), 1);

    mol->bonds[0].type = BOND_DOUBLE;
    ASSERT_EQ(bond_get_int_order(&mol->bonds[0]), 2);

    mol->bonds[0].type = BOND_TRIPLE;
    ASSERT_EQ(bond_get_int_order(&mol->bonds[0]), 3);

    mol->bonds[0].type = BOND_AROMATIC;
    ASSERT_NEAR(bond_get_order(&mol->bonds[0]), 1.5, 0.01);
    mol->bonds[0].type = BOND_RING_AROMATIC;
    ASSERT_EQ(bond_get_int_order(&mol->bonds[0]), 1);
    ASSERT_EQ(bond_get_order(&mol->bonds[0]), 1.5);
    mol->bonds[0].type = BOND_NONE;
    ASSERT_EQ(molecule_validate(mol), CCHEM_ERROR_INVALID_INPUT);

    molecule_free(mol);
    tests_passed++;
}

int main(void) {
    printf("Running molecule tests...\n\n");

    RUN_TEST(create_molecule);
    RUN_TEST(add_atoms);
    RUN_TEST(add_bonds);
    RUN_TEST(get_bond_between);
    RUN_TEST(clone_molecule);
    RUN_TEST(find_fragments);
    RUN_TEST(find_rings);
    RUN_TEST(is_connected);
    RUN_TEST(heavy_atom_count);
    RUN_TEST(edit_graph);
    RUN_TEST(batch_view);
    RUN_TEST(molecular_weight);
    RUN_TEST(validate_molecule);
    RUN_TEST(implicit_hydrogen);
    RUN_TEST(atom_neighbors);
    RUN_TEST(bond_order);

    printf("\n");
    printf("Tests passed: %d\n", tests_passed);
    printf("Tests failed: %d\n", tests_failed);

    return tests_failed > 0 ? 1 : 0;
}
