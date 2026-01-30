// #include <SBL/IO/Protein_representation_loader.hpp>
#include <SBL/CSB/Protein_representation_instantiations.hpp>

int main(int argc, char *argv[]) {

  if(argc != 2) {
    return -1;
  }

  std::string data_dir = argv[1];
  // Ensure data_dir ends with a slash
  if (!data_dir.empty() && data_dir.back() != '/') {
    data_dir += '/';
  }
  
  /*
  typedef SBL::IO::T_Protein_representation_loader<SBL::IO::Default_protein_representation> Protein_representation_loader;
  typedef typename Protein_representation_loader::Molecular_covalent_structure_loader Molecular_covalent_structure_loader;
*/
  typedef SBL::CSB::Protein_representation_HIT                                   Protein_representation;
  typedef SBL::CSB::Protein_loader_HIT                                           Protein_representation_loader;
  typedef typename Protein_representation_loader::Molecular_covalent_structure_loader Molecular_covalent_structure_loader;

  unsigned verbose = 3;
  {
    // Test opening different file formats
    Protein_representation_loader prl;
    Molecular_covalent_structure_loader& mcsl = prl.get_molecular_covalent_structure_loader();
    mcsl.set_loaded_file_paths({data_dir + "1vfb.pdb", data_dir + "ala5.pdb", data_dir + "6a5j.cif"});
    mcsl.set_loaded_hydrogens(true);
    mcsl.set_loaded_water(false); // Water is already artificially removed from the file
    mcsl.set_coarse_level(0);
    mcsl.set_loaded_occupancy_mode(SBL::IO::Occ_pol::OP_MAX);

    bool b = prl.load(verbose, std::cout);

    if (!b) { return -1; }

    if (prl.get_protein_representations().size() != 3) { return -1; }

    auto pr_0 = prl.get_protein_representations()[0];
    if (pr_0->get_number_of_chains() != 3) { return -1; }

    std::size_t exp_nb_embedded_particles_A = 1020;
    std::size_t nb_embedded_particles_A = pr_0->get_chain('A').get_number_of_embedded_particles();
    if (nb_embedded_particles_A != exp_nb_embedded_particles_A) { std::cerr << __LINE__ << std::endl; return -1; }

    std::size_t exp_nb_embedded_particles_B = 1123;
    std::size_t nb_embedded_particles_B = pr_0->get_chain('B').get_number_of_embedded_particles();
    if (nb_embedded_particles_B != exp_nb_embedded_particles_B) { std::cerr << __LINE__ << std::endl; return -1; }

    std::size_t exp_nb_embedded_particles_C = 1265;
    std::size_t nb_embedded_particles_C = pr_0->get_chain('C').get_number_of_embedded_particles();
    if (nb_embedded_particles_C != exp_nb_embedded_particles_C) { std::cerr << __LINE__ << std::endl; return -1; }

    auto& pcA = pr_0->get_chain('A');
    auto& pcB = pr_0->get_chain('B');
    auto& pcC = pr_0->get_chain('C');
    auto& mcs_A = pcA.get_covalent_structure();
    auto& mcs_B = pcB.get_covalent_structure();
    auto& mcs_C = pcC.get_covalent_structure();

    auto a_A_0 = typename Molecular_covalent_structure_loader::Molecular_covalent_structure_builder::Molecular_covalent_structure::Particle_info_traits::Finder()(mcs_A, 'A', 1, "CA");
    if (a_A_0.first == false) { std::cerr << __LINE__ << std::endl; return -1; }
    // Note: mcs_B references the same shared covalent structure that contains all chains,
    // so searching for chain A atoms in mcs_B will succeed (this is expected behavior)

    auto atom_A_CA = mcs_A.get_graph()[a_A_0.second].atom;
    float exp_mcs_A_CA_x(25.119);
    // Retrieved from the atom of the first Molecular_model of the Molecular_system
    // float mcs_A_CA_x_atom = atom_A_CA->x();
    // Retrieved from the conformation through the Molecular_covalent_structure mapping to the Molecular_conformation
    float mcs_A_CA_x = pcA.get_x(*atom_A_CA);
    if (mcs_A_CA_x != exp_mcs_A_CA_x) { std::cerr << __LINE__ << std::endl; return -1; }

    auto a_B = typename Molecular_covalent_structure_loader::Molecular_covalent_structure_builder::Molecular_covalent_structure::Particle_info_traits::Finder()(mcs_B, 'B', 104, "O");
    if (a_B.first == false) { std::cerr << __LINE__ << std::endl; return -1; }

    auto atom_B_O = mcs_B.get_graph()[a_B.second].atom;
    float exp_mcs_B_O_x(46.493);
    // Retrieved from the atom of the first Molecular_model of the Molecular_system
    // float mcs_B_O_x_atom = atom_B_O->x();
    // Retrieved from the conformation through the Molecular_covalent_structure mapping to the Molecular_conformation
    float mcs_B_O_x = pcB.get_x(*atom_B_O);
    if (mcs_B_O_x != exp_mcs_B_O_x) { std::cerr << __LINE__ << std::endl; return -1; }

    auto a_C = typename Molecular_covalent_structure_loader::Molecular_covalent_structure_builder::Molecular_covalent_structure::Particle_info_traits::Finder()(mcs_C, 'C', 92, "H");
    if (a_C.first == false) { std::cerr << __LINE__ << std::endl; return -1; }
    auto atom_C_H = mcs_C.get_graph()[a_C.second].atom;
    float exp_mcs_C_H_x(56.081);
    // Retrieved from the atom of the first Molecular_model of the Molecular_system
    // float mcs_C_H_x_atom = atom_C_H->x();
    // Retrieved from the conformation through the Molecular_covalent_structure mapping to the Molecular_conformation
    float mcs_C_H_x = pcC.get_x(*atom_C_H);
    if (mcs_C_H_x != exp_mcs_C_H_x) { std::cerr << __LINE__ << std::endl; return -1; }

    auto pr_1 = prl.get_protein_representations()[1];
    if (pr_1->get_number_of_chains() != 1) { std::cerr << __LINE__ << std::endl; return -1;  }


    auto pr_2 = prl.get_protein_representations()[2];
    if (pr_2->get_number_of_chains() != 1) { std::cerr << __LINE__ << std::endl; return -1; }
  }

  return 0;
}
