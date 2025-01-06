#include <SBL/IO/Molecular_covalent_structure_loader_from_MOL.hpp>

#include <SBL/CSB/Particle_info_string.hpp>

#include <SBL/Models/Atom_with_hierarchical_info_traits.hpp>

int main(int argc, char *argv[]) {

  if(argc != 2) {
    return -1;
  }

  std::string data_dir = argv[1];
  if (data_dir.back() != '/') 
        data_dir += '/';

  typedef SBL::CSB::T_Molecular_covalent_structure<std::string> Default_molecular_covalent_structure;

  typedef SBL::IO::T_Molecular_covalent_structure_loader_from_MOL<Default_molecular_covalent_structure> Molecular_covalent_structure_loader;

  unsigned verbose = 3;
  {
    // Test opening a simple and repetitive pdb file with very small header
    Molecular_covalent_structure_loader mcsl;
    mcsl.add_input_file_name(data_dir + "aspirin.mol");

    bool b = mcsl.load(verbose, std::cout);

    if(!b) { std::cerr << __LINE__ << std::endl; return -1; }

    if (mcsl.get_molecular_covalent_structures().size() != 1) { return -1;}

    auto& mcs = mcsl.get_molecular_covalent_structures()[0];

    std::size_t exp_nb_connected_components =1;
    std::vector<Molecular_covalent_structure_loader::Molecular_covalent_structure::Particle_rep> ps;
    mcs.get_molecules(std::back_inserter(ps));
    std::size_t nb_connected_components = ps.size();

    if (nb_connected_components != exp_nb_connected_components) { std::cerr << __LINE__ << std::endl; return -1; }

    std::size_t exp_nb_particles = 21;
    std::size_t nb_particles = mcs.get_number_of_particles();

    if (nb_particles != exp_nb_particles) { std::cerr << __LINE__ << std::endl; return -1; }
  }
}
