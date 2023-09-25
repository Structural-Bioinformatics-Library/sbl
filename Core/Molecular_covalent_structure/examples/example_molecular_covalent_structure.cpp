#include <iostream>
#include <sstream>
#include <iterator>
#include <algorithm>

#include <SBL/Models/Atom_with_hierarchical_info_traits.hpp>

#include <SBL/CSB/Particle_info_for_proteins.hpp>
#include <SBL/CSB/Molecular_covalent_structure.hpp>
#include <SBL/CSB/Molecular_covalent_structure_builder_for_proteins.hpp>

#include <SBL/IO/Molecular_covalent_structure_loader.hpp>

typedef SBL::Models::T_Atom_with_hierarchical_info_traits<>                  Particle_traits;

typedef SBL::CSB::T_Particle_info_for_proteins<Particle_traits>              Particle_info;
typedef SBL::CSB::T_Particle_info_traits<Particle_info>                      Particle_info_traits;
typedef SBL::CSB::T_Molecular_covalent_structure<Particle_info>              Covalent_structure;
typedef SBL::CSB::T_Molecular_covalent_structure_builder_for_proteins<Covalent_structure> Covalent_structure_builder;

typedef SBL::IO::T_Molecular_covalent_structure_loader<Covalent_structure_builder> Covalent_structure_loader;

int main(int argc, char *argv[])
{
  if(argc < 2) {
    return -1;
  }
  
  //Loads the covalent structure from a PDB file.
  Covalent_structure_loader loader;
  loader.set_loaded_file_paths({argv[1]});
  loader.set_loaded_water(false);//(true);
  if(argc > 2) {
    loader.set_coarse_level(atoi(argv[2]));
  }
  loader.set_allow_incomplete_chains(true);
  bool b = loader.load(true, std::cout);
  if(!b) {
    return -1;
  }
  
  Covalent_structure& S = loader.get_molecular_covalent_structures()[0];
  std::ofstream out("structure.dot");
  S.print(out);
  out.close();

  std::cout << "Number of bonds (theoretical vs traversal) : " << boost::num_edges(S.get_graph()) << " " << std::distance(S.bonds_begin(true), S.bonds_end(true)) << "/" << std::distance(S.bonds_begin(false), S.bonds_end(false)) << std::endl;
  
  //Compute the theoretical number of bond angles.
  unsigned nb = 0;
  for(Covalent_structure::Particles_iterator it = S.particles_begin(false); it != S.particles_end(false); it++)
    {
      unsigned n = boost::degree(*it, S.get_graph());
      if(n > 1)
	nb += n*(n-1)/2;   
    }

  std::cout << "Number of bond angles (theoretical vs traversal) : " << nb << " " << std::distance(S.bond_angles_begin(true), S.bond_angles_end(true)) << "/" << std::distance(S.bond_angles_begin(false), S.bond_angles_end(false)) << std::endl;
  
  //Compute the theoretical number of proper dihedrals.
  nb = 0;
  for(Covalent_structure::Bonds_iterator it = S.bonds_begin(false); it != S.bonds_end(false); it++)
    {
      unsigned n1 = boost::degree(boost::source(*it, S.get_graph()), S.get_graph()) - 1;
      unsigned n2 = boost::degree(boost::target(*it, S.get_graph()), S.get_graph()) - 1;
      if(n1 > 0 && n2 > 0)
	nb += n1*n2;   
    }

  std::cout << "Number of proper dihedrals (theoretical vs traversal) : " << nb << " " << std::distance(S.dihedral_angles_begin(true), S.dihedral_angles_end(true)) << "/" << std::distance(S.dihedral_angles_begin(false), S.dihedral_angles_end(false)) << std::endl;
  
  //Compute the theoretical number of improper angles.
  nb = 0;
  for(Covalent_structure::Particles_iterator it = S.particles_begin(false); it != S.particles_end(false); it++)
    {
      unsigned n = boost::degree(*it, S.get_graph());
      if(n > 2)
	nb += n*(n-1)*(n-2)/6;   
    }



  std::vector<Covalent_structure::Particle_rep> ccs;
  S.get_molecules(std::back_inserter(ccs));
  std::cout << "Number of molecules : " << ccs.size() << std::endl;
  for(unsigned i = 0; i < ccs.size(); i++)
    {
      Covalent_structure mol;
      S.get_molecule(ccs[i], mol);
      std::cout << "Molecule " << (i+1) << " (particles / bonds) : " << std::distance(mol.particles_begin(true), mol.particles_end(true)) << "/" << std::distance(mol.particles_begin(false), mol.particles_end(false)) << " / " << std::distance(mol.bonds_begin(true), mol.bonds_end(true)) << "/" << std::distance(mol.bonds_begin(false), mol.bonds_end(false))  << std::endl;
      Covalent_structure::Particles_iterator jt = mol.particles_begin(false);
      Covalent_structure::Particle_rep p = *jt;
      std::cout << "First atom: " << mol.get_graph()[p].atom_name << " "  << mol.get_graph()[p].res_name << " "  << mol.get_graph()[p].res_id << mol.get_graph()[p].ins_code << " " <<  mol.get_graph()[p].chain_id << std::endl;
      Covalent_structure::Particles_iterator next = jt;
      next++;
      while(next != mol.particles_end(false))
	{
	  jt++;
	  next++;
	}
      p = *jt;
      std::cout << "Last atom: " << mol.get_graph()[p].atom_name << " "  << mol.get_graph()[p].res_name << " "  << mol.get_graph()[p].res_id << mol.get_graph()[p].ins_code << " " <<  mol.get_graph()[p].chain_id << std::endl;
    }

  //Special feature : look for a particle from info :
  std::pair<bool, Covalent_structure::Particle_rep> pp = Particle_info_traits::Finder()(S, 'A', 1);
  if (!pp.first) { std::cout << "CA in 1 residue of chain A not found." << std::endl; }

  return 0;
}
