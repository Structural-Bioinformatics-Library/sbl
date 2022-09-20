#include <iostream>
#include <fstream>

#include <SBL/Models/Atom_with_hierarchical_info_traits.hpp>
#include <SBL/CSB/Particle_info_for_proteins.hpp>
#include <SBL/CSB/Molecular_covalent_structure.hpp>
#include <SBL/Models/Conformation_traits_vector.hpp>
#include <SBL/CSB/Canonize_conformation.hpp>
#include <SBL/Models/Conformations_file_loader.hpp>
#include <SBL/IO/Molecular_covalent_structure_loader_from_PDB.hpp>
#include <SBL/IO/VMD_viewer.hpp>
#include <SBL/IO/PyMOL_viewer.hpp>
#include <SBL/IO/Sphere_3_molecular_view.hpp>
#include <CGAL/Cartesian.h>

typedef std::vector<double> Conformation;
typedef ESBTL::Molecular_system<ESBTL::Default_system_items, ESBTL::CGAL::EPIC_kernel_with_atom::Point_3> ESBTL_system;
typedef SBL::Models::T_Atom_with_hierarchical_info_traits<>                  Particle_traits;
typedef SBL::CSB::T_Particle_info_for_proteins<Particle_traits>              Particle_info;
typedef SBL::CSB::T_Molecular_covalent_structure<Particle_info> Covalent_structure;
typedef SBL::CSB::T_Canonize_conformation<Covalent_structure, Conformation> Canonize_conformation;

typedef SBL::Models::T_Conformations_file_loader<Conformation,
						 SBL::Models::T_Conformation_builder_cartesian_default<Conformation>,
						 ESBTL_system> Conformations_loader;
typedef SBL::CSB::T_Molecular_covalent_structure_builder_for_proteins<Covalent_structure>                       Covalent_structure_builder;
typedef SBL::IO::T_Molecular_covalent_structure_loader_from_PDB<Particle_traits, Covalent_structure, Covalent_structure_builder> Covalent_structure_loader;

typedef CGAL::Cartesian<double>::Sphere_3 Sphere_3;
typedef CGAL::Cartesian<double>::Point_3 Point_3;

void make_vmd_output(const Conformation& C, const std::string& color)
{
  std::vector<Sphere_3> atoms(C.size()/3);
  for(std::size_t i = 0; i < atoms.size(); i++)
    atoms[i] = Sphere_3(Point_3(C[3*i], C[3*i+1], C[3*i+2]), 1);

  std::ofstream out("canonized.vmd");
  {
    SBL::IO::VMD_viewer viewer(out);
    viewer.set_color(color);
    viewer << std::make_pair("Canonized", std::make_pair(atoms.begin(), atoms.end()));
  }
  out.close();
}

void make_vmd_output_for_VA(const Canonize_conformation::Canonized_segment& C, const std::vector<double>& com, const std::string& color, std::ofstream& out)
{
  std::vector<Sphere_3> atoms;
  for(typename Canonize_conformation::Canonized_segment::const_iterator it = C.begin();
      it != C.end();
      it++)
    atoms.push_back(Sphere_3(Point_3(it->second[0], it->second[1], it->second[2]), 1));

  atoms.push_back(Sphere_3(Point_3(com[0], com[1], com[2]), 1));

  {
    SBL::IO::VMD_viewer viewer(out);
    viewer.set_color(color);
    viewer << std::make_pair("Canonized", std::make_pair(atoms.begin(), atoms.end()));
  }
}

int main(int argc, char *argv[])
{
  if(argc < 3)
    return -1;


  Covalent_structure_loader structure_loader;
  structure_loader.add_input_file_name(argv[1]);
  structure_loader.set_coarse_level(0);
  structure_loader.set_allow_incomplete_chains(true);
  structure_loader.load(true, std::cout);
  
  Conformations_loader conformation_loader;
  conformation_loader.set_loaded_hydrogen(true);
  conformation_loader.add_input_pdb_file_name(argv[2]);
  conformation_loader.load(true, std::cout);

  const Covalent_structure& S = structure_loader.get_covalent_structure(0);
  const Conformation& C = conformation_loader.get_geometric_model_ensemble()[0];

  int pos = atoi(argv[3]);
  Covalent_structure::Particle_rep p = atoi(argv[3]);
  
  Canonize_conformation op;
  Conformation T = op(S, C, p);

  std::ofstream conf_out("conformation.txt");
  for(typename Conformation::const_iterator it = C.begin(); it != C.end(); it++)
    conf_out << *it << std::endl;
  conf_out.close();

  std::cout << C.size()/3 << std::endl;
  for(Covalent_structure::Particles_iterator it = S.particles_begin();  it != S.particles_end(); it++)
    std::cout << S.get_graph()[*it].atom_name << "-" << S.get_graph()[*it].res_id << "-" << S.get_graph()[*it].chain_id << " (" << *it << ", " << S.get_particle_linearPosition(*it) << ") : " << S.get_x(C, *it) << " " << S.get_y(C, *it) << " " << S.get_z(C, *it) << " -> " << S.get_x(T, *it) << " " << S.get_y(T, *it) << " " << S.get_z(T, *it) << std::endl;
  
  //windows size.
  int n = 3;
  std::string color = "red";
  make_vmd_output(T, color);
  SBL::CSB::T_Particle_info_traits<Particle_info>::To_PDB to_pdb;
  std::ofstream out("canonized.pdb");
  to_pdb(S, T, out);
  out.close();

  std::cout << "Canonized segment of radius " << n << std::endl;
  Canonize_conformation::Canonized_segment segment = op(S, C, p, n, false);
  for(Canonize_conformation::Canonized_segment::const_iterator it = segment.begin(); it != segment.end(); it++)
    {
      std::cout << "Pos : " << p << ", " << it->first << std::endl;
      std::cout << "  " << it->second << std::endl;
    }

  std::ofstream out_va("virtual_atoms.vmd");
  std::vector<double> com = op.get_center_of_mass(T);

  std::cout << "Center of mass: " << com << std::endl;

  make_vmd_output_for_VA(segment, com, color, out_va);

  std::cout << "Printing virtual atoms" << std::endl;

  segment = op(S, C, p, n, true);

  for(Canonize_conformation::Canonized_segment::const_iterator it = segment.begin(); it != segment.end(); it++)
    {
      std::cout << "Pos : " << p << ", " << it->first << std::endl;
      std::cout << "  " << it->second << std::endl;
    }

  make_vmd_output_for_VA(segment, com, "red", out_va);
  out.close();
  return 0;
}
