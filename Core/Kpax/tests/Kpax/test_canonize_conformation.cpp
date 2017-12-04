#include <iostream>
#include <fstream>

#include <SBL/CSB/Particle_info_for_proteins.hpp>
#include <SBL/CSB/Molecular_covalent_structure.hpp>
#include <SBL/Models/Conformation_traits_vector.hpp>
#include <SBL/CSB/Canonize_conformation.hpp>
#include <SBL/Models/Conformations_file_loader.hpp>
#include <SBL/IO/Molecular_covalent_structure_loader_from_PDB.hpp>
#include <SBL/IO/VMD_viewer.hpp>
#include <SBL/IO/Sphere_3_molecular_view.hpp>
#include <CGAL/Cartesian.h>

// //to add to molecular geometry loaders
// template <class Conformation, class CovalentStructure>
// class T_Conformation_to_PDB
// {
// public:

//   typedef CovalentStructure::Particle_rep Particle_rep;
  
//   inline std::string operator()(const Conformation& C, const CovalentStructure& S, Particle_rep p)const
//   {
//     std::string pdb_line = "";

//     return pdb_line;
//   }

// };//end class T_Conformation_to_PDB

typedef std::vector<double> Conformation;
typedef SBL::CSB::T_Particle_info_for_proteins<> Particle_info;
typedef SBL::CSB::T_Molecular_covalent_structure<Particle_info> Covalent_structure;
typedef SBL::CSB::T_Canonize_conformation<Covalent_structure, Conformation> Canonize_conformation;

typedef SBL::Models::T_Conformations_file_loader<Conformation> Conformations_loader;
typedef SBL::CSB::T_Molecular_covalent_structure_builder_for_proteins<Covalent_structure>                       Covalent_structure_builder;
typedef SBL::IO::T_Molecular_covalent_structure_loader_from_PDB<Covalent_structure, Covalent_structure_builder> Covalent_structure_loader;

typedef CGAL::Cartesian<double>::Sphere_3 Sphere_3;
typedef CGAL::Cartesian<double>::Point_3 Point_3;

void make_vmd_output(const Conformation& C)
{
std::vector<Sphere_3> atoms(C.size()/3);
for(std::size_t i = 0; i < atoms.size(); i++)
  atoms[i] = Sphere_3(Point_3(C[3*i], C[3*i+1], C[3*i+2]), 1);

 std::ofstream out("canonized.vmd");
 {
   SBL::IO::VMD_viewer viewer(out);
   viewer << std::make_pair("Canonized", std::make_pair(atoms.begin(), atoms.end()));
   viewer << "mol modcolor 0 top \"Name\"\n";
 }
 out.close();
}

int main(int argc, char *argv[])
{
  if(argc < 3)
    return -1;


  Covalent_structure_loader structure_loader;
  structure_loader.add_input_file_name(argv[1]);
  structure_loader.set_coarse_level(0);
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
  
  std::cout << C.size()/3 << std::endl;
  for(std::size_t i = 0; i < C.size()/3; i++)
    std::cout << " " << C[3*i] << " " << C[3*i+1] << " " << C[3*i+2] << std::endl;
  std::cout << T.size()/3 << std::endl;
  for(std::size_t i = 0; i < T.size()/3; i++)
    std::cout << " " << T[3*i] << " " << T[3*i+1] << " " << T[3*i+2] << std::endl;
  make_vmd_output(T);

  //windows size.
  int n = 2;
  Canonize_conformation::Canonized_segment segment = op(S, C, p, n);
  std::cout << "Canonized segment of radius 2" << std::endl;
  for(Canonize_conformation::Canonized_segment::const_iterator it = segment.begin(); it != segment.end(); it++)
    {
      std::cout << "Pos : " << it->first << std::endl;
      std::cout << "  " << it->second << std::endl;
    }
  
  return 0;
}
