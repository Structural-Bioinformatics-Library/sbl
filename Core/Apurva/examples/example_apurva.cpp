//! \sbl_add_program_to_Core{sbl-apurva.exe, Structural alignment based on a combinatorial / geometricx approach, Apurva}

#include <SBL/CSB/Apurva.h>
#include <SBL/Models/Atom_with_hierarchical_info_traits.hpp>
//#include <SBL/Models/PDB_file_loader.hpp>

typedef SBL::Models::T_Atom_with_hierarchical_info_traits<>               Particle_traits;

//typedef SBL::Models::T_PDB_file_loader<Particle_traits::Molecular_system> Molecular_geometry_loader;

class Residue
{
private:
  double       m_x;
  double       m_y;
  double       m_z;

public:

  inline Residue(const Particle_traits::Molecular_system::Residue& res)
    : m_x(0),
      m_y(0),
      m_z(0)
  {
    for(Particle_traits::Molecular_system::Residue::Atoms_const_iterator it = res.atoms_begin(); it != res.atoms_end(); it++)
      if((*it).atom_name().compare("CA") == 0)
	{
	  this->m_x = (*it).x();
	  this->m_y = (*it).y();
	  this->m_z = (*it).z();
	  break;
	}
  }
  double x()const{return this->m_x;}
  double y()const{return this->m_y;}
  double z()const{return this->m_z;}
};

typedef std::vector<Residue>               Residue_container;
typedef T_Apurva<Residue_container>        Apurva;
  
int main(int argc, char** argv){

 //  if(argc < 3)
 //    return -1;
  
 //  bool verbose = true;
  
 //  //Loads a PDB file.
 //  Molecular_geometry_loader loader;
 //  loader.add_input_file_name(argv[1]);
 //  loader.add_input_file_name(argv[2]);
 //  loader.load(verbose, std::cout);

  
 // Residue_container p1(loader.get_geometric_model(1).residues_begin(),
 // 		      loader.get_geometric_model(1).residues_end());
 // Residue_container p2(loader.get_geometric_model(2).residues_begin(),
 // 		      loader.get_geometric_model(2).residues_end());
 
 //  Apurva slave;
 //  std::vector< std::pair<unsigned, unsigned> > align;
 //  double score;
  
 //  return slave.work(p1, p2, align, score, verbose);
  
  Apurva slave;
  return slave.work(argc, argv);
};
