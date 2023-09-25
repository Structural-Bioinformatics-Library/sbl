//! \sbl_add_program_to_Core{sbl-apurva.exe, Structural alignment based on a combinatorial / geometricx approach, Apurva}

#include <SBL/CSB/Apurva.h>

#include <SBL/Models/Atom_with_hierarchical_info_traits.hpp>

#include <SBL/IO/Molecular_system_loader.hpp>

typedef SBL::Models::T_Atom_with_hierarchical_info_traits<>               Particle_traits;

typedef SBL::IO::T_Molecular_system_loader<Particle_traits::Molecular_system> Molecular_system_loader;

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

    if(argc < 3) {return -1;}

  bool verbose = true;

  Molecular_system_loader loader;
  loader.set_loaded_file_paths({argv[1], argv[2]});
  loader.load(verbose, std::cout);

  Residue_container p1(loader.get_molecular_systems()[0]->get_model(1).residues_begin(), loader.get_molecular_systems()[0]->get_model(1).residues_end());

  Residue_container p2(loader.get_molecular_systems()[1]->get_model(1).residues_begin(), loader.get_molecular_systems()[1]->get_model(1).residues_end());
 
  Apurva slave;
  std::vector< std::pair<unsigned, unsigned> > align;
  double score;

  return slave.work(p1, p2, align, score, verbose);
};
