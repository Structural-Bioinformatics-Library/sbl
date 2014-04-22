//! \addExecutableToApplications{sbl-ballcovor-pdb-U.exe, Coarse grain model of a molecule from an input PDB file (Uniform version), Space_filling_model_coarse_graining}

#include <SBL/Models/Default_atom_traits.hpp>
#include <SBL/CSB/Alpha_complex_of_molecular_model.hpp>

#include <SBL/Models/PDB_file_loader.hpp>

#include <SBL/GT/IO/Weighted_alpha_complex_3_serialized.hpp>

#include "Space_filling_model_coarse_graining_traits.hpp"
#include "Space_filling_model_coarse_graining_manager.hpp"

//Alpha complex definition
typedef SBL::Models::Default_atom_with_epick_traits      Particle_traits;
typedef SBL::CSB::T_Alpha_complex_of_molecular_model
<Particle_traits>                                        Alpha_complex;

//File loader definition
typedef Particle_traits::Atom                            Particle_ESBTL;
typedef Particle_traits::Molecular_system                Molecular_system;
typedef SBL::Models::T_PDB_file_loader<Molecular_system> File_loader_base;

struct File_loader : public File_loader_base
{

  //Attributes

private:

  std::vector<std::pair<std::string, std::vector<Particle_ESBTL> > > m_divided_systems;

  //Accessors

public:

  inline unsigned get_number_of_systems(void)const
  {
    return this->m_divided_systems.size();
  }

  inline const std::string& get_ith_name(unsigned i)const
  {
    return this->m_divided_systems[i].first;
  }

  inline const std::vector<Particle_ESBTL>& get_ith_data(unsigned i)const
  {
    return this->m_divided_systems[i].second;
  }

  inline std::vector<Particle_ESBTL>& get_ith_data(unsigned i)
  {
    return this->m_divided_systems[i].second;
  }

  inline bool build(void)
  {
    bool b = File_loader_base::build();

    for(unsigned i = 0; i < File_loader_base::get_data().size(); i++)
      {
	std::ostringstream oss;
	oss << i;
	this->m_divided_systems.push_back(std::make_pair(oss.str(), std::vector<Particle_ESBTL>()));
	for(Molecular_system::Model::Atoms_iterator
	      it = File_loader_base::get_data()[i].get_or_create_model
	      (File_loader_base::get_model_number()).atoms_begin(); 
	    it != File_loader_base::get_data()[i].get_or_create_model
	      (File_loader_base::get_model_number()).atoms_end(); it++)
	  this->m_divided_systems.back().second.push_back(*it);
      }
      
    return b;
  }


};

//Vertex serialization definition
typedef SBL::GT::T_Weighted_alpha_complex_3_serialized_vertex<Alpha_complex> Serialized_vertex_base;
typedef SBL::GT::T_Triangulation_3_serialized_vertex_with_base
<Alpha_complex, Particle_traits::Particle_base, Serialized_vertex_base>      Serialized_vertex;

typedef T_Space_filling_model_coarse_graining_traits<Alpha_complex, File_loader, Serialized_vertex>  Space_filling_model_coarse_graining_traits;

typedef T_Space_filling_model_coarse_graining_manager<Space_filling_model_coarse_graining_traits>    Space_filling_model_coarse_graining_manager;

int main(int argc, char *argv[])
{
  std::string specific_help = "";
  Space_filling_model_coarse_graining_manager app("sbl-ballcovor-pdb-U", specific_help);
  app.parse_command_line(argc, argv);
  app.run_application();

  return 0;
}
