//! \addExecutableToApplications{sbl-ballcovor-pdb-A.exe, Coarse grain model of a molecule from an input PDB file (Amino Acids version), Space_filling_model_coarse_graining}

#include <SBL/Models/Default_atom_traits.hpp>

#include "Space_filling_model_coarse_graining_traits_for_PDB.hpp"
#include "Space_filling_model_coarse_graining_manager.hpp"

typedef SBL::Models::Default_atom_with_epick_traits    Particle_traits;
typedef Particle_traits::Molecular_system              Molecular_system;
typedef Particle_traits::Atom                          Particle_ESBTL;

template <class FileLoaderBase>
struct T_File_loader : public FileLoaderBase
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
    bool b = FileLoaderBase::build();

    for(unsigned i = 0; i < FileLoaderBase::get_data().size(); i++)
      for(typename Molecular_system::Model::Residues_iterator 
	    it = FileLoaderBase::get_data()[i].get_or_create_model
	    (FileLoaderBase::get_model_number()).residues_begin();
	  it != FileLoaderBase::get_data()[i].get_or_create_model
	    (FileLoaderBase::get_model_number()).residues_end(); it++)
	{
	  std::ostringstream oss;
	  oss << it->residue_name() << it->residue_sequence_number();
	  this->m_divided_systems.push_back(std::make_pair(oss.str(), std::vector<Particle_ESBTL>()));
	  for(typename Molecular_system::Residue::Atoms_iterator
		jt = it->atoms_begin(); jt != it->atoms_end(); jt++)
	    this->m_divided_systems.back().second.push_back(*jt);
	}
      
    return b;
  }

  inline void statistics(std::ostream& out)
  {
    FileLoaderBase::statistics(out);
    out << "Number of models to be approximated: " << this->get_number_of_systems() << std::endl;
    for(unsigned i = 0; i < this->get_number_of_systems(); i++)
      out << this->get_ith_name(i)
	  << ": " << this->get_ith_data(i).size() << " particles." << std::endl;
  }

};

typedef T_Space_filling_model_coarse_graining_traits_for_PDB<Particle_traits, T_File_loader>      Space_filling_model_coarse_graining_traits;

typedef T_Space_filling_model_coarse_graining_manager<Space_filling_model_coarse_graining_traits>                 Space_filling_model_coarse_graining_manager;

int main(int argc, char *argv[])
{
  std::string specific_help = "";
  Space_filling_model_coarse_graining_manager app("sbl-ballcovor-pdb-A", specific_help);
  app.parse_command_line(argc, argv);
  app.run_application();

  return 0;
}
