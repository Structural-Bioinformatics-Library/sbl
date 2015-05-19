//! \sbl_add_program_to_Applications{sbl-ballcovor-pdb-A.exe, Coarse grain model of a molecule from an input PDB file (Amino Acids version), Space_filling_model_coarse_graining}

#include <SBL/Models/Atom_with_flat_info_and_annotations_traits.hpp>
#include <SBL/Models/PDB_file_loader.hpp>

#include "Space_filling_model_coarse_graining_traits.hpp"
#include "Space_filling_model_coarse_graining_workflow.hpp"

//Alpha complex definition
typedef SBL::Models::T_Atom_with_flat_info_and_annotations_traits<> Particle_traits;
typedef Particle_traits::Annotator_default                          Particle_annotator;
typedef Particle_traits::Atom                                       Particle_ESBTL;
typedef Particle_traits::Molecular_system                           Molecular_system;
typedef SBL::Models::T_PDB_file_loader<Molecular_system>            Molecular_geometry_loader_base;

struct Molecular_geometry_loader : public Molecular_geometry_loader_base
{

  //Attributes

private:

  std::vector<std::pair<std::string, std::vector<Particle_ESBTL> > > m_divided_systems;

  //Accessors

public:

  inline unsigned get_number_of_loaded_geometric_models(void)const
  {
    return this->m_divided_systems.size();
  }
  
  using Molecular_geometry_loader_base::get_name;

  inline const std::string& get_name(unsigned i)const
  {
    return this->m_divided_systems[i].first;
  }

  inline const std::vector<Particle_ESBTL>& get_geometric_model(unsigned i)const
  {
    return this->m_divided_systems[i].second;
  }

  inline std::vector<Particle_ESBTL>& get_geometric_model(unsigned i)
  {
    return this->m_divided_systems[i].second;
  }

  inline bool load(bool verbose, std::ostream& out)
  {
    bool b = Molecular_geometry_loader_base::load(verbose, out);

      for(Molecular_system::Model::Residues_iterator 
	    it = Molecular_geometry_loader_base::get_geometric_model().get_or_create_model
	    (Molecular_geometry_loader_base::get_model_number()).residues_begin();
	  it != Molecular_geometry_loader_base::get_geometric_model().get_or_create_model
	    (Molecular_geometry_loader_base::get_model_number()).residues_end(); it++)
	{
	  std::ostringstream oss;
	  oss << it->residue_name() << it->residue_sequence_number();
	  this->m_divided_systems.push_back(std::make_pair(oss.str(), std::vector<Particle_ESBTL>()));
	  for(Molecular_system::Residue::Atoms_iterator
		jt = it->atoms_begin(); jt != it->atoms_end(); jt++)
	    this->m_divided_systems.back().second.push_back(*jt);
	}
      
    if(verbose)
      this->statistics(out);
    return b;
  }

  inline void statistics(std::ostream& out)
  {
    out << "Number of models to be approximated: " << this->get_number_of_loaded_geometric_models() << std::endl;
    for(unsigned i = 0; i < this->get_number_of_loaded_geometric_models(); i++)
      out << this->get_name(i)
	  << ": " << this->get_geometric_model(i).size() << " particles." << std::endl;
  }

};

class Particles_builder
{
public:
  template <class OutputIterator>
  inline OutputIterator operator()(Molecular_geometry_loader& loader, unsigned i, std::string& molecule_name, OutputIterator out)const
  {
    molecule_name = loader.get_name(i);
    return std::copy(loader.get_geometric_model(i).begin(), loader.get_geometric_model(i).end(), out); 
  }
};

//Instantiation of the application
typedef T_Space_filling_model_coarse_graining_traits<Particle_traits, Molecular_geometry_loader, 
						     Particle_annotator,  Particles_builder>                 Traits;
typedef T_Space_filling_model_coarse_graining_workflow<Traits>                                               Workflow;

int main(int argc, char *argv[])
{
  std::string specific_help = "";
  Workflow workflow("sbl-ballcovor-pdb-A", specific_help, "loop over the residues");
  workflow.start(argc, argv);

  return 0;
}
