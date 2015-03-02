//! \sbl_add_executable_to_Applications{sbl-ballcovor-pdb-C.exe, Coarse grain model of a molecule from an input PDB file (Constrained version), Space_filling_model_coarse_graining}

#include <SBL/Models/Default_annotated_atom_traits.hpp>
#include <SBL/CSB/Alpha_complex_of_molecular_model.hpp>

#include <SBL/Models/PDB_file_loader.hpp>
#include <SBL/Models/Particle_annotator_collector.hpp>
#include <SBL/Models/Radius_annotator_for_particles_with_annotated_name.hpp>
#include <SBL/Models/Name_annotator_for_atoms.hpp>

#include "Space_filling_model_coarse_graining_traits.hpp"
#include "Space_filling_model_coarse_graining_workflow.hpp"

//Alpha complex definition
typedef SBL::Models::Default_annotated_atom_with_epick_traits      Particle_traits;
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

  static std::vector<std::string>                                    s_constrained_residues;

public:

  inline File_loader(void)
    : File_loader_base()
  {
  }

  inline boost::program_options::options_description add_options(void)const
  {
    boost::program_options::options_description options = File_loader_base::add_options();
    options.add_options()
      ("constrain-residues,C", 
       boost::program_options::value<std::vector<std::string> >(&File_loader::s_constrained_residues), 
       "List of residues to constrained (name or serial number)");
    return options;
  }

  //Accessors

public:

  inline unsigned get_number_of_data(void)const
  {
    return this->m_divided_systems.size();
  }
  
  using File_loader_base::get_name;

  inline const std::string& get_name(unsigned i)const
  {
    return this->m_divided_systems[i].first;
  }

  inline const std::vector<Particle_ESBTL>& get_data(unsigned i)const
  {
    return this->m_divided_systems[i].second;
  }

  inline std::vector<Particle_ESBTL>& get_data(unsigned i)
  {
    return this->m_divided_systems[i].second;
  }

  inline bool is_constrained_residue(const Molecular_system::Residue& residue)const
  {
    std::ostringstream oss_res; 
    oss_res << residue.residue_sequence_number();
    for(unsigned i = 0; i < File_loader::s_constrained_residues.size(); i++)
      if(residue.residue_name().compare(File_loader::s_constrained_residues[i]) == 0)	
	return true;
      else if(oss_res.str().compare(File_loader::s_constrained_residues[i]) == 0)
	return true;
    return false;
  }

  inline bool load(bool verbose, std::ostream& out)
  {
    bool b = File_loader_base::load(verbose, out);

    //unconstrained residues are here
    this->m_divided_systems.push_back(std::make_pair("Complementary", std::vector<Particle_ESBTL>()));

    for(Molecular_system::Model::Residues_iterator 
	  it = File_loader_base::get_data().get_or_create_model
	  (File_loader_base::get_model_number()).residues_begin();
	it != File_loader_base::get_data().get_or_create_model
	  (File_loader_base::get_model_number()).residues_end(); it++)
	{
	  if(this->is_constrained_residue(*it))
	    {
	      std::ostringstream oss;
	      oss << it->residue_name() << it->residue_sequence_number();
	      this->m_divided_systems.push_back(std::make_pair(oss.str(), std::vector<Particle_ESBTL>()));
	      for(Molecular_system::Residue::Atoms_iterator
		    jt = it->atoms_begin(); jt != it->atoms_end(); jt++)
		this->m_divided_systems.back().second.push_back(*jt);
	    }
	  else
	    for(Molecular_system::Residue::Atoms_iterator
		  jt = it->atoms_begin(); jt != it->atoms_end(); jt++)
	      this->m_divided_systems.front().second.push_back(*jt);
	}
    
    if(verbose)
      this->statistics(out);
    return b;
  }

  inline void statistics(std::ostream& out)
  {
    out << "Number of models to be approximated: " << this->get_number_of_data() << std::endl;
    for(unsigned i = 1; i < this->get_number_of_data(); i++)
      out << this->get_data(i).front().residue_name()
	  << this->get_data(i).front().residue_sequence_number() 
	  << ": " << this->get_data(i).size() << " particles." << std::endl;
    out << "Complementary: " << this->get_data(0).size() << " particles." << std::endl;
  }

};

std::vector<std::string> File_loader::s_constrained_residues;

typedef SBL::Models::T_Name_annotator_for_atoms<>                         Name_annotator;
typedef SBL::Models::T_Radius_annotator_for_particles_with_annotated_name
<Particle_traits::FT>                                                     Radius_annotator;
typedef SBL::Models::T_Particle_annotator_collector
<Name_annotator, Radius_annotator>                                        Annotations_loader;

//Set the input of the alpha-complex
struct Alpha_complex_input_builder
{
  template <class AlphaComplexModule>
  inline void operator()(File_loader& file_loader, unsigned i, AlphaComplexModule& module)
  {
    module.get_triangulation().clear();
    module.get_particles().clear();
    std::copy(file_loader.get_data(i).begin(), file_loader.get_data(i).end(),
	      std::back_inserter(module.get_particles()));
    module.get_triangulation().set_added_radius(file_loader.get_radius_of_water_probe());  
    module.set_module_instance_name(file_loader.get_name(i));
  }
};//end struct Alpha_complex_input_builder

typedef T_Space_filling_model_coarse_graining_traits<File_loader,
						     Annotations_loader,
						     Particle_traits::Particle_base,
						     Alpha_complex, Alpha_complex_input_builder>  Traits;
typedef T_Space_filling_model_coarse_graining_workflow<Traits, boost::archive::xml_oarchive>                   Workflow;

int main(int argc, char *argv[])
{
  std::string specific_help = "";
  Workflow workflow("sbl-ballcovor-pdb-C", specific_help, "loop over the constraints");
  workflow.start(argc, argv);

  return 0;
}
