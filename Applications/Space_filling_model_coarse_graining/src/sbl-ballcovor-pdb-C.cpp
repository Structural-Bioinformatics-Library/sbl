//! \addExecutableToApplications{sbl-ballcovor-pdb-C.exe, Coarse grain model of a molecule from an input PDB file (Constrained version), Space_filling_model_coarse_graining}

#include <SBL/Models/Default_atom_traits.hpp>
#include <SBL/CSB/Alpha_complex_of_molecular_model.hpp>

#include <SBL/Models/PDB_file_loader.hpp>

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

  std::vector<std::string>                  m_constrained_residues;

public:

  inline File_loader(void)
    : File_loader_base()
  {
    this->get_options_description().add_options()
      ("constrain-residues,C", 
       boost::program_options::value<std::vector<std::string> >(&this->m_constrained_residues), 
       "List of residues to constrained (name or serial number)");
  }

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

  inline bool is_constrained_residue(const Molecular_system::Residue& residue)const
  {
    std::ostringstream oss_res; 
    oss_res << residue.residue_sequence_number();
    for(unsigned i = 0; i < this->m_constrained_residues.size(); i++)
      if(residue.residue_name().compare(this->m_constrained_residues[i]) == 0)	
	return true;
      else if(oss_res.str().compare(this->m_constrained_residues[i]) == 0)
	return true;
    return false;
  }

  inline bool build(void)
  {
    bool b = File_loader_base::build();

    //unconstrained residues are here
    this->m_divided_systems.push_back(std::make_pair("Complementary", std::vector<Particle_ESBTL>()));

    for(unsigned i = 0; i < File_loader_base::get_data().size(); i++)
      for(Molecular_system::Model::Residues_iterator 
	    it = File_loader_base::get_data()[i].get_or_create_model
	    (File_loader_base::get_model_number()).residues_begin();
	  it != File_loader_base::get_data()[i].get_or_create_model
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
      
    return b;
  }

  inline void statistics(std::ostream& out)
  {
    File_loader_base::statistics(out);
    out << "Number of models to be approximated: " << this->get_number_of_systems() << std::endl;
    for(unsigned i = 1; i < this->get_number_of_systems(); i++)
      out << this->get_ith_data(i).front().residue_name()
	  << this->get_ith_data(i).front().residue_sequence_number() 
	  << ": " << this->get_ith_data(i).size() << " particles." << std::endl;
    out << "Complementary: " << this->get_ith_data(0).size() << " particles." << std::endl;
  }

};

//Construct the triangulation for particles
struct Triangulation_builder
{

  void operator()(File_loader& file_loader, unsigned index, Alpha_complex::Triangulation& T)const
  { 
    SBL::Models::Default_atom_with_epick_traits::Default_atoms_builder particles_builder;
    std::vector<Particle_traits::Atom> particles_ESBTL;
    particles_builder(file_loader.get_data()[index].
		      get_or_create_model(file_loader.get_model_number()),
		      std::back_inserter(particles_ESBTL));
    for(unsigned i = 0; i < particles_ESBTL.size(); i++)
      T.insert(particles_ESBTL[i], file_loader.get_radius_of_water_probe());
  }
  
};//end struct Triangulation_builder

typedef T_Space_filling_model_coarse_graining_traits<Alpha_complex, File_loader, Triangulation_builder> Space_filling_model_coarse_graining_traits;
typedef T_Space_filling_model_coarse_graining_manager<Space_filling_model_coarse_graining_traits>       Space_filling_model_coarse_graining_manager;

int main(int argc, char *argv[])
{
  std::string specific_help = "";
  Space_filling_model_coarse_graining_manager app("sbl-ballcovor-pdb-C", specific_help);
  app.parse_command_line(argc, argv);
  app.run_application();

  return 0;
}
