//! \addExecutableToApplications{sbl-bif-loaded-labels-atomic.exe, List all binary interfaces in an input molecular complex induced by loaded labels from an input file, Space_filling_model_interface_finder}

#include "Space_filling_model_interface_finder_traits.hpp"
#include "Space_filling_model_interface_finder_manager.hpp"
#include <SBL/Models/Default_atom_traits.hpp>
#include <SBL/Models/Loaded_label_traits.hpp>

struct Get_chain_loaded_label_identifier
{

public:

  typedef Get_chain_loaded_label_identifier Self;

  //The result type should have a total ordering and concatenable with the operator +
  typedef std::string          result_type;

private:

  SBL::Models::Loaded_label_traits::Primitive_label_classifier m_classifier;
  
public:

  template <class ParticleHandle>
  inline result_type operator()(ParticleHandle p)const
  {
    std::ostringstream oss;
    std::pair<bool, SBL::Models::Loaded_label_traits::Label> pair = this->m_classifier(*p);
    if(!pair.first)
      return "";
    else
      return SBL::Models::Loaded_label_traits::to_string(pair.second);
  }

public:

  template <class ParticleHandle>
  inline bool is_null_identifier(ParticleHandle p)const
  {
    return (*this)(p).compare("") == 0;
  }  

};

typedef SBL::Models::Default_atom_with_epick_traits::Default_atoms_builder  ESBTL_particles_builder;
typedef T_Space_filling_model_interface_finder_traits<SBL::Models::Default_atom_with_epick_traits, 
						      ESBTL_particles_builder,
						      Get_chain_loaded_label_identifier> Space_filling_model_interface_finder_traits;
typedef T_Space_filling_model_interface_finder_manager
<Space_filling_model_interface_finder_traits>                                            Space_filling_model_interface_finder_manager;


int main(int argc, char *argv[])
{
  std::string specific_help = "This application is designed for the atomic level and loaded primitive labels.";
  Space_filling_model_interface_finder_manager app("sbl-bif-loaded-labels-label", specific_help);
  app.parse_command_line(argc, argv);
  if(app.get_partners_filename().compare("") == 0)
    {
      std::cerr << "Error: Partner's Labels Specification File not provided."<< std::endl;
      exit(EXIT_FAILURE);
    }

  SBL::Models::Loaded_label_traits::load_labels_from_file(app.get_partners_filename());
  app.run_application();

  return 0;
}

