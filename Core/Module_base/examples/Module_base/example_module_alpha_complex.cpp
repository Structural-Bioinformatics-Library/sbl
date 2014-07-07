#include <SBL/Models/Default_atom_traits.hpp>
#include <SBL/Models/AB_label_traits.hpp>
#include <SBL/Models/Water_label_traits.hpp>
#include <SBL/Models/Particle_with_system_label_traits.hpp>

#include <SBL/Models/PDB_file_loader.hpp>
#include <SBL/Models/Primitive_labels_loader.hpp>

#include <SBL/Modules/Alpha_complex_of_molecular_model_module.hpp>
#include <SBL/Modules/Molecular_structure_classifier_module.hpp>

#include <SBL/Modules/Module_automaton.hpp>

//Traits class defining types about atoms
typedef SBL::Models::Default_atom_with_epick_traits Particle_traits_base;

typedef SBL::Models::AB_label_traits Partner_label_traits;

typedef SBL::Models::T_Particle_with_system_label_traits
<Particle_traits_base, Partner_label_traits,
 SBL::Models::Water_label_traits>                   Particle_traits;

//Representation of a molecular system in ESBTL
typedef Particle_traits::Molecular_system           Molecular_system;
  
//File loader for PDB files
typedef SBL::Models::T_PDB_file_loader<Molecular_system> PDB_file_loader;

typedef SBL::Models::T_Primitive_labels_loader
<Partner_label_traits,
 SBL::Models::Water_label_traits>                        Labels_loader;

// First, we declare the types used in the Traits class of the module
//Traits class used as parameter of all modules
struct Traits
{
  //Input of Alpha_complex_of_molecular_model module
  typedef std::vector<Particle_traits::Atom>                   Particles_container;

  //Output of Alpha_complex_of_molecular_model module
  typedef SBL::CSB::T_Alpha_complex_of_molecular_model<Particle_traits> Alpha_complex;

  //Requirements of Molecular_structure_classifier module
  typedef SBL::CSB::T_Molecular_model_classifier_for_alpha_complex<Alpha_complex> Molecular_model_classifier;
  
  //Requirements of Molecular_structure_classifier module
  typedef SBL::CSB::T_Molecular_structure_classifier<Particle_traits> Molecular_structure_classifier;
  
};//end struct Traits

typedef SBL::Modules::T_Alpha_complex_of_molecular_model_module<Traits> Alpha_complex_module;

typedef SBL::Modules::T_Molecular_structure_classifier_module<Traits> Structure_classifier_module;

void load_particles(SBL::Modules::Loader_base& loader, SBL::Modules::Module_base& module)
{
  std::copy(((PDB_file_loader&)loader).get_data().get_model(((PDB_file_loader&)loader).get_model_number()).atoms_begin(),
	    ((PDB_file_loader&)loader).get_data().get_model(((PDB_file_loader&)loader).get_model_number()).atoms_end(),
	    std::back_inserter(((Alpha_complex_module&)module).get_particles()));  
}
void load_radius(SBL::Modules::Loader_base& loader, SBL::Modules::Module_base& module)
{
  ((Alpha_complex_module&)module).get_triangulation().set_added_radius(((PDB_file_loader&)loader).get_radius_of_water_probe());
}

void load_model(SBL::Modules::Module_base& module_in, SBL::Modules::Module_base& module_out)
{
  ((Structure_classifier_module&)module_out).get_molecular_model() = &((Alpha_complex_module&)module_in).get_alpha_complex();
}

void load_label_classifiers(SBL::Modules::Loader_base& loader, SBL::Modules::Module_base& module)
{
  ((Structure_classifier_module&)module).get_partner_classifier() = &((Labels_loader&)loader).get_partner_classifier();
  ((Structure_classifier_module&)module).get_mediator_classifier() = &((Labels_loader&)loader).get_mediator_classifier();
  ((Structure_classifier_module&)module).get_extra_classifier() = &((Labels_loader&)loader).get_extra_classifier();
}

struct Alpha_complex_partner_loop_joint : public SBL::Modules::Module_automaton::Module_loop_joint
{
  Traits::Molecular_structure_classifier::Partner_labels_forest::Root_labels_iterator m_it;
  Structure_classifier_module& m_module;
  Alpha_complex_partner_loop_joint(SBL::Modules::Module_base& module)
    : m_module((Structure_classifier_module&)module),
      m_it()
  {
  }
  
  //initialization of the loop
  void init(void)
  {
    this->m_it = this->m_module.get_classifier().get_partners_forest().root_labels_begin();
  }

  //condition for stopping the loop
  bool is_at_end(void)const
  {
    return this->m_it == this->m_module.get_classifier().get_partners_forest().root_labels_end();
  }

  //increment of the loop
  void next(void)
  {
    this->m_it++;
  }

  //what to update in the loop
  void update(SBL::Modules::Module_base& module)
  {
    ((Alpha_complex_module&)module).get_triangulation().set_added_radius(this->m_module.get_classifier().get_model_classifier().get_geometric_model().get_added_radius());
    std::list<Traits::Molecular_structure_classifier::Particle_handle> particles;
    this->m_module.get_classifier().get_particles(*this->m_it, std::back_inserter(particles));
    for(std::list<Traits::Molecular_structure_classifier::Particle_handle>::iterator it = particles.begin(); it != particles.end(); it++)
      {
	Traits::Alpha_complex::Vertex_handle v = ((Alpha_complex_module&)module).get_triangulation().insert(**it);
	v->set_partner_label((*it)->get_partner_label());
      }
  }

  //name identifying this step of the loop
  std::string get_name(void)const
  {
    return Partner_label_traits::to_string(*this->m_it);
  }
  
};//end struct Module_loop_joint
  
// Third, we create the manager for this application
//Manager of the application
struct Manager : public SBL::Modules::Module_automaton
{

public:

  //All managers should inherit from this base.
  typedef SBL::Modules::Module_automaton  Base;

public:

  //Initializes the manager by adding the file loader and the  module
  inline Manager(void): 
    Base("example_module_alpha_complex")
  {
  }


};//end struct Manager


// Four, we assemble the application
int main(int argc, char *argv[])
{
  Manager app;
  Manager::Vertex pdb_loader = app.register_loader<PDB_file_loader>();
  app.set_step_name(pdb_loader, "PDB File Loader");
  Manager::Vertex labels_loader = app.register_loader<Labels_loader>();
  app.set_step_name(labels_loader, "Labels Loader");
  Manager::Vertex acomplex = app.register_module<Alpha_complex_module>();
  app.set_step_name(acomplex, "Alpha Complex");
  Manager::Edge e = app.join_loader_to_module(pdb_loader, acomplex, &load_particles);
  app.set_edge_name(e, "particles");
  e = app.join_loader_to_module(pdb_loader, acomplex, &load_radius);
  app.set_edge_name(e, "water probe radius");

  Manager::Vertex sclassifier = app.register_module<Structure_classifier_module>();
  app.set_step_name(sclassifier, "Structure Classifier");
  e = app.join_loader_to_module(labels_loader, sclassifier, &load_label_classifiers);
  app.set_edge_name(e, "labels classifier");
  e = app.join_modules(acomplex, sclassifier, &load_model);
  app.set_edge_name(e, "molecular model");

  Manager::Vertex acomplexp = app.copy_module<Alpha_complex_module>(acomplex);
  app.set_step_name(acomplexp, "Alpha Complex of Partners");
  e = app.join_modules_in_loop<Alpha_complex_partner_loop_joint>(sclassifier, acomplexp);
  app.set_edge_name(e, "root partners");
  app.set_end_module(acomplexp);
  
  //Parses the command line options and set the values of attributes of file loaders and modules.
  app.parse_command_line(argc, argv);
  //Runs the modules sequentially, make the stats and report.
  app.run_application();
  
  return 0;
}
