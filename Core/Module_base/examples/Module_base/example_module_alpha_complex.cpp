#include <SBL/Models/Default_atom_traits.hpp>
#include <SBL/Models/PDB_file_loader.hpp>

#include <SBL/Modules/Alpha_complex_of_molecular_model_module.hpp>
#include <SBL/Modules/Module_automaton.hpp>

//Traits class defining types about atoms
typedef SBL::Models::Default_atom_with_epick_traits Particle_traits;

//Representation of a molecular system in ESBTL
typedef Particle_traits::Molecular_system           Molecular_system;
  
//File loader for PDB files
typedef SBL::Models::T_PDB_file_loader<Molecular_system> PDB_file_loader;

// First, we declare the types used in the Traits class of the module
//Traits class used as parameter of all modules
struct Traits
{
  //Input of Alpha_complex_of_molecular_model module
  typedef std::vector<Particle_traits::Atom>                   Particles_container;

  //Output of Alpha_complex_of_molecular_model module
  typedef SBL::CSB::T_Alpha_complex_of_molecular_model<Particle_traits> Alpha_complex;

};//end struct Traits

typedef SBL::Modules::T_Alpha_complex_of_molecular_model_module<Traits> Alpha_complex_module;

void load_particles(SBL::Modules::Loader_base& loader, SBL::Modules::Module_base& module)
{
  ((Alpha_complex_module&)module).get_triangulation().set_added_radius(((PDB_file_loader&)loader).get_radius_of_water_probe());
  std::copy(((PDB_file_loader&)loader).get_data().get_model(((PDB_file_loader&)loader).get_model_number()).atoms_begin(),
	    ((PDB_file_loader&)loader).get_data().get_model(((PDB_file_loader&)loader).get_model_number()).atoms_end(),
	    std::back_inserter(((Alpha_complex_module&)module).get_particles()));  
}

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

  void print_number_of_alpha_carbons(void)
  {

    int n = 0;
    //    for(Traits::Alpha_complex::Finite_vertices_iterator it = alpha_complex_module.get_alpha_complex().finite_vertices_begin(); 
    //	it != alpha_complex_module.get_alpha_complex().finite_vertices_end(); it++)
    //      if(it->atom_name().compare("CA") == 0)
    //	n++;
    std::cout << "number of alpha carbons: " << n << std::endl;
  }

};//end struct Manager


// Four, we assemble the application
int main(int argc, char *argv[])
{
  Manager app;
  Manager::Vertex u = app.register_loader<PDB_file_loader>();
  app.set_step_name(u, "PDB File Loader");
  Manager::Vertex v = app.register_module<Alpha_complex_module>();
  app.set_step_name(v, "Alpha Complex");
  Manager::Edge e = app.join_loader_to_module(u, v, &load_particles);
  app.set_edge_name(e, "particles and water probe radius");
  app.set_end_module(v);

  //Parses the command line options and set the values of attributes of file loaders and modules.
  app.parse_command_line(argc, argv);
  //Runs the modules sequentially, make the stats and report.
  app.run_application();
  app.print_number_of_alpha_carbons();

  return 0;
}
