#include <SBL/Models/Default_atom_traits.hpp>
#include <SBL/Models/PDB_file_loader.hpp>

#include <SBL/CADS/ANN_metric_space_proximity_tree.hpp>
#include <SBL/CADS/ANN_meta.hpp>
#include <SBL/Modules/Alpha_complex_of_molecular_model_module.hpp>
#include <SBL/Modules/Nearest_neighbors_graph_builder_module.hpp>
#include <SBL/Modules/Module_manager_base.hpp>

//Traits class defining types about atoms
typedef SBL::Models::Default_atom_with_epick_traits Particle_traits;

//Representation of a molecular system in ESBTL
typedef Particle_traits::Molecular_system           Molecular_system;
  
//File loader for PDB files
typedef SBL::Models::T_PDB_file_loader<Molecular_system> PDB_file_loader;

template <class Distance>
struct T_Nearest_neighbors_query : public SBL::CADS::T_ANN_meta<SBL::CADS::T_ANN_metric_space_proximity_tree<Distance> > 
{
  inline T_Nearest_neighbors_query(Distance& d) : SBL::CADS::T_ANN_meta<SBL::CADS::T_ANN_metric_space_proximity_tree<Distance> > (d){}
};

// First, we declare the types used in the Traits class of the module
//Traits class used as parameter of all modules
struct Traits
{
  //Output of Alpha_complex_of_molecular_model module
  typedef SBL::CSB::T_Alpha_complex_of_molecular_model<Particle_traits> Alpha_complex;

  typedef Particle_traits::Atom                                         Alpha_complex_point;

  typedef boost::adjacency_list<boost::vecS, boost::vecS, boost::undirectedS, Alpha_complex::Weighted_point, boost::property<boost::edge_weight_t, Alpha_complex::FT> > Nearest_neighbors_graph;

  struct Distance_base
  {

    typedef Alpha_complex::Weighted_point  Point;
    typedef Alpha_complex::FT              FT;

    inline FT operator()(const Point& p, const Point& q)const
    {
      return CGAL::squared_distance(p.point(), q.point());
    }

  };

};//end struct Traits


namespace boost{
  namespace serialization{
    template <class Archive>
    void serialize(Archive& ar, Traits::Alpha_complex::Weighted_point& wp, boost::serialization::version_type flags)
    {
    }
  }}


// Second, we define the input classes of the different modules
//Input of Alpha_complex_of_molecular_model module
class Alpha_complex_module : public SBL::Modules::T_Alpha_complex_of_molecular_model_module<Traits>
{
public:
  class Alpha_complex_input: public SBL::Modules::T_Alpha_complex_of_molecular_model_module<Traits>::Alpha_complex_input
  {
  public:
    typedef SBL::Modules::T_Alpha_complex_of_molecular_model_module<Traits>::Alpha_complex_input Base;
    //The input of the module is infered from the file loader
    PDB_file_loader*                             file_loader_ptr;
  
    Alpha_complex_input(PDB_file_loader& file_loader)
      : Base(), file_loader_ptr(&file_loader){}

    //Before running the module, the input is constructed: at this step, the file loader is assumed to be full of atoms.
    void build(void)
    {
      std::copy(this->file_loader_ptr->get_data().get_or_create_model(this->file_loader_ptr->get_model_number()).atoms_begin(),
		this->file_loader_ptr->get_data().get_or_create_model(this->file_loader_ptr->get_model_number()).atoms_end(),
		std::back_inserter(Base::particles));
      Base::triangulation.set_added_radius(this->file_loader_ptr->get_radius_of_water_probe());
    }
  };//end struct Alpha_complex_of_molecular_model_module_input
  typedef Alpha_complex_input Module_input;
};

class NNG_builder_module : public SBL::Modules::T_Nearest_neighbors_graph_builder_module<Traits, T_Nearest_neighbors_query>
{
public:
  class Module_input: public SBL::Modules::T_Nearest_neighbors_graph_builder_module<Traits, T_Nearest_neighbors_query>::Module_input
  {
  public:
    typedef SBL::Modules::T_Nearest_neighbors_graph_builder_module<Traits, T_Nearest_neighbors_query>::Module_input Base;
    //The input of the module is infered from the file loader
    Alpha_complex_module*                             alpha_complex_module_ptr;
  
    Module_input(Alpha_complex_module& alpha_complex_module)
      : Base(), alpha_complex_module_ptr(&alpha_complex_module){}

    //Before running the module, the input is constructed: at this step, the file loader is assumed to be full of atoms.
    void build(void)
    {
      for(Traits::Alpha_complex::Finite_vertices_iterator it = this->alpha_complex_module_ptr->get_alpha_complex().finite_vertices_begin();
	  it != this->alpha_complex_module_ptr->get_alpha_complex().finite_vertices_end(); it++)
	Base::points.push_back(it->point());
    }
  };//end struct Alpha_complex_of_molecular_model_module_input
};

// Third, we create the manager for this application
//Manager of the application
struct Manager : public SBL::Modules::Module_manager_base
{

public:

  //All managers should inherit from this base.
  typedef SBL::Modules::Module_manager_base  Base;

private:

  //Module for loading a file
  PDB_file_loader                         file_loader;

  //Module for building the alpha-complex
  Alpha_complex_module                alpha_complex_module;

  //Module for building the alpha-complex
  NNG_builder_module                nng_builder_module;

public:

  //Initializes the manager by adding the file loader and the  module
  inline Manager(void): 
    Base("example_module_alpha_complex")
  {
    Base::register_loader(file_loader);
    //Note that if only one argument is required for the construction
    //of Alpha_complex_module::Module_input, you can directly put this
    //argument.
    Base::register_module(alpha_complex_module, Alpha_complex_module::Alpha_complex_input(file_loader), "Building the alpha-complex");
    Base::register_module(nng_builder_module, alpha_complex_module, "Building the NNG", true);
  }

  void print_number_of_alpha_carbons(void)
  {

    int n = 0;
    for(Traits::Alpha_complex::Finite_vertices_iterator it = alpha_complex_module.get_alpha_complex().finite_vertices_begin(); 
	it != alpha_complex_module.get_alpha_complex().finite_vertices_end(); it++)
      if(it->atom_name().compare("CA") == 0)
	n++;
    std::cout << "number of alpha carbons: " << n << std::endl;
  }

};//end struct Manager


// Four, we assemble the application
int main(int argc, char *argv[])
{
  Manager app;
  //Parses the command line options and set the values of attributes of file loaders and modules.
  app.parse_command_line(argc, argv);
  //Runs the modules sequentially, make the stats and report.
  app.run_application();
  app.print_number_of_alpha_carbons();

  return 0;
}
