#include <SBL/Modules/Module_manager_base.hpp>
#include "MST_for_NNG_module.hpp"
#include <SBL/CADS/ANN_metric_space_proximity_tree.hpp>
#include <SBL/CADS/ANN_meta.hpp>
#include <SBL/Models/Points_d_file_loader.hpp>
#include <SBL/Modules/Nearest_neighbors_graph_builder_module.hpp>
//#include <SBL/Modules/Morse_theory_based_watershed_transform_module.hpp>
//#include "NNG_builder_module.hpp"

struct Traits
{

  typedef CGAL::Cartesian_d<double>::Point_d Conformation;

  typedef boost::property<boost::edge_weight_t, double>                                                      Edge_property;

  typedef boost::adjacency_list<boost::vecS, boost::vecS, boost::undirectedS, Conformation, Edge_property>   Graph;

  typedef Graph                                                                                              Nearest_neighbors_graph;

  struct Nearest_neighbors_distance
  {
    typedef double       FT;
    typedef Conformation Point;
    inline FT operator()(const Conformation& p, const Conformation& q)const
    {
      return CGAL::to_double((p - q).squared_length());
    }

  };

  template <class DistanceType>
  struct Nearest_neighbors_query : public SBL::CADS::T_ANN_meta<SBL::CADS::T_ANN_metric_space_proximity_tree<DistanceType> >
  {
    inline Nearest_neighbors_query(DistanceType& dist) : SBL::CADS::T_ANN_meta<SBL::CADS::T_ANN_metric_space_proximity_tree<DistanceType> >(dist){}
  };

};

namespace boost { namespace serialization {
    template <class Archive>
    void serialize(Archive& ar, Traits::Conformation& conf, boost::serialization::version_type flags)
    {
      std::list<double> coords(conf.cartesian_begin(), conf.cartesian_end());
      ar & boost::serialization::make_nvp("coordinates", coords);
      conf = Traits::Conformation(coords.size(), coords.begin(), coords.end());
    }
  }}

// Loadind the data used by the module
//i===============================================================================

typedef SBL::Models::T_Points_d_file_loader<Traits::Conformation> Conformations_file_loader;

// template<class Conformation>
// struct Conformations_file_loader : public SBL::Modules::Loader_base
// {
//   typedef SBL::Modules::Loader_base Base;  // First, define required types
//   std::string       m_file_name;                       // Name of the file to load
//   std::list<Conformation> m_conformational_ensemble;

//   Numbers_file_loader(void) : Base("Numbers Loader Options"), m_file_name("")  {
//     Base::get_options()->add_options()
//       ("points-file,f", boost::program_options::value<std::string>(&this->m_file_name), 
//        "Input file containing the conformations");
//   }

//   //Reimplement the load method of the base class
//   bool load(bool verbose, std::ostream& out){
//     std::ifstream in(this->m_file_name.c_str());
//     std::copy(std::istream_iterator<Conformation>(in), std::istream_iterator<Conformation>(), 
// 	      std::back_inserter(this->m_conformational_ensemble));
//     in.close();
//     return true;
//   }

//   const std::vector<unsigned>& get_conformational_ensemble(void)const { return this->m_conformational_ensemble;  }

// };


// The module input and the module itself
//i===============================================================================
class NNG_builder_module : public SBL::Modules::T_Nearest_neighbors_graph_builder_module<Traits>
{
public:

  // Input for this module
  class Module_input : public SBL::Modules::T_Nearest_neighbors_graph_builder_module<Traits>::Module_input
  {
    typedef typename SBL::Modules::T_Nearest_neighbors_graph_builder_module<Traits>::Module_input Base;
    Conformations_file_loader* file_loader_ptr;
  public:

    //Second define the constructor that will initialize these data
    //structures,
    Module_input(Conformations_file_loader& file_loader)
      : Base(), file_loader_ptr(&file_loader)
    {}
    
    void build(void){
      if(this->file_loader_ptr->get_number_of_data() > 0)
	std::copy(this->file_loader_ptr->get_data().begin(), this->file_loader_ptr->get_data().end(),
		  std::back_inserter(Base::points));
    }
  };
};


// The module input and the module itself
//i===============================================================================
class MST_for_NNG_module : public T_MST_for_NNG_module<Traits>
{
public:

  // Input for this module
  class Module_input : public T_MST_for_NNG_module<Traits>::Module_input
  {
    typedef T_MST_for_NNG_module<Traits>::Module_input Base;
    NNG_builder_module* nng_builder_module_ptr;
  public:

    //Second define the constructor that will initialize these data
    //structures,
    Module_input(NNG_builder_module& nng_builder_module)
      : Base(), nng_builder_module_ptr(&nng_builder_module)
    {

    }

    void build(void){
      Base::G = &this->nng_builder_module_ptr->get_nearest_neighbors_graph();
    }
  };
};

// The manager
//i===============================================================================
// First, define the manager of this application, which uses a file
// loader for conformations in a file
class My_manager : public SBL::Modules::Module_manager_base
{

public:

  typedef SBL::Modules::Module_manager_base Base;

  // The file loader used for loading integers
  Conformations_file_loader conformational_ensemble_loader;

  NNG_builder_module         build_nng;
  // The Factorial_module itself
  MST_for_NNG_module    compute_mst;

  // Initialize the manager by initializing the input of the MST for NNG _module class
  My_manager()   
  {
    //add the file loader to the manager
    Base::register_loader(conformational_ensemble_loader);

    Base::register_module(build_nng, conformational_ensemble_loader, "Building the nng...", false);
    Base::register_module(compute_mst, MST_for_NNG_module::Module_input(build_nng), "Computing the minimum spanning tree of the nng...", false);
    //    Base::register_module(watershed-transform, MST_for_NNG_module::Module_input(build_nng), "Computing the minimum spanning tree of the nng...", false);


    
  }
};//end My_manager


// Main
//i===============================================================================
int main(int argc, char *argv[])
{

  My_manager manager;
  manager.parse_command_line(argc, argv);
  manager.run_application();
  return 0;
}
