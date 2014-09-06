#include "Conformational_clustering_density_functions.hpp"
#include <SBL/CADS/ANN_metric_space_proximity_tree.hpp>
#include <SBL/CADS/ANN_meta.hpp>
#include <SBL/Models/BLN_conformation.hpp>
#include <SBL/Models/Elevated_sample.hpp>
#include <SBL/CADS/Elevated_graph_traits.hpp>
#include "Energy_landscape_sample.hpp"
#include <SBL/Models/Points_d_file_loader.hpp>
#include <SBL/GT/Morse_theory_based_watershed_transform.hpp>

#include <SBL/Modules/Module_manager_base.hpp>
#include <SBL/Modules/Nearest_neighbors_graph_builder_module.hpp>
#include <SBL/Modules/Morse_theory_based_watershed_transform_module.hpp>
#include "NNG_quencher_module.hpp"
#include <CGAL/Cartesian_d.h>
#include <SBL/CSB/Least_RMSD_cartesian.hpp>
#include <boost/iterator/counting_iterator.hpp>
#include <boost/iterator/transform_iterator.hpp>
#include <SBL/CSB/Transition_graph_traits_with_edge_transitions.hpp>

struct Traits
{ 
  typedef double                                       NT;

  typedef CGAL::Cartesian_d<NT>                        Kernel_d;

  typedef SBL::Models::T_Sample_as_point_d<NT>       Sample;
  typedef SBL::Models::T_Elevated_sample<Sample>       EL_sample;
  // typedef T_BLN_conformation<Kernel_d>                 Sample;

  // typedef T_EL_sample<Sample>                          EL_sample;

  typedef Sample*                                      Sample_rep;

  typedef EL_sample*                                   EL_sample_rep;

  typedef SBL::CSB::T_Transition_graph_traits_with_edge_transitions<EL_sample_rep, double, boost::listS> Transition_graph_traits;
  typedef Transition_graph_traits::Graph                                                        Transition_graph;


  typedef boost::property<boost::edge_weight_t, Sample::Kernel::FT>                                                       Edge_property;

  typedef boost::adjacency_list<boost::vecS, boost::vecS, boost::undirectedS, EL_sample_rep, Edge_property>                                                                                  Nearest_neighbors_graph;

  typedef boost::graph_traits<Nearest_neighbors_graph>::vertex_descriptor           Nearest_neighbors_graph_vertex;

  struct Nearest_neighbors_distance
  {
    typedef NT                          FT;
    typedef EL_sample_rep               Point;
    typedef SBL::CSB::T_Least_RMSD_cartesian_with_chirality<EL_sample> lRMSD;
    //    typedef SBL::CSB::T_Least_RMSD_cartesian<EL_sample>          lRMSD;
    inline FT operator()(const Point& p, const Point& q)const
    {    
      return lRMSD()(SBL::Models::get_sample(p), SBL::Models::get_sample(q));
    }

  };

  template <class DistanceType>
  struct Nearest_neighbors_query : public SBL::CADS::T_ANN_meta<SBL::CADS::T_ANN_metric_space_proximity_tree<DistanceType> >
  {
    inline Nearest_neighbors_query(DistanceType& dist) : SBL::CADS::T_ANN_meta<SBL::CADS::T_ANN_metric_space_proximity_tree<DistanceType> >(dist){}
  };

  struct Elevated_graph_traits
  {
    typedef Nearest_neighbors_graph Graph;

    struct Get_energy
    {
      typedef double FT;
      inline const FT& operator()(const EL_sample_rep& sample)const
      {
	return SBL::Models::get_sample(sample).get_height();
      }
    };//end struct Get_energy

    typedef SBL::CADS::T_Elevated_graph_function<Get_energy>                     Elevated_graph_function;
  };

};//end Traits

// Loadind the data used by the module
//i===============================================================================

typedef SBL::Models::T_Points_d_file_loader<Traits::EL_sample> File_loader;

// The module input and the module itself
//i===============================================================================
class NNG_builder_input : public SBL::Modules::Module_input
{
  File_loader* file_loader_ptr;
  struct Iterator_to_pointer
  {typedef Traits::EL_sample_rep result_type;
    template <class Iterator> inline Traits::EL_sample_rep operator()(Iterator it)const{return &*it;}};

public:

  //Second define the constructor that will initialize these data
  //structures,
  NNG_builder_input(File_loader& file_loader)
    : file_loader_ptr(&file_loader)
  {}

  boost::transform_iterator<Iterator_to_pointer, boost::counting_iterator<std::vector<Traits::EL_sample>::iterator> > 
  points_begin()
  {return boost::make_transform_iterator(boost::make_counting_iterator(file_loader_ptr->get_data().begin()), 
					 Iterator_to_pointer());}
  
  boost::transform_iterator<Iterator_to_pointer, boost::counting_iterator<std::vector<Traits::EL_sample>::iterator> > 
  points_end()
  {return boost::make_transform_iterator(boost::make_counting_iterator(file_loader_ptr->get_data().end()), 
					 Iterator_to_pointer());}
    
};

struct NNG_quencher_input : public SBL::Modules::Module_input
{
  SBL::Modules::T_Nearest_neighbors_graph_builder_module<NNG_builder_input, Traits>* nng_ptr;
  File_loader* file_loader_ptr;
  Traits::Nearest_neighbors_graph G;
  inline NNG_quencher_input(SBL::Modules::T_Nearest_neighbors_graph_builder_module<NNG_builder_input, Traits>& nng, File_loader& file_loader)
    : nng_ptr(&nng), file_loader_ptr(&file_loader)
  {}
  
  inline Traits::Nearest_neighbors_graph& get_nearest_neighbors_graph()
  { 
    if(file_loader_ptr->get_number_of_data() == 0)
      return G;
    else
      return nng_ptr->get_nearest_neighbors_graph();
  }
};


struct Watershed_input : public SBL::Modules::Module_input
{
  
   SBL::Modules::T_Nearest_neighbors_graph_builder_module<NNG_builder_input, Traits>* nng_ptr;
  inline Watershed_input(SBL::Modules::T_Nearest_neighbors_graph_builder_module<NNG_builder_input, Traits>& nng)
    : nng_ptr(&nng)
  {}
  inline Traits::Nearest_neighbors_graph& get_graph()
  {return nng_ptr->get_nearest_neighbors_graph();}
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
  File_loader file_loader;

  SBL::Modules::T_Nearest_neighbors_graph_builder_module<NNG_builder_input, Traits> build_nng;
  T_NNG_quencher_module<NNG_quencher_input, Traits>  quencher;
  SBL::Modules::T_Morse_theory_based_watershed_transform_module<Watershed_input, Traits, false>   watershed;

  // Initialize the manager by initializing the input of the MST for NNG _module class
  My_manager() : Base("experimental-tg-builder")
  {
    //add the file loader to the manager
    Base::register_loader(file_loader);

    Base::register_module(build_nng, NNG_builder_input(file_loader), "Building the Nearest Neighbor Graph of the Conformation Ensemble...", true);
    Base::register_module(quencher, NNG_quencher_input(build_nng, file_loader), "Quenching vertices of NNG and inserting them...", true);
    Base::register_module(watershed, Watershed_input(build_nng), "Making the transition graph from watershed transform...", true);
  }

  void dump_transition_graph(const std::string& filename, const Traits::Transition_graph& G){

  std::ofstream out(filename.c_str());
  boost::archive::xml_oarchive* archive = new boost::archive::xml_oarchive(out);
  *archive << boost::serialization::make_nvp("transition_graph", G);
  delete archive;
  out.close();

}
  void save_transition_graph(void){
    Traits::Transition_graph G;
    std::vector<Traits::Nearest_neighbors_graph_vertex> mins;
    watershed.get_watershed_transform_for_minima().get_minima(std::back_inserter(mins));
    std::map<Traits::Nearest_neighbors_graph_vertex, Traits::Transition_graph_traits::Minimum> minima_map;
    std::vector<Traits::Nearest_neighbors_graph_vertex> vertices_to_minima(boost::num_vertices(build_nng.get_nearest_neighbors_graph()));
    for (unsigned i = 0 ; i < mins.size(); i++){

      Traits::Transition_graph_traits::Minimum m = Traits::Transition_graph_traits::add_minimum( build_nng.get_nearest_neighbors_graph()[ mins[i] ],G);

      minima_map.insert(std::make_pair(mins[i],m));
      
      std::vector<Traits::Nearest_neighbors_graph_vertex> basin;
      watershed.get_watershed_transform_for_minima().get_basin_of(mins[i], std::back_inserter(basin));
      double weight = (double)basin.size() / (double)boost::num_vertices(build_nng.get_nearest_neighbors_graph());
      Traits::Transition_graph_traits::set_weight(G, m, weight);

      for(unsigned j = 0; j < basin.size(); j++)
	vertices_to_minima[basin[j] ] = mins[i];
      
    }
    std::vector<boost::tuple<Traits::Nearest_neighbors_graph_vertex, 
			     Traits::Nearest_neighbors_graph_vertex,
			     Traits::Nearest_neighbors_graph_vertex> > paths;
    watershed.get_watershed_transform_for_minima().get_paths(std::back_inserter(paths));

    //Warning: there are duplicated paths. Since they are sorted by
    //increasing value of saddles , we just check that the path
    //already exist.
    for (unsigned j = 0 ; j < paths.size(); j++)
      {
	bool already_added = false;
	for(Traits::Transition_graph_traits::Incident_transition_states_iterator it = Traits::Transition_graph_traits::transition_states(minima_map[vertices_to_minima[paths[j].get<0>()] ], G).first;
	    it != Traits::Transition_graph_traits::transition_states(minima_map[vertices_to_minima[paths[j].get<0>()] ], G).second && !already_added; it++)
	  if(Traits::Transition_graph_traits::minima(*it, G).first == minima_map[vertices_to_minima[paths[j].get<2>()]] || Traits::Transition_graph_traits::minima(*it, G).second == minima_map[vertices_to_minima[paths[j].get<2>()]])
	    already_added = true;

	if(!already_added)
	  Traits::Transition_graph_traits::add_transition_state(minima_map[ vertices_to_minima[paths[j].get<0>()] ], minima_map[ vertices_to_minima[paths[j].get<2>()] ],build_nng.get_nearest_neighbors_graph()[ paths[j].get<1>() ], G);
	
      }

    dump_transition_graph(Base::get_output_prefix() + "_transition_graph.xml", G);
    
  }

};//end My_manager


// Main
//i===============================================================================
int main(int argc, char *argv[])
{

  My_manager manager;
  manager.parse_command_line(argc, argv);
  manager.run_application();
  manager.save_transition_graph();
  return 0;
}
