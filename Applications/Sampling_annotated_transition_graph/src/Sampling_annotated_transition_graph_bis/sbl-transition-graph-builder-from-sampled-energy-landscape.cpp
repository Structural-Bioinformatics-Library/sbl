#include "Conformational_clustering_density_functions.hpp"
#include <SBL/CADS/ANN_metric_space_proximity_tree.hpp>
#include <SBL/CADS/ANN_meta.hpp>
#include <SBL/Models/Elevated_sample.hpp>
#include <SBL/Models/Sample_manipulators.hpp>
#include <SBL/CADS/Elevated_graph_traits.hpp>
#include <SBL/Models/Conformations_file_loader.hpp>
#include "Numbers_file_loader.hpp"

#include <SBL/GT/Morse_theory_based_watershed_transform.hpp>

#include <SBL/Modules/Module_manager_base.hpp>
#include <SBL/Modules/Nearest_neighbors_graph_builder_module.hpp>
#include <SBL/Modules/Morse_theory_based_watershed_transform_module.hpp>
#include <CGAL/Cartesian_d.h>
#include <SBL/CSB/Least_RMSD_cartesian.hpp>
#include <boost/iterator/counting_iterator.hpp>
#include <boost/iterator/transform_iterator.hpp>
#include <SBL/CSB/Transition_graph_traits_with_edge_transitions.hpp>

struct Traits
{ 
  typedef double                                       NT;
  typedef CGAL::Cartesian_d<NT>                        Kernel_d;
  typedef SBL::Models::T_Sample_as_point_d<NT>         Sample;
  typedef SBL::Models::T_Elevated_sample<Sample>       EL_sample;
  typedef Sample*                                      Sample_rep;
  typedef EL_sample*                                   EL_sample_rep;

  typedef SBL::CSB::T_Transition_graph_traits_with_edge_transitions<EL_sample_rep, double, boost::listS> Transition_graph_traits;
  typedef Transition_graph_traits::Graph                                                                 Transition_graph;


  typedef boost::property<boost::edge_weight_t, Sample::Kernel::FT>                                      Edge_property;

  typedef boost::adjacency_list<boost::vecS, boost::vecS, boost::undirectedS, 
				EL_sample_rep, Edge_property>                                            Nearest_neighbors_graph;

  typedef boost::graph_traits<Nearest_neighbors_graph>::vertex_descriptor                                Nearest_neighbors_graph_vertex;

  struct Nearest_neighbors_distance
  {
    typedef NT                                                         FT;
    typedef EL_sample_rep                                              Point;
    typedef SBL::CSB::T_Least_RMSD_cartesian_with_chirality<EL_sample> lRMSD;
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

typedef SBL::Models::T_Conformations_file_loader<Traits::EL_sample> File_loader;
typedef SBL::Models::T_Numbers_file_loader<Traits::NT>              Energy_loader;

void operator>>(std::istream& in, std::pair<unsigned, unsigned>& p)
{
  in >> p.first;
  in >> p.second;
}
typedef SBL::Models::T_Numbers_file_loader<std::pair<unsigned, unsigned> >  Pair_indices_loader;

// The module input and the module itself
//i===============================================================================
class NNG_builder_input : public SBL::Modules::Module_input
{
  File_loader* file_loader_ptr;
  Energy_loader* energy_loader_ptr;
  bool init;
  struct Iterator_to_pointer
  {typedef Traits::EL_sample_rep result_type;
    template <class Iterator> inline Traits::EL_sample_rep operator()(Iterator it)const{return &*it;}};

public:

  //Second define the constructor that will initialize these data
  //structures,
  NNG_builder_input(File_loader& file_loader, Energy_loader& energy_loader)
    : file_loader_ptr(&file_loader), energy_loader_ptr(&energy_loader), init(false)
  {}

  void initialize()
  {
    for(unsigned i = 0; i < file_loader_ptr->get_data().size(); i++)
      SBL::Models::get_sample(file_loader_ptr->get_data()[i]).set_height(energy_loader_ptr->get_data()[i]);
      
    init = true;
  }

  boost::transform_iterator<Iterator_to_pointer, boost::counting_iterator<std::vector<Traits::EL_sample>::iterator> > 
  points_begin()
  {
    if(!init)
      this->initialize();
    return boost::make_transform_iterator(boost::make_counting_iterator(file_loader_ptr->get_data().begin()), 
					  Iterator_to_pointer());}
  
  boost::transform_iterator<Iterator_to_pointer, boost::counting_iterator<std::vector<Traits::EL_sample>::iterator> > 
  points_end()
  {
    if(!init)
      this->initialize();
    return boost::make_transform_iterator(boost::make_counting_iterator(file_loader_ptr->get_data().end()), 
					 Iterator_to_pointer());}
    
};

struct Watershed_input : public SBL::Modules::Module_input
{
  
   SBL::Modules::T_Nearest_neighbors_graph_builder_module<NNG_builder_input, Traits>* nng_ptr; 
  File_loader* file_loader_ptr;
  Energy_loader* energy_loader_ptr;
  Pair_indices_loader* sample_to_quench_loader_ptr;
  bool init;
  inline Watershed_input(SBL::Modules::T_Nearest_neighbors_graph_builder_module<NNG_builder_input, Traits>& nng,
			 File_loader& file_loader, Energy_loader& energy_loader, Pair_indices_loader& sample_to_quench_loader)
    : nng_ptr(&nng), file_loader_ptr(&file_loader), energy_loader_ptr(&energy_loader), sample_to_quench_loader_ptr(&sample_to_quench_loader), init(false)
  {}
  inline void initialize()
  {
    if(!sample_to_quench_loader_ptr->get_data().empty() &&
       (file_loader_ptr->get_number_of_data() != 2 || energy_loader_ptr->get_number_of_data() != 2))
      {
	std::cerr << "Error: you must provide conformations and energies for quenched samples." << std::endl;
	exit(EXIT_FAILURE);
      }
    if(sample_to_quench_loader_ptr->get_data().empty() &&
       (file_loader_ptr->get_number_of_data() == 2 || energy_loader_ptr->get_number_of_data() == 2))
      {
	std::cerr << "Error: you must provide the correspondency between samples andquenched samples." << std::endl;
	exit(EXIT_FAILURE);
      }

    std::map<unsigned , unsigned> sample_to_quench(sample_to_quench_loader_ptr->get_data().begin(),
						   sample_to_quench_loader_ptr->get_data().end());

    unsigned nb_samples = boost::num_vertices(nng_ptr->get_nearest_neighbors_graph());
    boost::graph_traits<Traits::Nearest_neighbors_graph>::vertex_iterator end = boost::vertices(nng_ptr->get_nearest_neighbors_graph()).second;
    for(boost::graph_traits<Traits::Nearest_neighbors_graph>::vertex_iterator 
	  it = boost::vertices(nng_ptr->get_nearest_neighbors_graph()).first; it != end; it++)
      {
	boost::graph_traits<Traits::Nearest_neighbors_graph>::vertex_descriptor v;
	if(boost::num_vertices(nng_ptr->get_nearest_neighbors_graph()) > sample_to_quench[*it] + nb_samples)
	  v = sample_to_quench[*it] + nb_samples;
	else
	  {
	    Traits::EL_sample_rep s;
	    SBL::Models::default_sample(s);
	    SBL::Models::make_sample(file_loader_ptr->get_data(1)[sample_to_quench[*it]].dimension(),
				     file_loader_ptr->get_data(1)[sample_to_quench[*it]].cartesian_begin(),
				     file_loader_ptr->get_data(1)[sample_to_quench[*it]].cartesian_end(), s);
	    SBL::Models::get_sample(s).set_height(energy_loader_ptr->get_data(1)[sample_to_quench[*it]]);
	    v = boost::add_vertex(s, nng_ptr->get_nearest_neighbors_graph());
	  }
	boost::add_edge(*it, v,
			Traits::Nearest_neighbors_distance()(nng_ptr->get_nearest_neighbors_graph()[*it], 
							     nng_ptr->get_nearest_neighbors_graph()[v]),
			nng_ptr->get_nearest_neighbors_graph());
	
      }
    init = true;
  }

  inline Traits::Nearest_neighbors_graph& get_graph()
  {
    if(!init)
      this->initialize();
    return nng_ptr->get_nearest_neighbors_graph();
  }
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
  File_loader         file_loader;
  Energy_loader       energy_loader;
  Pair_indices_loader sample_to_quench_loader;

  SBL::Modules::T_Nearest_neighbors_graph_builder_module<NNG_builder_input, Traits> build_nng;
  SBL::Modules::T_Morse_theory_based_watershed_transform_module<Watershed_input, Traits, false>   watershed;

  // Initialize the manager by initializing the input of the MST for NNG _module class
  My_manager() : Base("sbl-transition-graph-builder-from-sampled-energy-landscape.exe"), energy_loader("Energy Loader", "File providing one energy per conformation of an ensemble (txt file).", "energies"), sample_to_quench_loader("Map Sample to Local Minimum Loader", "File listing the pairs of indices of (sample_i, local_min_i).", "samples-to-local-mins-map")
  {
    Base::add_helper("Compute the compressed transition graph associated to a sampled energy landscape based on nearest neighbors and watershed tranform analysis.\nThe input consists of conformations in PDB or Point_d format.");

    //add the file loader to the manager
    Base::register_loader(file_loader);
    Base::register_loader(energy_loader);
    Base::register_loader(sample_to_quench_loader);

    Base::register_module(build_nng, NNG_builder_input(file_loader, energy_loader), "Building the Nearest Neighbor Graph of the Conformation Ensemble...", true);
    Base::register_module(watershed, Watershed_input(build_nng, file_loader, energy_loader, sample_to_quench_loader), "Making the transition graph from watershed transform...", true);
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
