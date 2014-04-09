#include "ABS-core/CADS/Nearest_neighbours_graph.hpp"
#include "ABS-core/CADS/Nearest_neighbour_query_on_grid.hpp"
#include <CGAL/Cartesian_d.h>
#include "ABS-models/File_loader_for_grid_points_with_energy.hpp"
#include "ABS-models/Grid_point.hpp"
#include "ABS-core/CADS/Tomato.hpp"
#include "ABS-core/GT/Energy_landscape_graph.hpp"
#include "ABS-core/CADS/Persistence_toolbox.hpp"

#include "Forest_with_roots_embedder.hpp"
#include "Eps_graph_displayer.hpp"


using namespace CADS;

typedef CGAL::Cartesian_d<double>                                                Kernel_d;   

typedef Kernel_d::Squared_distance_d                                             Distance_type; 
   
typedef T_Grid_point<Kernel_d>                                                   Grid_point_d;    

typedef T_File_loader_for_grid_points_with_energy<Grid_point_d>                  File_loader;

typedef T_ELSample<Grid_point_d>                                                 EL_sample;

typedef T_Nearest_neighbour_query_on_grid<Grid_point_d,Distance_type>            NNG_query;

typedef T_NN_graph_traits<EL_sample>                                             NNG_traits;

typedef T_Energy_landscape_graph_data_structure<EL_sample,NNG_traits>            Energy_landscape_graph; 

typedef T_Nearest_neighbour_builder<NNG_traits>                                  NNG_builder;

typedef T_Tomato<Energy_landscape_graph>                                         Tomato;    

struct Children_range
{
  std::pair<Tomato::DAG::Children_iterator, Tomato::DAG::Children_iterator> operator()(Tomato::DAG::Vertex v, const Tomato::DAG& G)const
  {
    return std::make_pair(G.children_begin(v), G.children_end(v));
  }
};

struct Get_energy
{
  const Tomato::DAG& m_G;
  Get_energy(const Tomato::DAG& G):m_G(G){}
  double operator()(Tomato::DAG::Vertex v)const
  {
    return this->m_G[v].cp->get_energy();
  }
};

typedef T_Forest_with_roots_embedder<Tomato::DAG, Tomato::DAG::Vertex, Children_range> Forest_embedder;
typedef T_Eps_graph_displayer<Forest_embedder>                                         Eps_displayer;


/*
./tomato_grid_dD.exe ../../data/experiments_nosvn/grid__data/rastrigin_2dim_grid_nog_10000samples.enl
*/
int main(int argc, char *argv[]){

  //read parameters from command line
  if(argc != 4)
    return 0;

  std::string filename = argv[1];
  int k = atoi(argv[2]);
  double pers_delta = atof(argv[3]);
   
  
  Energy_landscape_graph el_graph;

  File_loader file_loader;

  std::cout<<"Filename: "<< filename.c_str()<< std::endl;
  std::ifstream in(filename.c_str());


  //load the samples from the file

  file_loader(in,std::back_inserter(el_graph));

  std::cout<<"Samples loaded: "<<el_graph.size();
  
  NNG_query query_grid;

  NNG_builder nng_machine;

  //fill in the neighbourhood graph

  el_graph.template build_nn_graph<Distance_type>(nng_machine, query_grid);  
  //Tomato fills the list of pairs of doubles: the persistence intervals
  typename Tomato::Intervals persistence_intervals;
  el_graph.perturb_landscape();
  Tomato tomato_algo(el_graph, pers_delta, persistence_intervals);
  //write the disconnectivity graph to file and the list of mins ans saddles
  std::string output_file = "tree.txt";
  std::ofstream out(output_file.c_str(), std::ios::out);
  tomato_algo.dump_minima_and_saddles(out);
  tomato_algo.dump_disconnectivity_tree(out);
  out.close();
  //write the persistence diagram to file
  Persistence_diagram_DS  pd(persistence_intervals);
  pd.compute_persistence_diagram(filename);

  std::ofstream out_eps("test.eps");
  Get_energy get_energy(tomato_algo.get_DT());
  Forest_embedder embedder(tomato_algo.get_DT(), tomato_algo.get_DT().maximal_elements_begin(), tomato_algo.get_DT().maximal_elements_end(), 
			   get_energy);
  Eps_displayer displayer(embedder, tomato_algo.get_DT().vertices_begin(), tomato_algo.get_DT().vertices_end(), out_eps);
  for(Tomato::DAG::Vertices_iterator it = tomato_algo.get_DT().vertices_begin();
      it != tomato_algo.get_DT().vertices_end(); it++)
    {
      displayer(*it);
      for(Tomato::DAG::Children_iterator jt = tomato_algo.get_DT().children_begin(*it);
	  jt != tomato_algo.get_DT().children_end(*it); jt++)
	displayer(*it, *jt);
    }
  out_eps.close();
  return 0;


}
