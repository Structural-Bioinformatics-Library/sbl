#include "ABS-core/CADS/Nearest_neighbours_graph.hpp"
#include "ABS-core/CADS/Nearest_neighbour_query_with_LAESA.hpp"
#include "ABS-models/File_loader_for_points_d_with_energy.hpp"
#include "lrmsd.h"
#include <CGAL/Cartesian_d.h>
#include "ABS-core/GT/Energy_landscape_graph.hpp"
#include "ABS-core/CADS/Persistence_toolbox.hpp"
#include "ABS-core/CADS/Tomato.hpp"


using namespace CADS;

typedef CGAL::Cartesian_d<double>                                                   Kernel_d;   
typedef typename Kernel_d::Point_d                                                 Point_d ;    

struct Lrmsd_distance{
public:

  typedef Kernel_d::FT                                             FT;
  typedef typename CGAL::Cartesian<FT>                             Kernel_3;
  typedef typename Kernel_3::Point_3                               Point_3;
  typedef std::list<Point_3>                                       Point_3_list;
  typedef T_lRMSD<Kernel_d,Point_3_list,Kernel_3>                  L_rmsd;
  
  L_rmsd lrmsd;

  FT operator()(const Point_d& p1, const Point_d& p2)const{

    Point_3_list struct_3n1, struct_3n2;
    
    for( unsigned int i=0; i < p1.dimension(); i+=3)
      struct_3n1.push_back(Point_3(p1.cartesian(i),p1.cartesian(i+1),p2.cartesian(i+2)));

    for( unsigned int i=0; i < p2.dimension(); i+=3)
      struct_3n2.push_back(Point_3(p2.cartesian(i),p2.cartesian(i+1),p2.cartesian(i+2))); 

    return lrmsd(struct_3n1,struct_3n2);
  }
};
typedef Lrmsd_distance                                                            Distance_type;

typedef typename Kernel_d::Point_d                                                 Point_d ;    

typedef T_File_loader_for_points_d_with_energy<Point_d>                            File_loader;

typedef T_ELSample<Point_d>                                                        EL_sample;

typedef CADS::T_K_nearest_neighbour_query_with_LAESA
<Point_d, Lrmsd_distance>                                                          NNG_query;      

typedef T_NN_graph_traits<EL_sample>                                               NNG_traits;

typedef T_Energy_landscape_graph_data_structure<EL_sample,NNG_traits>              Energy_landscape_graph; 

typedef T_Nearest_neighbour_builder<NNG_traits>                                    NNG_builder;

typedef T_Tomato<Energy_landscape_graph>                                           Tomato;    
/*
./tomato_BLN.exe ../../data/blndata/...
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
  
  NNG_query query_laesa(k);

  NNG_builder nng_machine;

  //fill in the neighbourhood graph

  el_graph.template build_nn_graph<Distance_type>(nng_machine, query_laesa);  
  //Tomato fills the list of pairs of doubles: the persistence intervals
  typename Tomato::Intervals persistence_intervals;

  Tomato tomato_algo(el_graph, pers_delta, persistence_intervals);
  Persistence_diagram_DS  pd(persistence_intervals);
  pd.compute_persistence_diagram(filename);
  return 0;


}
