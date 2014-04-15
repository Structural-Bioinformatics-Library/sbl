//! \addExecutableToApplications{sbl-modeclust-lrmsd.exe, Persistence based clustering on a given set of molecular conformations using the l-RMSD, Conformational_clustering}

#include "Conformational_clustering_traits.hpp"
#include "Conformational_clustering_manager.hpp"
#include "Conformational_clustering_density_functions.hpp"

#include<CGAL/Cartesian_d.h>
#include<SBL/Models/Points_d_file_loader.hpp>
#include<SBL/CSB/Least_RMSD_cartesian.hpp>

typedef CGAL::Cartesian_d<double>                            K;
typedef K::FT                                                FT;
typedef K::Point_d                                           Point_d;
typedef Point_d                                              Sample;

typedef SBL::Models::T_Points_d_file_loader<Sample>                       File_loader;

struct Distance_function
{
  typedef K::FT                                 FT;
  typedef Sample*                               Point;
  typedef SBL::CSB::T_Least_RMSD_cartesian<Sample>   LRMSD;
  FT operator()(Sample* p, Sample* q)const
  {
    return LRMSD()(*p, *q);
  }
};


struct Elevated_graph_traits
{
  typedef Elevated_graph_traits                             Self;

  typedef boost::adjacency_list
  <boost::vecS, boost::vecS, boost::undirectedS, 
   Sample*, boost::property<boost::edge_weight_t, FT> >     Graph;

  //  typedef T_Conformational_clustering_density_function_from_neighbors<K>      Elevated_graph_function;

  typedef T_Conformational_clustering_density_function_from_distance_to_neighbors<K>  Elevated_graph_function;

  //  typedef T_Conformational_clustering_density_function_from_gaussian<K>               Elevated_graph_function;
  
};

typedef T_Conformational_clustering_traits<Sample, File_loader, Distance_function, Elevated_graph_traits> Conformational_clustering_traits;
typedef T_Conformational_clustering_manager<Conformational_clustering_traits> Conformational_clustering_manager;

int main(int argc, char *argv[])
{
  std::string specific_help = "Input data are molecular conformations.\nThe modes are those of a density estimate derived from a nearest neighbor graph\ndefined over the conformations, for the least-rmsd.";
  Conformational_clustering_manager app("sbl-modeclust-lrmsd", specific_help);
 
  app.parse_command_line(argc, argv);
  app.run_application();

  return 0;
}
