#include "saMSDiag_traits.hpp"
#include "saMSDiag_manager.hpp"
#include "ABS-core/CADS/Nearest_neighbour_query_with_LAESA.hpp"
#include "ABS-models/Serialized_point_d.hpp"
#include "ABS-models/File_loader_for_points_d_with_energy.hpp"
#include "Application_options_manager_default.hpp"
#include "saMSDiag_options_manager_for_files_optimization_format.hpp"
#include "saMSDiag_options_manager_for_nng_query_with_LAESA_by_k.hpp"

#include<CGAL/Cartesian_d.h>
typedef CGAL::Cartesian_d<double>                                             Kernel_d;
typedef Kernel_d::Squared_distance_d                                          Squared_distance_d;  
typedef T_Serialized_point_d<Kernel_d>                                       Point_d;     


struct Euclidean_distance
{

  typedef Squared_distance_d::FT FT;
private:
  Squared_distance_d m_squared_distance;
  
public:
  template <class Point>
  double operator()(const Point& p, const Point& q)const
  {
    return CGAL::sqrt(this->m_squared_distance(p.get_point(), q.get_point()));
  }
};


typedef CADS::T_K_nearest_neighbour_query_with_LAESA
<Point_d, Euclidean_distance>                                                             NNG_query;

typedef T_File_loader_for_points_d_with_energy
<Point_d>                                                                                File_loader;

typedef T_saMSDiag_options_manager_for_files_optimization_format
<Application_options_manager_default, File_loader, Point_d>                        Options_manager_optimization_format;
typedef T_saMSDiag_options_manager_for_nng_query_with_LAESA_by_k
<NNG_query, Options_manager_optimization_format>                            Options_manager;
typedef T_saMSDiag_traits<Point_d, Euclidean_distance,
			  Options_manager>  saMSDiag_traits;

typedef T_saMSDiag_manager<saMSDiag_traits>                                   saMSDiag_manager;


int main(int argc, char *argv[])
{

  saMSDiag_manager app;
 
  app.parse_command_line(argc, argv);
  app.run_application();


  
  return EXIT_SUCCESS;
}
