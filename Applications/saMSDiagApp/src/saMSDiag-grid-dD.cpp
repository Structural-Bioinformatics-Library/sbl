#include "saMSDiag_traits.hpp"
#include "saMSDiag_manager.hpp"
#include "ABS-models/Grid_point.hpp"
#include "ABS-core/CADS/Nearest_neighbour_query_on_grid.hpp"
#include "ABS-models/File_loader_for_grid_points_with_energy.hpp"

#include "Application_options_manager_default.hpp"
#include "saMSDiag_options_manager_for_one_input_file.hpp"
#include "saMSDiag_options_manager_for_nng_query_on_grid.hpp"

#include<CGAL/Cartesian_d.h>

typedef CGAL::Cartesian_d<double>                                             Kernel_d;
  
typedef Kernel_d::Squared_distance_d                                          Squared_distance_d;  
   
typedef T_Grid_point<Kernel_d>                                                Grid_point; 

struct Euclidean_distance
{

  typedef Squared_distance_d::FT FT;
private:
  Squared_distance_d m_squared_distance;
  
public:
  template <class Point>
  double operator()(const Point& p, const Point& q)const
  {
    return CGAL::sqrt(this->m_squared_distance(p, q));
  }
};

typedef T_Nearest_neighbour_query_on_grid
<Grid_point, Euclidean_distance>                                              NNG_query;

typedef T_File_loader_for_grid_points_with_energy
<Grid_point>                                                                  File_loader;

typedef T_saMSDiag_options_manager_for_one_input_file
<Application_options_manager_default,File_loader>                        Options_manager_grid;
typedef T_saMSDiag_options_manager_for_nng_query_on_grid
<NNG_query, Options_manager_grid>                            Options_manager;
typedef T_saMSDiag_traits<Grid_point, Euclidean_distance,
			  Options_manager>  saMSDiag_traits;

typedef T_saMSDiag_manager<saMSDiag_traits>                                   saMSDiag_manager;

int main(int argc, char *argv[])
{

  saMSDiag_manager app;
 
  app.parse_command_line(argc, argv);
  app.run_application();
  
  return EXIT_SUCCESS;
}
