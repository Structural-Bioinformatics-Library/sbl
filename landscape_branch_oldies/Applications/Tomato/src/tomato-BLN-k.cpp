#include "tomato_traits.hpp"
#include "tomato_manager.hpp"
#include "ABS-core/CADS/Nearest_neighbour_query_with_LAESA.hpp"
#include "ABS-models/File_loader_for_points_d_with_energy.hpp"

#include "lrmsd.h"
#include "ABS-models/BLN_conformation.hpp"
#include "Application_options_manager_default.hpp"
#include "tomato_options_manager_for_files_wales_format.hpp"
#include "tomato_options_manager_for_nng_query_with_LAESA_by_k.hpp"

#include<CGAL/Cartesian_d.h>

typedef CGAL::Cartesian_d<double>                                             Kernel_d;
typedef T_BLN_conformation<Kernel_d>                                          BLN_conformation; 



struct Lrmsd_distance{
public:

  typedef Kernel_d::FT                                             FT;
  typedef typename CGAL::Cartesian<FT>                             Kernel_3;
  typedef typename Kernel_3::Point_3                               Point_3;
  typedef std::list<Point_3>                                       Point_3_list;
  typedef T_lRMSD<Kernel_d,Point_3_list,Kernel_3>                  L_rmsd;
  
  L_rmsd lrmsd;

  FT operator()(const BLN_conformation& p1, const BLN_conformation& p2)const{

    Point_3_list struct_3n1, struct_3n2;
    
    for( unsigned int i=0; i < p1.dimension(); i+=3)
      struct_3n1.push_back(Point_3(p1.cartesian(i),p1.cartesian(i+1),p2.cartesian(i+2)));

    for( unsigned int i=0; i < p2.dimension(); i+=3)
      struct_3n2.push_back(Point_3(p2.cartesian(i),p2.cartesian(i+1),p2.cartesian(i+2))); 

    return lrmsd(struct_3n1,struct_3n2);
  }

  FT operator()(BLN_conformation* p1, BLN_conformation* p2)const{

    return (*this)(*p1, *p2);
  }
};




typedef CADS::T_K_nearest_neighbour_query_with_LAESA
<BLN_conformation, Lrmsd_distance>                                                             NNG_query;

typedef T_File_loader_for_points_d_with_energy
<BLN_conformation>                                                       File_loader;

typedef T_Tomato_options_manager_for_files_wales_format
<Application_options_manager_default, File_loader, BLN_conformation>     Options_manager_bln;
typedef T_Tomato_options_manager_for_nng_query_with_LAESA_by_k
<NNG_query, Options_manager_bln>                                Options_manager;

typedef T_Tomato_traits<BLN_conformation, Lrmsd_distance,
			  Options_manager>                      Tomato_traits;

typedef T_Tomato_manager<Tomato_traits>                         Tomato_manager;

typedef typename Tomato_traits::Energy_landscape_graph          Energy_landscape_graph;

typedef Stats_for_BLN_with_Tomato              Stats_for_BLN;


int main(int argc, char *argv[])
{

  Tomato_manager app;
 
  app.parse_command_line(argc, argv);
  app.run_application();

  Stats_for_BLN stats;

  stats.compare_bln_with_tomato_cpts(app.get_output_dag());

  std::string wales_fn = app.m_options_manager.get_output_prefix()+"_wales.cpts";
  std::ofstream out_wales(wales_fn.c_str());

  stats.write_to_xml_file_wales_cpts< std::list<Tomato_traits::EL_sample> >(app.m_el_graph.get_samples().begin(),
									      app.m_el_graph.get_samples().end(), out_wales);

  std::string tomato_fn = app.m_options_manager.get_output_prefix()+".cpts";
  std::ofstream out_tomato(tomato_fn.c_str());

  stats.write_to_xml_file_tomato_cpts<std::list<Tomato_traits::EL_sample> >(app.get_output_dag(), out_tomato);

  
  return EXIT_SUCCESS;
}
