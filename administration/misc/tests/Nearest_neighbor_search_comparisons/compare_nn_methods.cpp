#include<iostream>
#include <CGAL/Timer.h>
#include <CGAL/Cartesian_d.h>
#include <CGAL/point_generators_d.h>

const unsigned DIMENSION = 207;
typedef CGAL::Cartesian_d<double> K;
typedef K::Point_d Point_type;

//CGAL Definitions
#include <CGAL/Orthogonal_incremental_neighbor_search.h>
#include <CGAL/Search_traits_d.h>

typedef CGAL::Search_traits_d<K> TreeTraits;
typedef CGAL::Orthogonal_incremental_neighbor_search<TreeTraits> Neighbor_search;
typedef Neighbor_search::iterator NN_iterator;
typedef Neighbor_search::Tree Tree;

//Boost R-tree Definitions
#include <boost/geometry.hpp>
#include <boost/geometry/index/rtree.hpp>
namespace boost { namespace geometry { namespace traits {
      template <>
      struct coordinate_type<Point_type> {typedef double type;};
      template <>
      struct coordinate_system<Point_type> {typedef boost::geometry::cs::cartesian type;};
      template <>
      struct tag<Point_type> {typedef boost::geometry::point_tag type;};
      template <std::size_t D>
      struct access<Point_type, D> {inline static double get(const Point_type& p){return p[D];}};
      template <>
      struct dimension<Point_type>: boost::mpl::int_<DIMENSION> {};
    }}}
typedef boost::geometry::index::rtree<Point_type, boost::geometry::index::rstar<16> >  R_tree;

//LAESA Definitions
#include "ABS-core/CADS/ANN_in_metric_space_LAESA.hpp"
struct Distance
{
  typedef double FT;
  typedef Point_type Point;
  static K::Squared_distance_d s_dist;
  inline FT operator()(const Point_type& p, const Point_type& q)const{return CGAL::sqrt(s_dist(p, q));}
};
K::Squared_distance_d  Distance::s_dist;
typedef CADS::T_ANN_in_metric_space_LAESA<Distance> KNN_for_metric_space;


int main( int argc, char **argv )
{
  unsigned N = 10000;
  double box_size = 100.;
  unsigned nb_pivots = 10;
  double looseness = 0.;
  if(argc > 1)
    N = atoi(argv[1]);
  if(argc > 2)
    nb_pivots = atoi(argv[2]);
  if(argc > 3)
    looseness = atof(argv[3]);

  CGAL::Random_points_in_cube_d<Point_type> generator(DIMENSION, box_size);

  std::vector<Point_type> points;
  for(unsigned i = 0; i < N; i++)
      points.push_back(*generator++);

  std::cout << N << " " << DIMENSION << "-points generated in a box of size " << box_size << std::endl;

  CGAL::Timer timer_cgal_dynam;
  CGAL::Timer timer_laesa_dynam;
  CGAL::Timer timer_cgal;
  CGAL::Timer timer_rtree;
  CGAL::Timer timer_laesa;

  //Testing method, using CGAL and LAESA dynamically
  unsigned redo = 2*nb_pivots;
  bool laesa_ok = false;
  KNN_for_metric_space laesa; 
  unsigned diff = 0;
  laesa.set_looseness(looseness);
  for(unsigned i = 0; i < N; i++)
    {
      Point_type p = *generator++;
      timer_cgal_dynam.start();
      Tree tree_dynam(points.begin(), points.begin() + (i+1));
      Neighbor_search search(tree_dynam, p, 1);
      NN_iterator it = search.begin();
      double d = CGAL::to_double(it->second);
      timer_cgal_dynam.stop();


      timer_laesa_dynam.start();
      laesa.add_new_point(*(points.begin() + i));
      if(i == redo)
	{
	  laesa_ok = true;
	  redo *= 2;
	  laesa.reset(nb_pivots);
	}
      if(laesa_ok)
	{
	  const Point_type& q = laesa(p);
	  std::cout << "Distance between found nearest neighbors: " << Distance()(it->first, q) << std::endl;
	  if(Distance()(it->first, q) > 0)
	    diff++;
	}
      timer_laesa_dynam.stop();
      std::cout << timer_cgal_dynam.time() << " seconds for constructing database and querying with CGAL."<< std::endl;
      std::cout << timer_laesa_dynam.time() << " seconds for constructing database and querying with LAESA."<< std::endl;
    }
  std::cout << diff << " different nearest neighbors found."<< std::endl;


  // //First method, using R-tree
  // timer_rtree.start();
  // R_tree r_tree(points.begin(), points.end());
  // timer_rtree.stop();
  // std::cout << timer_rtree.time() << " seconds for constructing database with R-tree."<< std::endl;
  // timer_rtree.reset();

  // //Second method, using CGAL  
  // timer_cgal.start();
  // Tree tree(points.begin(), points.end());
  // timer_cgal.stop();
  // std::cout << timer_cgal.time() << " seconds for constructing database with CGAL."<< std::endl;
  // timer_cgal.reset();

  //Third method, using LAESA  
  // timer_laesa.start();
  // KNN_for_metric_space laesa(points.begin(), points.end(), nb_pivots);
  // timer_laesa.stop();
  // std::cout << timer_laesa.time() << " seconds for constructing database with LAESA."<< std::endl;
  // timer_laesa.reset();
  // laesa.set_looseness(looseness);

  // unsigned not_exact = 0;
  // for(unsigned i = 0; i < N; i++)
  //   {
  //     Point_type p = *generator++;

  //     std::vector<Point_type> results;
  //     timer_rtree.start();
  //     r_tree.query(boost::geometry::index::nearest(p, 1), std::back_inserter(results));
  //     timer_rtree.stop();

  //     timer_cgal.start();
  //     Neighbor_search search(tree, p, 1);
  //     timer_cgal.stop();

  //     timer_laesa.start();
  //     const Point_type& q = laesa(p);
  //     timer_laesa.stop();
  //     if(results.back() != search.begin()->first or
  //      	 results.back() != q or
  //     	 search.begin()->first != q)
  // 	not_exact++;
  //   }


  // std::cout << timer_rtree.time() << " seconds for nearest neighbor with R-tree."<< std::endl;
  // std::cout << timer_cgal.time() << " seconds for nearest neighbor with CGAL."<< std::endl;
  // std::cout << timer_laesa.time() << " seconds for nearest neighbor with LAESA."<< std::endl;
  // std::cout << not_exact << " mismatchs with LAESA."<< std::endl;
  
  return 0;
};
