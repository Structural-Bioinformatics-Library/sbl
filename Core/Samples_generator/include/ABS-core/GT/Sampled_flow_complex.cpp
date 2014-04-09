
#include <list>
#include <set>
#include <fstream>
#include <iostream>

#include <boost/format.hpp>
#include <boost/program_options.hpp>
#include <boost/assign/list_of.hpp>

#include <CGAL/Cartesian.h>
#include <CGAL/Point_3.h>
#include <CGAL/bounding_box.h>

typedef CGAL::Cartesian<double>                  K;
typedef CGAL::Point_3<K>                         Point_3;

/* Select a function defining a configuration of samples, and call as:


./flowcp.exe > acuteTriangle_3dim_grid_nog_1000samples.enl
./flowcp.exe > acuteTriangle_3dim_grid_nog_15625samples.enl


*/



//i===============================================================================
// A clas dumping a file containing the distance function to a point cloud,
// sampled on a 3D grid
//i===============================================================================

template<class Dummy>
class T_Sampled_flow_complex{

protected:
  std::list<Point_3>  samples; // list of samples (to which the min dist is computed)
  std::set<double> function_values; // to make sure we do not have duplicates

  Point_3 bbox_a, bbox_b;      // corners of the bounding box
  unsigned nx, ny, nz;         // number of samples along the 3 directions
  
public:
  T_Sampled_flow_complex() {nx = ny = nz = 0;}

  void set_sampling(unsigned n){ nx = ny = nz = n;}
  void compute_bbox();
  
  void samples_and_bbox_for_acute_triangle();
  void samples_and_bbox_for_obtuse_triangle();
  void samples_and_bbox_for_acute_and_obtuse_triangle();
  void samples_and_bbox_for_regular_tetrahedron();
  
  double compute_min_dist_to_samples(Point_3& p);
  void compute_dists_on_grid_vertices(std::string modelName);
  
  unsigned get_nb_distinct_function_values() const{ return function_values.size();}
  unsigned get_nb_samples() const {return nx*ny*nz;}
};

template<class Dummy>
void T_Sampled_flow_complex<Dummy>::compute_bbox()
{
  K::Iso_cuboid_3 c3 = CGAL::bounding_box(samples.begin(), samples.end());
  Point_3 cmin = c3.min(), cmax = c3.max();

  // if null thickness along a direction: all the values will be the same since dela_dir = 0!
  assert(cmin.x() != cmax.x());
  assert(cmin.y() != cmax.y());
  assert(cmin.z() != cmax.z());
  
  // add fancy epsilons to shift the grid and bsreak the symmetries  
  bbox_a = Point_3(cmin.x() + 0.024, cmin.y() + 0.035, cmin.z() - 0.087);
  bbox_b = Point_3(cmax.x() - 0.056, cmax.y() - 0.039, cmax.z() + 0.015);
}

// Selected examples
//i===============================================================================
template<class Dummy>
void T_Sampled_flow_complex<Dummy>::samples_and_bbox_for_acute_triangle()
{
  //Point_3 p_left(-2, 0, 0), p_right(2, 0, 0),  p_up(1, 3, 3);
  Point_3 p_left(-2, 0, 0), p_right(2, 0, 0),  p_up(1, 3, 0);
  samples.push_back(p_left);  samples.push_back(p_right);  samples.push_back(p_up);
  //compute_bbox();

  bbox_a = Point_3(-2.03, 0, -2.01);
  bbox_b = Point_3(2, 3, 2.1);
}

template<class Dummy>
void T_Sampled_flow_complex<Dummy>::samples_and_bbox_for_obtuse_triangle()
{
  Point_3 p_left(-2, 0, 0), p_right(2, 0, 0),  p_down(-0.5,-1.5, 0);
  samples.push_back(p_left);  samples.push_back(p_right);  samples.push_back(p_down);
  compute_bbox();
}


template<class Dummy>
void T_Sampled_flow_complex<Dummy>::samples_and_bbox_for_acute_and_obtuse_triangle()
{ 
  // xfc Point_3 p_left(-2, 0, 0), p_right(2, 0, 0), p_up(1, 3, 0),  p_down(-0.5,-1.5, 0);	   
  
  // andrea  
    Point_3 p_left(-5.12, 0, 0), p_right(3.2, 0, 0), p_up(1.1, 2.9, 0),  p_down(0.501,-3.03, 0);
  //  Point_3 p_left(-2, 0, 0), p_right(2, 0, 0), p_up(1, 3, 0),  p_down(-0.5,-1.5, 0);
  samples.push_back(p_left);  samples.push_back(p_right);  
  samples.push_back(p_up); samples.push_back(p_down);
  // compute_bbox();

  bbox_a = Point_3(-5.03, -3.1, -4);
  bbox_b = Point_3(3.05, 3.2, 4);
}

template<class Dummy>
void T_Sampled_flow_complex<Dummy>::samples_and_bbox_for_regular_tetrahedron()
{ 
  Point_3 one(1, 1, 1), two(-1, -1, 1), three(-1, 1, -1), four(1, -1, -1);
  samples.push_back(one); samples.push_back(two);
  samples.push_back(three); samples.push_back(four);
 
  bbox_a = Point_3(-2.03, -2, -2.1);
  bbox_b = Point_3(2, 2.004, 2);
}


// The machinery
//i===============================================================================
template<class Dummy>
double  T_Sampled_flow_complex<Dummy>::
compute_min_dist_to_samples(Point_3& p)
{
  double d2, d2min;//squared distances
  
  std::list<Point_3>::iterator itb = samples.begin(), ite = samples.end();

  d2min = CGAL::squared_distance(p, *itb); itb++;
  
  for(; itb != ite; itb++){
    d2 = CGAL::squared_distance(p, *itb);
    d2min = std::min(d2, d2min);
  }
  
  return sqrt(d2min);
}

// 3D grid specified by 2 corners a (min values) and b (max values)
// nx, ny, nz: nb of samples
// Dumps coordinates into fileName_3dim_grid_nog_15625samples.enl
template<class Dummy>
void T_Sampled_flow_complex<Dummy>::compute_dists_on_grid_vertices(std::string modelName)
{
  unsigned i, j, k;
  double x, y, z, d;
  
  assert( nx > 1 && ny > 1 && nz > 1 );

  // prepare the output stream  
  boost::format fm("%s_3dim_grid_nog_%dsamples.enl");
  fm % modelName % get_nb_samples();

  std::ofstream out; 
  //out << std::setprecision ( 20 );

  out.open (fm.str().c_str());

  double dx = (bbox_b.x()-bbox_a.x())/(nx-1), 
    dy = (bbox_b.y()-bbox_a.y())/(ny-1), 
    dz = (bbox_b.z()-bbox_a.z())/(nz-1);
  
  // dump the dimension and the number of samples
  out << boost::format("%d 3\n") % get_nb_samples();

  // compute the distance to the samples for each grid vertex
  for(i=0; i<nx; i++){
    x = bbox_a.x() + i*dx;
    
    for(j=0; j<ny; j++){
      y = bbox_a.y() + j*dy;
      
      for(k=0; k<nz; k++){
	z = bbox_a.z() + k*dz;
      
	Point_3 p(x,y,z);
	d = compute_min_dist_to_samples(p);
	function_values.insert(d);

	//std::cout << boost::format("%.3f %.3f %.3f %.3f\n") % x % y % z % d;
	out << boost::format("%.10f %.10f %.10f %.10f\n") % x % y % z % d;
      }
    }
  }
  out.close();
}

namespace boost_po = boost::program_options;

int main(int argc, char *argv[]){

  boost_po::options_description desc("Allowed options");
  desc.add_options()
    ("help,h", "Produce this help message")
    ("n_sampling,n", boost_po::value<unsigned>(), "Nb of samples along each directions")
    ("model,m", boost_po::value<std::string>(), "Model: acute, obtuse, acute-obtuse, reg-tet, etc")
    ;

  //transfer command line to variable vm
  boost_po::variables_map vm;        
  boost_po::store(boost_po::parse_command_line(argc, argv, desc), vm);
  boost_po::notify(vm); 

  typedef T_Sampled_flow_complex<void> Sampled_flow_complex;
  Sampled_flow_complex fc;
  
  if (vm.count("help")) {std::cerr << desc << std::endl; exit(EXIT_FAILURE);}
  
  if (vm.count("n_sampling"))  fc.set_sampling( vm["n_sampling"].as<unsigned>() );
  else {std::cerr << desc << "I need the sampling\n"; exit(EXIT_FAILURE);}
  
  // choose your system
  std::string model = "";
  if (vm.count("model"))  model = vm["model"].as<std::string>();
  
  if (model == "acute")              fc.samples_and_bbox_for_acute_triangle();
  else if (model == "obtuse")        fc.samples_and_bbox_for_obtuse_triangle();
  else if (model == "acute-obtuse")  fc.samples_and_bbox_for_acute_and_obtuse_triangle();
  else if (model == "reg-tet")       fc.samples_and_bbox_for_regular_tetrahedron();
  
  else {std::cerr << desc << "Models available are acute or acute-obtuse\n"; exit(EXIT_FAILURE);}
  
  fc.compute_dists_on_grid_vertices(model);
  std::cout << boost::format("Number of distinct function values - nb samples: %d %d\n")  % 
    fc.get_nb_distinct_function_values() % fc.get_nb_samples();

  return 1;
}

