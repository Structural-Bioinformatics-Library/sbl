#include <iostream>
#include <fstream>

#include <sys/types.h>
#include <dirent.h>
#include <errno.h>
#include <vector>
#include <string>
#include <iterator>

#include <boost/format.hpp>
#include <boost/regex.hpp>

#include "Application_manager_datagenerator.h"

namespace boost_po = boost::program_options;

using namespace std;

//================================================================================
// command line
//================================================================================
void Application_manager_datagenerator::parse_command_line(int argc, char *argv[])
{
  try {
    boost_po::options_description desc("Allowed options");
    desc.add_options()
    ("help,h", "Produce this help message")
    //("dirname,d", boost_po::value<std::string>(), "Directory name; must contain *.pdb files.");
    ("filename,f", boost_po::value<std::string>(), "Base string for filename")
    ("dimension,d", boost_po::value<int>(), "This option is for generating a 1D data embedded in a space of dimension d. If this option is not included, then it will generate a sort of random mix of four objects embedded in 3D(square, ball, sinusoid, paraboloid)")
    ("gaussian,g", "indicates that 1D data should be generated with gaussian distribution, otherwise a bounded uniform distribution is used")
    ("sigma,s", boost_po::value<double>(), "stdev for 1D gaussian data, -g must be specified")
    ("mu,m", boost_po::value<double>(), "mu for 1D gaussian data, -g must be specified")
    ("shift,S", boost_po::value<double>(), "shift for the sinusoid")

    ("sinusoid,i", boost_po::value<double>(), "sin_coeff for 1D data embedding: p=ORIGIN + x*u + sin_coeff*sin(x)*v , u and v are random orthogonal unit vectors, x is the variable with gaussian or uniform distribution")
    ("nsamples,n", boost_po::value<unsigned long int>(), "number of samples to be generated for each object")
    ("sigma_noise,N", boost_po::value<double>(), "stdev for noise generation with spherical normal")
    ("rand_seed,r",boost_po::value<unsigned int>(), "Seed for the random unit vector generator ");
    
    //transfer command line to variable vm
    boost_po::variables_map vm;
    boost_po::store(boost_po::parse_command_line(argc, argv, desc), vm);
    boost_po::notify(vm);
    
    //pull back values into static class variables
    if (vm.count("help")) {
      std::cerr << desc << std::endl;
      exit(EXIT_FAILURE);
    }
    

    if (vm.count("dimension")) {
      dim = vm["dimension"].as<int>();
      Dd = true;
    }else
      Dd = false;

    if (vm.count("gaussian")) 
      gaussian = true;
    else
      gaussian = false;

    if (vm.count("sigma_noise")) {
      sigma_noise = vm["sigma_noise"].as<double>();
    }else
      sigma_noise = 0.0;

    if (vm.count("sinusoid")) {
      sin_coeff = vm["sinusoid"].as<double>();
    }else
      sin_coeff = 0.0;
    
    if (vm.count("sigma")) {
      sigma = vm["sigma"].as<double>();
    }

    if (vm.count("mu")) {
      mu = vm["mu"].as<double>();
    }

    if (vm.count("shift")) {
      shift = vm["shift"].as<double>();
    }else
      shift =0;


    if (vm.count("rand_seed"))  
      rand_seed = vm["rand_seed"].as<unsigned int>(); 
    else
      rand_seed = std::time(0);


    /*
     * else if (vm.count("dirname")) {
     *  assign_string(this->dir_name, vm["dirname"].as<std::string>());
     *  //CGAL_precondition(AppliManager_score::if_name0[vm["filename"].as<std::string>().length()]=='\0');
  }
  */
    if (vm.count("nsamples")) {
      n_of_samples = vm["nsamples"].as<unsigned long int>();
    }
    
    if (vm.count("filename")) {
       of_name = vm["filename"].as<std::string>();
    }

    else {
      std::cerr << "Wrong options; run with --help" << std::endl;
      exit(EXIT_FAILURE);
    }
  }
  catch (std::exception& e) {
    std::cerr << "Error: " << e.what() << "\n";
    std::exit(1);
  }
  
}

//================================================================================
// application
//================================================================================

#include <CGAL/Exact_predicates_inexact_constructions_kernel.h>
#include <CGAL/Cartesian.h>
#include <CGAL/Cartesian_d.h>

typedef CGAL::Exact_predicates_inexact_constructions_kernel K;
typedef K::Point_3 Point_3;
typedef K::Vector_3 Vector_3;
typedef K::Plane_3 Plane_3;
typedef K::FT FT_3;

typedef std::vector<Point_3> Point_3_vec;
typedef std::vector<Point_3>::iterator Point_3_vec_iter;

typedef K::Point_2 Point_2;

typedef CGAL::Cartesian_d<double>                    Kernel_d;
typedef Kernel_d::FT                 FT_d;
typedef Kernel_d::Point_d            Point_d;
typedef Kernel_d::Vector_d           Vector_d; 
typedef Kernel_d::Hyperplane_d           Plane_d; 



#include <CGAL/point_generators_2.h>
#include <CGAL/point_generators_3.h>
#include <CGAL/point_generators_d.h>
#include <CGAL/Random.h>

#include <CGAL/number_type_basic.h>

#include <CGAL/constructions_d.h>
#include <CGAL/basic.h>

#include <boost/random/normal_distribution.hpp>
#include <boost/random/uniform_real.hpp> 
#include <boost/random/variate_generator.hpp>

#include <boost/random.hpp>
#include <ctime>

#include <iostream>
#include <fstream>

#define cube_size 20

void Application_manager_datagenerator::run_application() {
  if (Dd) {
    stringstream oss;
    oss << of_name+"_D1";
    //if(gaussian)
    //  oss<<"_mu"<<mu<<"_sigma"<<sigma;
    oss << "_COEFF"<<sin_coeff;
    oss << "_SIGMANOISE"<<sigma_noise;
    oss<<".DAT";
    std::ofstream ofs1D(oss.str().c_str());

    stringstream oss2;
    //oss2 << of_name+"_D"<<dim<<"_n"<<n_of_samples;
    oss2 << of_name+"_D"<<dim;
    //if(gaussian)
    //  oss2<<"_mu"<<mu<<"_sigma"<<sigma;
    oss2 << "_COEFF"<<sin_coeff;
    oss2 << "_SIGMANOISE"<<sigma_noise;
    oss2<<".DAT";
    
    std::ofstream ofsdD(oss2.str().c_str());

    if (! ofs1D.good()){
      std::cerr << "Fatal error: Cannot open file <" << oss.str() << ">\n";
      exit(EXIT_FAILURE);
    }
    if (! ofsdD.good()){
      std::cerr << "Fatal error: Cannot open file <" << oss2.str() << ">\n";
      exit(EXIT_FAILURE);
    }

  
    ofsdD<<dim<<" "<<n_of_samples<<endl;
    CGAL::Random ran(rand_seed);
    CGAL::Random_points_on_sphere_d<Point_d> random_unit_vec_gen(dim,1.0,ran); //dimension, unit sphere (radius=1), default random number generator
    cerr<<"using seed : "<<rand_seed<<endl;
    
    Vector_d u=*(random_unit_vec_gen++)-CGAL::ORIGIN;
    Vector_d v=*(random_unit_vec_gen++)-CGAL::ORIGIN;
    
    v=v-(v*u)*u;
    v/=CGAL::sqrt(v.squared_length());

    //cout<<"u: "<<u<<endl;
    //cout<<"v: "<<v<<endl;
    
    
    boost::rand48 r(std::time(0));
    boost::uniform_real<FT_d> ureal( -cube_size, cube_size);
    boost::normal_distribution<FT_d> norm_dist_noise(0,sigma_noise); 
    //NOTICE THE & is to pass the generator as reference in order to use the same generator for both
    boost::variate_generator<boost::rand48&,boost::normal_distribution<FT_d> > bound_normal_noise(r,norm_dist_noise);
    boost::variate_generator<boost::rand48&,boost::uniform_real<FT_d> > bound_unif(r,ureal);

    boost::normal_distribution<FT_d> norm_dist(mu,sigma); 
    boost::variate_generator<boost::rand48&,boost::normal_distribution<FT_d> > bound_normal(r,norm_dist);


    
    for (size_t i=0;i<n_of_samples;i++) {
      FT_d x;
      if(gaussian)
	x=bound_normal();
      else
	x=bound_unif();
 
      Point_d p=CGAL::ORIGIN + x*u + sin_coeff*sin(x)*v  ;
   
      //Point_d p=CGAL::ORIGIN + x*u ;
   
      //now let's add some noise
      //Spherical random noise: covariance matrix is of the form cI (I is the identity matrix and c a scalar)
      //RANDOM vector X has a spherical normal distribution if and only if its entries are independent normal variables with common variance
      if(sigma_noise>0){
	vector<FT_d> n;
	n.resize(dim);
	for(int k=0;k<dim;k++)
	  n[k]=bound_normal_noise();

	Vector_d noise(dim,n.begin(),n.end());
	p+=noise;
      }
      
      for(int j=0;j<dim;j++)
	ofsdD<<p[j]<<" ";
      ofsdD<<endl;
      ofs1D<<x<<endl;
    }
    
  } else {
    //cerr<<"using seed : "<<rand_seed<<endl;

    boost::rand48 r(std::time(0));
    boost::uniform_real<FT_3> ureal( 0, 1);
    //boost::normal_distribution<FT_3> norm_dist_noise(0,sigma_noise); 
    
    //NOTICE THE & is to pass the generator as reference in order to use the same generator for both
    //boost::variate_generator<boost::rand48&,boost::normal_distribution<FT_3> > bound_normal_noise(r,norm_dist_noise);
    boost::variate_generator<boost::rand48&,boost::uniform_real<FT_3> > bound_unif(r,ureal);

    boost::normal_distribution<FT_3> norm_dist(mu,sigma); 
    boost::variate_generator<boost::rand48&,boost::normal_distribution<FT_3> > bound_normal(r,norm_dist);
    boost::uniform_int<> uni_dist;
    boost::variate_generator<boost::rand48&, boost::uniform_int<> > randomNumber(r, uni_dist);


    cout<<3<<" "<<n_of_samples*4 <<endl;

    //CGAL::Random ran(rand_seed);
    //CGAL::Random_points_on_sphere_3<Point_3> random_unit_vec_gen(1.0,ran); //dimension, unit sphere (radius=1), default random number generator
    
    //CGAL::Random_points_on_sphere_3<Point_3> random_unit_vec_gen(1); //dimension, unit sphere (radius=1), default random number generator
    
    Vector_3 plane1_orientation(1,1,1);
    Point_3 plane1_center(10,10,10);

    //    Plane_3 h(Point_3(CGAL::ORIGIN),*(random_unit_vec_gen++)-CGAL::ORIGIN);
    Plane_3 h(plane1_center,plane1_orientation);
    
    FT_3 square_size = 10;

    CGAL::Random_points_in_square_2<Point_2> random_pts_in_square(square_size);
    
    for (size_t i=0;i<n_of_samples;i++)
      cout<<h.to_3d(*(random_pts_in_square++))<<endl;
    
    Vector_3 plane2_orientation(-1,-1,-1);
    Point_3 plane2_center(-10,-10,-10);
    Plane_3 h2(plane2_center,plane2_orientation);

    //Plane_3 h2(Point_3(CGAL::ORIGIN),h.to_3d(Point_2(-1,2))-h.to_3d(Point_2(3,2)));
    
    //for(size_t i=0;i<n_of_samples;i++)
    //  cout<<h2.to_3d(*(random_pts_in_square++))<<endl;
    
    
    //CGAL::Random_points_on_segment_2<Point_2> random_pts_in_segment(Point_2(cube_size/2,0),Point_2(-cube_size/2,0));
    for (size_t i=0;i<n_of_samples;i++) {
      FT_3 x;
      if(gaussian)
	x=bound_normal();
      else
	x=bound_unif();


      //FT_3 x=r.uniform_real<FT_3>( -cube_size*2, cube_size*2);
      Point_2 p2;
      if(false){
	FT_3 amp=2;
	FT_3 freq=0.5;
	p2=Point_2(x,amp*sin(freq*x)+shift);
      }else
	p2=Point_2(x*10+shift,1);
      
      cout<<h2.to_3d(p2)<<endl;
    }
    
    CGAL::Random_points_in_cube_3<Point_3> random_point_cube(cube_size);
    //Vector_3 center_shift=*(random_point_cube++) - CGAL::ORIGIN;
    Vector_3 center_shift(4,-3,8);    


    CGAL::Random_points_in_sphere_3<Point_3> random_sphere(cube_size/3);
    for (size_t i=0;i<n_of_samples;i++)
      cout<<*(random_sphere++)+center_shift<<endl;
    

    //paraboloid
    center_shift=Point_3(-5,-5,-5)- CGAL::ORIGIN;


    //center_shift=*random_point_cube - CGAL::ORIGIN;
    for (size_t i=0;i<n_of_samples;i++) {
      FT_3 u=12*bound_unif();
      FT_3 v=2*CGAL_PI * bound_unif();
      cout<<Point_3(u*cos(v),u*sin(v),u*u/2.0)+center_shift<<endl;
    }
  }
}
