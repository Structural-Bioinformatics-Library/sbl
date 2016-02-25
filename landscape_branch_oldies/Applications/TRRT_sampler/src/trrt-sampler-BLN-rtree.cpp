#include "TRRT_sampler_traits.hpp"
#include "TRRT_sampler_manager.hpp"
#include <CGAL/Cartesian_d.h>
#include <CGAL/Cartesian.h>

#include <SBL/Models/BLN_conformation.hpp>
#include "BLN_cfortran/BLN_toolbox.hpp"
#include <SBL/CADS/Nearest_neighbour_query_with_rtree.hpp>
#include "lrmsd.h"
#include "BLN_cfortran/MC_toolbox.hpp"

#ifndef BLN_DIMENSION
#error "The macro BLN_DIMENSION is not set to the dimension of a sample !"
#endif

using namespace SBL;
using namespace Models;

typedef CGAL::Cartesian_d<double>          Kernel_d; 

typedef T_BLN_conformation<Kernel_d>      Sample_rep; 

struct Sample_rep_wrapper
{
  Sample_rep* sample;
  inline Sample_rep_wrapper(Sample_rep* s):sample(s){}
  inline Sample_rep* operator()(void){return sample;}
  inline const Sample_rep* operator()(void)const{return sample;}
};
namespace boost { namespace geometry { namespace traits {
      template <>
      struct coordinate_type<Sample_rep_wrapper> {typedef typename Kernel_d::FT type;};
      template <>
      struct coordinate_system<Sample_rep_wrapper> {typedef boost::geometry::cs::cartesian type;};
      template <>
      struct tag<Sample_rep_wrapper> {typedef boost::geometry::point_tag type;};
      template <std::size_t D>
      struct access<Sample_rep_wrapper, D> {inline static typename Kernel_d::FT get(const Sample_rep_wrapper& p){return (*p())[D];}};
      template <>
      struct dimension<Sample_rep_wrapper>: boost::mpl::int_<BLN_DIMENSION> {};
    }}}

typedef Kernel_d::Squared_distance_d      Squared_distance;

struct Euclidean_distance
{

  typedef Squared_distance::FT FT;
private:
  Squared_distance m_squared_distance;

  
public:
  template<class Point>
  inline double operator()(const Point* p, const Point* q)const
  {
    return CGAL::sqrt(this->m_squared_distance(p->get_point(), q->get_point()));
  }
};                             

struct Lrmsd_distance{
public:

  typedef Kernel_d::FT                                             FT;
  typedef typename CGAL::Cartesian<FT>                             Kernel_3;
  typedef typename Kernel_3::Point_3                               Point_3;
  typedef std::list<Point_3>                                       Point_3_list;
  typedef T_lRMSD<Kernel_d,Point_3_list,Kernel_3>                  L_rmsd;

  
  L_rmsd lrmsd;
  //computes the lrmsd distance btw to samples
  FT operator()(const Sample_rep* p1, const Sample_rep* p2)const{

    Point_3_list struct_3n1, struct_3n2;
    
    for( unsigned int i=0; i < p1->dimension(); i+=3)
      struct_3n1.push_back(Point_3(p1->cartesian(i),p1->cartesian(i+1),p2->cartesian(i+2)));

    for( unsigned int i=0; i < p2->dimension(); i+=3)
      struct_3n2.push_back(Point_3(p2->cartesian(i),p2->cartesian(i+1),p2->cartesian(i+2))); 

    return lrmsd(struct_3n1,struct_3n2);
  }
};

struct BLN_sample_generator{

  typedef T_BLN_conformation<Kernel_d>      Sample_rep;                                   

  std::vector<Sample_rep*> generated_points;
  Sample_rep* init_point;
  

protected: 
  //an instance of BLN toolbox, (BLN.cpp wrapped in a class)
  BLN_toolbox m_bln_toolbox;
  //an instance of MC toolbox, (MC.cpp wrapped in a class)
  MC_toolbox m_mc_toolbox;
  

public:


  //ar temporary! dummy constructor and set init point for compatibility with the 2d
  template<class InputIterator>
  BLN_sample_generator(InputIterator begin, InputIterator end):init_point(NULL){}

  BLN_sample_generator():init_point(NULL) {
    //initialize the random generator

    m_mc_toolbox.init_random();
  }
  ~BLN_sample_generator()
  {
    if(init_point != NULL)
      delete init_point;
    //std::cout << "Warning deleting generator" << std::endl;
    for(unsigned i = 0; i < generated_points.size(); i++)
      delete generated_points[i];
    generated_points.clear();
  }
  void set_init_point(const Sample_rep& p){ if(init_point != NULL) delete init_point; init_point = new Sample_rep(p);}


  //converts the internal coords myga_ic(input) into cartesian coords q(ouput)
  void convert_int_to_cartesian(double myga_ic[], double q[]){
    
  const int n = NATOMS;

  // set up the molecule and forcefield
  double ljrep_bln[n][n], ljatt_bln[n][n];
  double a_bln[n], b_bln[n], c_bln[n], d_bln[n];
  char beadletter[n+1], blnsstruct[n+1];

  strncpy(beadletter, "BBBBBBBBBNNNLBLBLBLBNNNBBBBBBBBBNNNLBLBLBLBNNNBBBBBBBBBNNNLBLBLBLBLBL", n+1);
  strncpy(blnsstruct, "EEEEEEETTTTEEEEEEETTTTEEEEEEEETTTTEEEEEEETTTTEEEEEEEETTTTEEEEEEEEEEEE", n+1);


  m_bln_toolbox.get_param_arrays(beadletter, blnsstruct, ljrep_bln, ljatt_bln, a_bln, b_bln, c_bln, d_bln);

  m_bln_toolbox.get_cart_from_ic(myga_ic, q, n);

  }

  //converts the cartesian coords q(input) to internal coords myga_ic(output) 

  void convert_cartesian_to_int(double myga_ic[], double q[]){
    
  const int n = NATOMS;

  // Set up the molecule and forcefield
  double ljrep_bln[n][n], ljatt_bln[n][n];
  double a_bln[n], b_bln[n], c_bln[n], d_bln[n];
  char beadletter[n+1], blnsstruct[n+1];
  double dot_prod[3][n]; // maps to Fortran dot_prod(n,3)
  double x[n], y[n], z[n];
  double xr[n][n], yr[n][n], zr[n][n], radii[n][n];
  double dist_prev[n], x_prod[n], bond_angle[n], tor_angle[n];
  double costor[n], sinbond[n];
  double dfac[n];
  strncpy(beadletter, "BBBBBBBBBNNNLBLBLBLBNNNBBBBBBBBBNNNLBLBLBLBNNNBBBBBBBBBNNNLBLBLBLBLBL", n+1);
  strncpy(blnsstruct, "EEEEEEETTTTEEEEEEETTTTEEEEEEEETTTTEEEEEEETTTTEEEEEEEETTTTEEEEEEEEEEEE", n+1);


  m_bln_toolbox.get_param_arrays(beadletter, blnsstruct, ljrep_bln, ljatt_bln, a_bln, b_bln, c_bln, d_bln);
  // std::cout<<"Cartesian" ;
  // for (unsigned i =0; i< 3*n; i++) std::cout<<q[i]<<" " ;
  // std::cout<<std::endl;
  m_bln_toolbox.get_int_coords(q, a_bln, b_bln, c_bln, d_bln, dfac, x, y, z, xr, yr, zr, dot_prod, x_prod, dist_prev, bond_angle, tor_angle, radii, costor, sinbond);
  
  m_bln_toolbox.combine_ic_arrays(dist_prev, bond_angle, tor_angle, myga_ic,n);
  }

  //returns a new random sample
  Sample_rep* get_next_sample(){

    if (generated_points.size() == 0 && init_point != NULL)
      {
	generated_points.push_back(new Sample_rep(*init_point));
	return generated_points.back();
      }
  const int n = NATOMS;

  // Set up the molecule and forcefield
  double ljrep_bln[n][n], ljatt_bln[n][n];
  double a_bln[n], b_bln[n], c_bln[n], d_bln[n];
  char beadletter[n+1], blnsstruct[n+1];

  strncpy(beadletter, "BBBBBBBBBNNNLBLBLBLBNNNBBBBBBBBBNNNLBLBLBLBNNNBBBBBBBBBNNNLBLBLBLBLBL", n+1);
  strncpy(blnsstruct, "EEEEEEETTTTEEEEEEETTTTEEEEEEEETTTTEEEEEEETTTTEEEEEEEETTTTEEEEEEEEEEEE", n+1);


  m_bln_toolbox.get_param_arrays(beadletter, blnsstruct, ljrep_bln, ljatt_bln, a_bln, b_bln, c_bln, d_bln);

  // Chain conformation variables
  double q[3*n], dot_prod[3][n]; // maps to Fortran dot_prod(n,3)
  double x[n], y[n], z[n];
  double xr[n][n], yr[n][n], zr[n][n], radii[n][n];
  double dist_prev[n], x_prod[n], bond_angle[n], tor_angle[n];
  double costor[n], sinbond[n];
  double dfac[n];

  // Assign extended chain coordinates
  double myga_ic[3*n];

  m_bln_toolbox.get_randombln(n, myga_ic, q);

  //!ATTENTION internal coords
  std::vector<double> coords;

  //convert myga_ic to vector to match constructor of Sample_rep
  // std::cout<< "New sample "<<generated_points.size()<<" of internal coords: ";
  for(unsigned i = 0; i < 3*n; i++ ) { 
    // coords.push_back(myga_ic[i]);
    coords.push_back(q[i]);
    // std::cout<<coords[i]<< " " ;
  }
  //  std::cout<<std::endl;
  Sample_rep* p = new Sample_rep(3*n, coords.begin(),coords.end());

  generated_points.push_back(p);
  return generated_points.back();
  }


  void remove_last_sample(){
    delete generated_points.back();
    generated_points.pop_back();
  }
  // returns the extended sample of qnear: qext; 
  Sample_rep* get_next_sample_moveset(const Sample_rep* qnear, const Sample_rep*  qrand, double delta)
  {

    // std::cout<<"Getting new sample: "<<std::endl;
    assert(qnear->get_point().dimension() == qrand->get_point().dimension() );
  
    unsigned nb_atoms = qrand->get_point().dimension()/3 ;
    //double qnear_int[3*nb_atoms],qnear_cart[3*nb_atoms], q_int[3*nb_atoms],qext_int[3*nb_atoms];
    double qnear_arr[3*nb_atoms];

    //the sample and its coordinates
    Sample_rep* qext ;
    std::vector<double> coords;
   
    //transform coords in appropriate format in order to perform uniform displace
    for ( unsigned i = 0; i < qnear->dimension();i++ ) qnear_arr[i] = qnear->cartesian(i); 

    //q_cart is the sample in cartesian coords
    //  convert_int_to_cartesian(qnear_int,qnear_cart);
    //displace q_cart
    //coord intern
    //  m_mc_toolbox.uniform_displace(delta, qnear_cart, nb_atoms);
    //
    m_mc_toolbox.uniform_displace(delta, qnear_arr, nb_atoms);


    // std::cout<<"Sample perturbed cartesian: ";

    // for ( unsigned i = 0; i < 3*nb_atoms;i++ ){ std::cout<< qnear_cart[i]<<" "<<std::endl;}

    //reconvert to internal coordinates
    // convert_cartesian_to_int(qext_int,qnear_cart);

    //   std::cout<<"Sample perturbed internal: ";
    //   for ( unsigned i = 0; i < 3*nb_atoms;i++ ){ std::cout<< qext_int[i]<<" "<<std::endl;}
    // assert(0);
    //reconvert to match constructor of point_d
    for ( unsigned i = 0; i < 3*nb_atoms;i++ ){ coords.push_back(qnear_arr[i]) ;// std::cout<<coords[i]<<" "<<qnear->cartesian(i) <<"&";
    }
    
    //create the sample
    qext = new Sample_rep(3*nb_atoms, coords.begin(), coords.end());
    generated_points.push_back(qext);
    //only testing the distance
    //Euclidean_distance dist;
    //std::cout<<"Distance q_ext to q_near:"<<dist(qext, qnear)<<std::endl;
    return generated_points.back();
  }
};

struct BLN_energy_evaluator{

  static CGAL::Timer s_timer;

  static BLN_toolbox bln_toolbox;
  static const int n = NATOMS;

  // Set up the molecule and forcefield
  static double ljrep_bln[n][n];
  static double ljatt_bln[n][n];
  static double a_bln[n], b_bln[n], c_bln[n], d_bln[n];
  static char beadletter[n+1], blnsstruct[n+1];
  
  // Chain conformation variables
  static double myga_ic[3*n], dot_prod[3][n],q[3*n]; // maps to Fortran dot_prod(n,3)
  static double x[n], y[n], z[n];
  static double xr[n][n], yr[n][n], zr[n][n], radii[n][n];
  static double x_prod[n], bond_angle[n], tor_angle[n];
  static double costor[n], sinbond[n];
  static double dfac[n];
  static double dist_prev[n];
     
     // Calculate energy
  const static double rk_r = 231.2;
  const static double rk_theta = 20.0;

  static double myga_ic_test[3*n];
  
  double operator()(const Sample_rep* p){
    s_timer.start();
     bln_toolbox.get_param_arrays(beadletter, blnsstruct, ljrep_bln, ljatt_bln, a_bln, b_bln, c_bln, d_bln);

     //fill in the array of coordinates (internal)
     for(unsigned i = 0; i < 3*n; i++ ) q[i] = p->cartesian(i);


     // switch to cartesian coords myga_ic => q

     //   bln_toolbox.get_cart_from_ic(myga_ic, q, n);

     // switch back to internal; ATTENTION! this is needed because myga_ic does not contain info needed for energy calc(e. g. costor, etc)

     bln_toolbox.get_int_coords(q, a_bln, b_bln, c_bln, d_bln, dfac, x, y, z, xr, yr, zr, dot_prod, x_prod, dist_prev, bond_angle, tor_angle, radii, costor, sinbond);


     // recombine the arrays to recover myga_ic
     // bln_toolbox.combine_ic_arrays(dist_prev, bond_angle, tor_angle, myga_ic_test, n);
     // test if they match
     //for (unsigned i=0; i< 3*n; i++) 
       // std::cout<<"COORD "<<i<<" initial: "<<myga_ic[i]<<" & after: "<<myga_ic_test[i]<<std::endl;

     double energy;
     //retrieve the energy: internal coords needed
     bln_toolbox.get_energy(bond_angle, tor_angle, radii, costor, ljrep_bln, ljatt_bln, a_bln, b_bln, c_bln, d_bln, rk_r, rk_theta, energy);
     //std::cout << "Energy is " << energy << "\n";

     s_timer.stop();
    return energy;
  }
};

CGAL::Timer BLN_energy_evaluator::s_timer;
BLN_toolbox BLN_energy_evaluator::bln_toolbox;
double BLN_energy_evaluator::ljrep_bln[BLN_energy_evaluator::n][BLN_energy_evaluator::n];
double BLN_energy_evaluator::ljatt_bln[BLN_energy_evaluator::n][BLN_energy_evaluator::n];
double BLN_energy_evaluator::a_bln[BLN_energy_evaluator::n];
double BLN_energy_evaluator::b_bln[BLN_energy_evaluator::n];
double BLN_energy_evaluator::c_bln[BLN_energy_evaluator::n];
double BLN_energy_evaluator::d_bln[BLN_energy_evaluator::n];
char BLN_energy_evaluator::beadletter[BLN_energy_evaluator::n+1] = "BBBBBBBBBNNNLBLBLBLBNNNBBBBBBBBBNNNLBLBLBLBNNNBBBBBBBBBNNNLBLBLBLBLBL";
char BLN_energy_evaluator::blnsstruct[BLN_energy_evaluator::n+1] = "EEEEEEETTTTEEEEEEETTTTEEEEEEEETTTTEEEEEEETTTTEEEEEEEETTTTEEEEEEEEEEEE";
double BLN_energy_evaluator::myga_ic[3*BLN_energy_evaluator::n]; 
double BLN_energy_evaluator::dot_prod[3][BLN_energy_evaluator::n];
double BLN_energy_evaluator::q[3*BLN_energy_evaluator::n]; // maps to Fortran dot_prod(n,3)
double BLN_energy_evaluator::x[BLN_energy_evaluator::n]; 
double BLN_energy_evaluator::y[BLN_energy_evaluator::n]; 
double BLN_energy_evaluator::z[BLN_energy_evaluator::n];
double BLN_energy_evaluator::xr[BLN_energy_evaluator::n][BLN_energy_evaluator::n]; 
double BLN_energy_evaluator::yr[BLN_energy_evaluator::n][BLN_energy_evaluator::n]; 
double BLN_energy_evaluator::zr[BLN_energy_evaluator::n][BLN_energy_evaluator::n]; 
double BLN_energy_evaluator::radii[BLN_energy_evaluator::n][BLN_energy_evaluator::n];
double BLN_energy_evaluator::x_prod[BLN_energy_evaluator::n]; 
double BLN_energy_evaluator::bond_angle[BLN_energy_evaluator::n]; 
double BLN_energy_evaluator::tor_angle[BLN_energy_evaluator::n];
double BLN_energy_evaluator::costor[BLN_energy_evaluator::n]; 
double BLN_energy_evaluator::sinbond[BLN_energy_evaluator::n];
double BLN_energy_evaluator::dfac[BLN_energy_evaluator::n];
double BLN_energy_evaluator::dist_prev[BLN_energy_evaluator::n];


//typedef CADS::T_K_nearest_neighbour_query_with_LAESA<Sample_rep;Lrmsd_distance>   NNG_query;
typedef CADS::T_Nearest_neighbour_query_with_rtree<Sample_rep_wrapper,Euclidean_distance>   NNG_query;

typedef T_TRRT_sampler_traits<BLN_sample_generator, NNG_query, BLN_energy_evaluator> TRRT_sampler_traits;
typedef T_TRRT_sampler_manager<TRRT_sampler_traits>  TRRT_sampler_manager;

int main(int argc, char *argv[])
{
  TRRT_sampler_manager app;
  app.parse_command_line(argc, argv);
  app.run_application();
  std::cout << NNG_query::s_timer_query.time() << " seconds were spent in searching a nearest neighbor" << std::endl;
  std::cout << NNG_query::s_timer_insert.time() << " seconds were spent in inserting a node in the rtree" << std::endl;
  std::cout << BLN_energy_evaluator::s_timer.time() << " seconds were spent in energy calculations" << std::endl;

  app.make_compare_distances<Lrmsd_distance>();
  app.dump_tree_xml();
  app.dump_tree_histograms <Lrmsd_distance> ();
  return 0;
}
