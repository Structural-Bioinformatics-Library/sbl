#include <SBL/Models/BLN_conformation.hpp>
#include "BLN_cfortran/BLN_toolbox.hpp"
// #include "ABS-core/CADS/ANN_in_metric_space_LAESA.hpp"
#include <SBL/CADS/ANN_metric_space_proximity_tree.hpp>
#include <SBL/CADS/ANN_meta.hpp>
#include <SBL/CADS/ANN_FLANN_wrapper.hpp>
#include "lrmsd.h"
#include "BLN_cfortran/MC_toolbox.hpp"
#include "TRRT_sampler_traits.hpp"
#include "TRRT_sampler_manager.hpp"
#include <CGAL/Cartesian_d.h>
#include <CGAL/Cartesian.h>
#include "optimization/Spherical_optimization_algo.hpp"
#include "optimization/Unconstrained_optimization_algo.hpp"


using namespace SBL;
using namespace SBL::CADS;
using namespace ::CADS;


typedef CGAL::Cartesian_d<double>          Kernel_d; 

typedef T_BLN_conformation<Kernel_d>      Sample_rep; 
typedef Kernel_d::Squared_distance_d      Squared_distance;

struct Get_point_from_sample
{
  inline flann::Matrix<double> operator()(Sample_rep* p)const
  {
    flann::Matrix<double> M(new double[p->dimension()], 1, p->dimension());
    for(unsigned i = 0; i < p->dimension(); i++)
      M[0][i] = (*p)[i];
    return M;
  }
  template <class InputIterator>
  inline flann::Matrix<double> operator()(InputIterator begin, InputIterator end)const
  {
    flann::Matrix<double> M(new double[std::distance(begin, end)*begin->dimension()], std::distance(begin, end), begin->dimension());
    unsigned i = 0;
    for(InputIterator it = begin; it != end; it++, i++)
      for(unsigned j = 0; j < (*it).dimension(); j++)
	M[i][j] = (*it)[j];
    return M;
  }
};         

struct Euclidean_distance
{

  typedef Squared_distance::FT FT;
  typedef Sample_rep*          Point;
  typedef FT                   ElementType;
  typedef FT                   ResultType;
  typedef bool                 is_kdtree_distance;

private:
  Squared_distance m_squared_distance;

  
public:
  inline double operator()(Sample_rep& p, Sample_rep& q)const
  {
    return CGAL::sqrt(this->m_squared_distance(p.get_point(), q.get_point()));
  }
  inline double operator()(Sample_rep* p, Sample_rep* q)const
  {
    return (*this)(*p, *q);
  }
  template <class U, class V>
  inline ResultType accum_dist(const U& a, const V& b, std::size_t)const
  {
    return (a-b)*(a-b);
  }
  template <class Iterator1, class Iterator2>
  inline ResultType operator()(Iterator1 a, Iterator2 b, std::size_t size, ResultType worst_dist = -1)const
  {
    ResultType res = 0;
    for(unsigned i = 0; i < size; i++, a++, b++)
      res += this->accum_dist(*a, *b, size);
    return res;
  }
};                          

struct Lrmsd_distance{
public:

  typedef Kernel_d::FT                                             NT;
  typedef Kernel_d::FT                                             FT;
  typedef typename CGAL::Cartesian<NT>                             Kernel_3;
  typedef typename Kernel_3::Point_3                               Point_3;
  typedef std::list<Point_3>                                       Point_3_list;
  typedef T_lRMSD<Kernel_d,Point_3_list,Kernel_3>                  L_rmsd;

  
  L_rmsd lrmsd;
  //computes the lrmsd distance btw to samples
  NT operator()(Sample_rep& p1, Sample_rep& p2)const{

    Point_3_list struct_3n1, struct_3n2;
    
    for( unsigned int i=0; i < p1.dimension(); i+=3)
      struct_3n1.push_back(Point_3(p1.cartesian(i),p1.cartesian(i+1),p2.cartesian(i+2)));

    for( unsigned int i=0; i < p2.dimension(); i+=3)
      struct_3n2.push_back(Point_3(p2.cartesian(i),p2.cartesian(i+1),p2.cartesian(i+2))); 

    return lrmsd(struct_3n1,struct_3n2);
  }
  NT operator()(Sample_rep* p1, Sample_rep* p2)const{
    return (*this)(*p1, *p2);
  }
};

struct BLN_sample_generator{

  typedef T_BLN_conformation<Kernel_d>      Sample_rep;                                   

  std::vector<Sample_rep*> generated_points;
  Sample_rep*              init_point;
  const static int n = NATOMS;

protected: 
  //an instance of BLN toolbox, (BLN.cpp wrapped in a class)
  BLN_toolbox m_bln_toolbox;
  //an instance of MC toolbox, (MC.cpp wrapped in a class)
  MC_toolbox m_mc_toolbox;
  Euclidean_distance dist;

  unsigned nb_failed_optimizations;


public:


  //ar temporary! dummy constructor and set init point for compatibility with the 2d
  template<class InputIterator>
  BLN_sample_generator(InputIterator begin, InputIterator end):init_point(NULL){}

  BLN_sample_generator():init_point(NULL) {
    //initialize the random generator
    nb_failed_optimizations = 0;
  }
  ~BLN_sample_generator()
  {
    //std::cout << "Warning deleting generator" << std::endl;
    for(unsigned i = 0; i < generated_points.size(); i++)
      delete generated_points[i];
    generated_points.clear();
    if(init_point != NULL)
      delete init_point;
  }
  void set_init_point(Sample_rep& p){
    if(init_point != NULL)
      delete init_point;
    init_point = new Sample_rep(p);

  }


  //converts the internal coords myga_ic(input) into cartesian coords q(ouput)
  // void convert_int_to_cartesian(double myga_ic[], double q[]){
    
  // const int n = NATOMS;

  // // set up the molecule and forcefield
  // double ljrep_bln[n][n], ljatt_bln[n][n];
  // double a_bln[n], b_bln[n], c_bln[n], d_bln[n];
  // char beadletter[n+1], blnsstruct[n+1];

  // strncpy(beadletter, "BBBBBBBBBNNNLBLBLBLBNNNBBBBBBBBBNNNLBLBLBLBNNNBBBBBBBBBNNNLBLBLBLBLBL", n+1);
  // strncpy(blnsstruct, "EEEEEEETTTTEEEEEEETTTTEEEEEEEETTTTEEEEEEETTTTEEEEEEEETTTTEEEEEEEEEEEE", n+1);


  // m_bln_toolbox.get_param_arrays(beadletter, blnsstruct, ljrep_bln, ljatt_bln, a_bln, b_bln, c_bln, d_bln);

  // m_bln_toolbox.get_cart_from_ic(myga_ic, q,

  // //converts the cartesian coords q(input) to internal coords myga_ic(output) 

  // void convert_cartesian_to_int(double myga_ic[], double q[]){
    

  // const int n = NATOMS;

  // // Set up the molecule and forcefield
  // double ljrep_bln[n][n], ljatt_bln[n][n];
  // double a_bln[n], b_bln[n], c_bln[n], d_bln[n];
  // char beadletter[n+1], blnsstruct[n+1];
  // double dot_prod[3][n]; // maps to Fortran dot_prod(n,3)
  // double x[n], y[n], z[n];
  // double xr[n][n], yr[n][n], zr[n][n], radii[n][n];
  // double dist_prev[n], x_prod[n], bond_angle[n], tor_angle[n];
  // double costor[n], sinbond[n];
  // double dfac[n];
  // strncpy(beadletter, "BBBBBBBBBNNNLBLBLBLBNNNBBBBBBBBBNNNLBLBLBLBNNNBBBBBBBBBNNNLBLBLBLBLBL", n+1);
  // strncpy(blnsstruct, "EEEEEEETTTTEEEEEEETTTTEEEEEEEETTTTEEEEEEETTTTEEEEEEEETTTTEEEEEEEEEEEE", n+1);


  // m_bln_toolbox.get_param_arrays(beadletter, blnsstruct, ljrep_bln, ljatt_bln, a_bln, b_bln, c_bln, d_bln);
  // // std::cout<<"Cartesian" ;
  // // for (unsigned i =0; i< 3*n; i++) std::cout<<q[i]<<" " ;
  // // std::cout<<std::endl;
  // m_bln_toolbox.get_int_coords(q, a_bln, b_bln, c_bln, d_bln, dfac, x, y, z, xr, yr, zr, dot_prod, x_prod, dist_prev, bond_angle, tor_angle, radii, costor, sinbond);
  
  // m_bln_toolbox.combine_ic_arrays(dist_prev, bond_angle, tor_angle, myga_ic,n);
  // }

  void remove_last_sample(){
    delete generated_points.back();
    generated_points.pop_back();
  }
  //returns a new random sample
  Sample_rep* get_next_sample(){


    if (generated_points.size() == 0 && init_point != NULL)
      {
	generated_points.push_back(new Sample_rep(*init_point));
	return generated_points.back();
      }

  // cartesian coords
  double q[3*n];

  // internal coords
  double myga_ic[3*n];
  
  m_bln_toolbox.get_randombln(myga_ic, q);

  std::vector<double> coords;

  for(unsigned i = 0; i < 3*n; i++ ) { 
    coords.push_back(q[i]);
  }
  
  Sample_rep* p = new Sample_rep(3*n, coords.begin(),coords.end());

  if (generated_points.size() == 0 && init_point == NULL) {
   Sample_rep* q = get_quenched_sample(p);

  }

  else  generated_points.push_back(p);
  return generated_points.back();
  }

  Sample_rep* get_next_sample_moveset_i(Sample_rep* qnear, Sample_rep*  qrand, double delta){
    assert(qnear->get_point().dimension() == qrand->get_point().dimension() );
    double distance = dist(qnear, qrand);
    assert(distance > 0);
  typename CGAL::Cartesian_d<double>::Vector_d v = (qrand->get_point()- qnear->get_point())/ (distance / delta);
  typename CGAL::Cartesian_d<double>::Point_d point_new = qnear->get_point() + v;

  generated_points.push_back(new Sample_rep(point_new.dimension(), point_new.cartesian_begin(), point_new.cartesian_end()));

  //std::cout<<"Distance : "<<dist(generated_points.back(), qnear)<<" "<<dist(generated_points.back(), qrand)<<" "<<dist(qrand,qnear)<<std::endl;

  return generated_points.back();
  }
  
  // returns the extended sample of qnear: qext; 
  Sample_rep* get_next_sample_moveset_a(Sample_rep* qnear, Sample_rep*  qrand, double delta)
  {

    // std::cout<<"Getting new sample: "<<std::endl;
    assert(qnear->get_point().dimension() == qrand->get_point().dimension() );
  
    unsigned nb_atoms = qrand->get_point().dimension()/3 ;
    double qnear_arr[3*nb_atoms];

    //the sample and its coordinates
    Sample_rep* qext ;
    std::vector<double> coords;
   
    //transform coords in appropriate format in order to perform uniform displace
    for ( unsigned i = 0; i < qnear->dimension();i++ ) qnear_arr[i] = qnear->cartesian(i); 

    // double dist_prev[NATOMS];
    // double bond_angle[NATOMS];
    // double tor_angle[NATOMS];
    // double radii[NATOMS][NATOMS];
    // double costor[NATOMS];
    // m_bln_toolbox.get_int_coords(qnear_arr, dist_prev, bond_angle, tor_angle, radii, costor);

    // //  m_bln_toolbox.print_vec(dist_prev,"INITIAL");
    // //       double qtest[3*NATOMS];
    //  for ( unsigned i = 0; i < qnear->dimension();i++ ) qtest[i] = qnear->cartesian(i);
    m_mc_toolbox.uniform_displace(delta, qnear_arr, nb_atoms);

    //  m_bln_toolbox.get_int_coords(qnear_arr, dist_prev, bond_angle, tor_angle, radii, costor);
    
    // m_bln_toolbox.print_vec(dist_prev,"DISPLACED");

    // m_mc_toolbox.uniform_displace(delta, qtest, nb_atoms);

    //m_bln_toolbox.get_int_coords(qtest, dist_prev, bond_angle, tor_angle, radii, costor);

    // m_bln_toolbox.print_vec(dist_prev,"DISPLACED 2");


    //reconvert to match constructor of point_d
    for ( unsigned i = 0; i < 3*nb_atoms;i++ ){ coords.push_back(qnear_arr[i]) ;// std::cout<<coords[i]<<" "<<qnear->cartesian(i) <<"&";
    }
    
    //create the sample
    qext = new Sample_rep(3*nb_atoms, coords.begin(), coords.end());
    generated_points.push_back(qext);
    //    std::cout<<"Distance : "<<dist(qext, qnear)<<std::endl;
    return generated_points.back();
  }
   Sample_rep* get_next_sample_moveset_g(Sample_rep* qnear, Sample_rep*  qrand, double delta)
  {

    // std::cout<<"Getting new sample: "<<std::endl;
    assert(qnear->get_point().dimension() == qrand->get_point().dimension() );
  
    unsigned nb_atoms = qrand->get_point().dimension()/3 ;
    double qnear_arr[3*nb_atoms];

    //the sample and its coordinates
    Sample_rep* qext ;
    std::vector<double> coords;
   
    //transform coords in appropriate format in order to perform uniform displace
    for ( unsigned i = 0; i < qnear->dimension();i++ ) qnear_arr[i] = qnear->cartesian(i); 

    m_mc_toolbox.uniform_displace_on_sphere(delta, qnear_arr, nb_atoms);
    //reconvert to match constructor of point_d
    for ( unsigned i = 0; i < 3*nb_atoms;i++ ){ coords.push_back(qnear_arr[i]) ;// std::cout<<coords[i]<<" "<<qnear->cartesian(i) <<"&";
    }
    
    //create the sample
    qext = new Sample_rep(3*nb_atoms, coords.begin(), coords.end());
    generated_points.push_back(qext);
    //    std::cout<<"Distance : "<<dist(qext, qnear)<<std::endl;
    
    return generated_points.back();
  }
  Sample_rep* get_next_sample_moveset_ipopt(Sample_rep* qnear, Sample_rep*  qrand, double delta)
  {

    assert(qnear->get_point().dimension() == qrand->get_point().dimension() );
  
    unsigned nb_atoms = qrand->get_point().dimension()/3 ;
    double qnear_arr[3*nb_atoms];
    double qext_arr[3*nb_atoms];
    double* qsol_arr;

    //the sample and its coordinates
    Sample_rep* qext ;
    std::vector<double> coords;
    
    //transform coords in appropriate format in order to perform uniform displace
    for ( unsigned i = 0; i < qnear->dimension();i++ ) {
      qnear_arr[i] = qnear->cartesian(i); 
      //initialization of q ext
      qext_arr[i]= qnear->cartesian(i); 
    }
    
    m_mc_toolbox.uniform_displace_on_sphere(delta, qext_arr, nb_atoms);
    
    Spherical_optimization_algo spherical_optimize;
    
    qsol_arr = spherical_optimize(delta, qnear_arr, qext_arr);

    if (qsol_arr != NULL) 

    //reconvert to match constructor of point_d
      for ( unsigned i = 0; i < 3*nb_atoms;i++ ){ coords.push_back(qsol_arr[i]); }
    
    else {
      for ( unsigned i = 0; i < 3*nb_atoms;i++ ) {
	coords.push_back(qext_arr[i]);
	nb_failed_optimizations++;
      }
    }
    //create the sample
    qext = new Sample_rep(3*nb_atoms, coords.begin(), coords.end());
    generated_points.push_back(qext);

    // std::cout<<"Distance : "<<dist(qext, qnear)<<std::endl;
    
    return generated_points.back();
  }

Sample_rep* get_quenched_sample(Sample_rep* q)
  {
  
    unsigned nb_atoms = q->get_point().dimension()/3 ;
    double q_arr[3*nb_atoms];
    double* qsol_arr;

    //the sample and its coordinates
    Sample_rep* q_quenched ;
    std::vector<double> coords;
    
    //transform coords in appropriate format in order to perform uniform displace
    for ( unsigned i = 0; i < q->dimension();i++ ) {
      q_arr[i] = q->cartesian(i); 
    }
        
    Unconstrained_optimization_algo quench;
    
    qsol_arr = quench(q_arr);
    

    if (qsol_arr != NULL) {

    //reconvert to match constructor of point_d
      for ( unsigned i = 0; i < 3*nb_atoms;i++ ){ coords.push_back(qsol_arr[i]); }
    
    q_quenched = new Sample_rep(3*nb_atoms, coords.begin(), coords.end());
    // std::cout << "Size of generated pts vector: "<<generated_points.size()<<" "<<generated_points.capacity()<<std::endl;
    generated_points.push_back(q_quenched);

    return generated_points.back();
    
    }

    else return NULL;    
  }

};


struct BLN_energy_evaluator{

  static BLN_toolbox bln_toolbox;
  
  // Chain conformation variables
  const static int n = NATOMS;
  // static double q[3*n]; 
  // static double radii[n][n];
  // static double dist_prev[n];
  // static double x_prod[n], bond_angle[n], tor_angle[n];
  // static double costor[n], sinbond[n];
     
  double q[3*n]; 
  double radii[n][n];
  double dist_prev[n];
  double x_prod[n], bond_angle[n], tor_angle[n];
  double costor[n], sinbond[n];
  // Calculate energy
  static const double rk_r = 231.2;
  static const double rk_theta = 20.0;

  
  double operator()(Sample_rep* p){


    //fill in the array of coordinates (internal)
    for(unsigned i = 0; i < 3*n; i++ ) q[i] = p->cartesian(i);

    //get the internal coordinates
    bln_toolbox.get_int_coords(q, dist_prev, bond_angle, tor_angle, radii, costor);

    // std::cout<<std::setprecision(20);
    //bln_toolbox.print_vec2(radii, "radii", n);
    //bln_toolbox.print_int_coords(dist_prev, bond_angle, tor_angle);
    //bln_toolbox.print_coords(q);

    double energy;
    //retrieve the energy: internal coords needed
    bln_toolbox.get_energy(bond_angle, tor_angle, radii, costor, rk_r, rk_theta, energy);
    // std::cout << "Energy is " << energy << "\n";
    return energy;
  }
};
BLN_toolbox BLN_energy_evaluator::bln_toolbox;


//typedef CADS::T_K_nearest_neighbour_query_with_LAESA<Sample_rep,Lrmsd_distance>   NNG_query;
//typedef CADS::T_ANN_in_metric_space_LAESA<Euclidean_distance, true>   NNG_query;
// typedef CADS::T_ANN_FLANN<Euclidean_distance, Get_point_from_sample>  NNG_query;
typedef SBL::CADS::T_ANN_metric_space_proximity_tree<Euclidean_distance>  ANN_proximity_tree;
typedef SBL::CADS::T_ANN_meta<ANN_proximity_tree>  NNG_query;


typedef T_TRRT_sampler_traits<BLN_sample_generator, NNG_query, BLN_energy_evaluator> TRRT_sampler_traits;

typedef T_TRRT_sampler_manager<TRRT_sampler_traits>  TRRT_sampler_manager;

typedef TRRT_sampler_traits::Energy_landscape_graph::NN_graph NN_graph;
typedef TRRT_sampler_traits::Energy_landscape_graph::NNG_vertex NNG_vertex;

struct Distance_for_NNG
{
  typedef NNG_vertex Point;
  typedef double     FT;
  typedef FT         ElementType;
  typedef FT         ResultType;
  typedef bool       is_kdtree_distance;

  const NN_graph* graph;
  inline Distance_for_NNG(const NN_graph* G = NULL) :graph(G){assert(graph!=NULL);}
  inline Distance_for_NNG(const Distance_for_NNG& other) :graph(other.graph){assert(graph!=NULL);}
  inline FT operator()(Point p, Point q)const
  {
    return Euclidean_distance()((*graph)[p].sample, (*graph)[q].sample);
  }
  inline FT operator()(Sample_rep* p, Sample_rep* q)const
  {
    return Euclidean_distance()(p, q);
  }
  template <class U, class V>
  inline ResultType accum_dist(const U& a, const V& b, std::size_t)const
  {
    return (a-b)*(a-b);
  }
  template <class Iterator1, class Iterator2>
  inline ResultType operator()(Iterator1 a, Iterator2 b, std::size_t size, ResultType worst_dist = -1)const
  {
    ResultType res = 0;
    for(unsigned i = 0; i < size; i++, a++, b++)
      res += this->accum_dist(*a, *b, size);
    return res;
  }
};


struct Get_point_from_NNG
{
  const NN_graph* graph;
  inline Get_point_from_NNG(const NN_graph* G = NULL) :graph(G){assert(G!=NULL);}
  inline flann::Matrix<double> operator()(NNG_vertex v)const
  {
    Sample_rep* p = (*graph)[v].sample;
    flann::Matrix<double> M(new double[p->dimension()], 1, p->dimension());
    for(unsigned i = 0; i < p->dimension(); i++)
      M[0][i] = (*p)[i];
    return M;
  }
  template <class InputIterator>
  inline flann::Matrix<double> operator()(InputIterator begin, InputIterator end)const
  {
    Sample_rep* p = (*graph)[*begin].sample;
    flann::Matrix<double> M(new double[std::distance(begin, end)*p->dimension()], std::distance(begin, end), p->dimension());
    unsigned i = 0;
    for(InputIterator it = begin; it != end; it++, i++)
      {
	Sample_rep* q = (*graph)[*it].sample;
	for(unsigned j = 0; j < q->dimension(); j++)
	  M[i][j] = (*q)[j];
      }
    return M;
  }
}; 

//typedef CADS::T_ANN_in_metric_space_LAESA<Distance_for_NNG>      NNG_query_for_tomato;
//typedef CADS::T_ANN_FLANN<Distance_for_NNG, Get_point_from_NNG>  NNG_query_for_tomato;
typedef SBL::CADS::T_ANN_metric_space_proximity_tree<Distance_for_NNG>  ANN_proximity_tree_for_tomato;
typedef SBL::CADS::T_ANN_meta<ANN_proximity_tree_for_tomato>  NNG_query_for_tomato;

int main(int argc, char *argv[])
{
  TRRT_sampler_manager app;
  app.parse_command_line(argc, argv);
  app.run_application();
  app.make_compare_distances<Lrmsd_distance>();
  app.dump_tree_histograms <Lrmsd_distance> ();
  if (app.with_run_tomato())
    app.run_tomato<NNG_query_for_tomato>();
  app.dump_tree_xml();
  return 0;
}
