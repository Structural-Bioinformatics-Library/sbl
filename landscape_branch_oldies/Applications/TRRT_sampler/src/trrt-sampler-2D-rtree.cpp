#include "TRRT_sampler_traits.hpp"
#include "TRRT_sampler_manager.hpp"

#include <CGAL/Cartesian_d.h>
#include <SBL/Models/Serialized_point_d.hpp>
#include <SBL/CADS/Nearest_neighbour_query_with_rtree.hpp>
typedef CGAL::Cartesian_d<double>          Kernel_d; 
typedef T_Serialized_point_d<Kernel_d>     Sample_rep;
typedef Kernel_d::Squared_distance_d      Squared_distance;

using namespace SBL;
using namespace Models;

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
      struct dimension<Sample_rep_wrapper>: boost::mpl::int_<2> {};
    }}}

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

struct Sample_generator{
  typedef T_Serialized_point_d<Kernel_d> Sample_rep;

protected:   
  int max_y;
  int min_y ;
  int max_x ;
  int min_x;

  Sample_rep* init_point;
  Euclidean_distance dist;
  std::vector<Sample_rep*> generated_points;
public:
  template<class InputIterator>
  Sample_generator(InputIterator begin, InputIterator end):
    init_point(NULL)
  {
    
    InputIterator it = begin;
    min_x =  it->first;
    max_x =  it->second;
    it++;
    min_y =  it->first;
    max_y =  it->second;
    
    srand (time(NULL));}
  ~Sample_generator()
  {
    for(unsigned i = 0; i < generated_points.size(); i++)
      delete generated_points[i];
    generated_points.clear();
    if(init_point != NULL)
      delete init_point;
  }
  void set_init_point(const Sample_rep& p){ if(init_point != NULL) delete init_point; init_point = new Sample_rep(p);}
  void remove_last_sample(){
    delete generated_points.back();
    generated_points.pop_back();
  }

  Sample_rep* get_next_sample(){
    
    double x,y;
    if (generated_points.size() == 0 && init_point != NULL)
      {
	generated_points.push_back(new Sample_rep(*init_point));
	return generated_points.back();
      }
    else{
      x =  min_x + static_cast <float> (rand()) /( static_cast <float> (RAND_MAX/(max_x-min_x)));
      y =  min_y + static_cast <float> (rand()) /( static_cast <float> (RAND_MAX/(max_y-min_y)));}

    std::vector<double> coords;
    coords.push_back(x);  coords.push_back(y);
    Sample_rep* p = new Sample_rep(2, coords.begin(),coords.end());
    generated_points.push_back(p);
    //    std::cout<<"Point generation:"<<*p<<std::endl;
    return p;
  }
  Sample_rep* get_next_sample_moveset(const Sample_rep* qnear, const Sample_rep*  qrand, double delta){
    assert(qnear->get_point().dimension() == qrand->get_point().dimension() );
    double distance = dist(qnear, qrand);
    assert(distance > 0);
    typename CGAL::Cartesian_d<double>::Vector_d v = (qrand->get_point()- qnear->get_point())/ (distance / delta);
    typename CGAL::Cartesian_d<double>::Point_d point_new = qnear->get_point() + v;
    
    generated_points.push_back(new Sample_rep(point_new.dimension(), point_new.cartesian_begin(), point_new.cartesian_end()));
    
    return generated_points.back();
  }

};


typedef ::CADS::T_Nearest_neighbour_query_with_rtree<Sample_rep_wrapper, Euclidean_distance>   NNG_query;

//height evaluator

struct Gauss6a_evaluator{


  static CGAL::Timer s_timer;
double operator()(const Sample_rep* p)const{
  s_timer.start();
  double x = p->get_point()[0];
  double y = p->get_point()[1];



  double gauss6a = 0.5000000000e-1 * exp(-0.5000000000e0 * pow(x - 0.250e2, 0.2e1) + 0.1666666666e0 * pow(y - 0.170e2, 0.2e1)) / 0.3141592654e1 - 0.4166666667e-1 * exp(-0.6250000000e-1 * pow(x - 0.250e2, 0.2e1) + 0.5000000000e-1 * pow(y - 0.10e2, 0.2e1)) / 0.3141592654e1 - 0.6250000000e-1 * exp(-0.5000000000e-1 * pow(x - 0.25e2, 0.2e1) + 0.6250000000e-1 * pow(y - 0.20e2, 0.2e1)) / 0.3141592654e1 - 0.1666666667e0 * exp(-0.5000000000e0 * pow(x - 0.20e2, 0.2e1) + 0.1666666666e0 * pow(y - 0.25e2, 0.2e1)) / 0.3141592654e1 + 0.8333333333e-1 * exp(-0.1666666666e0 * pow(x - 0.30e2, 0.2e1) + 0.2500000000e0 * pow(y - 0.19e2, 0.2e1)) / 0.3141592654e1 + 0.5000000000e-1 * exp(-0.1000000000e0 * pow(x - 0.20e2, 0.2e1) + 0.2500000000e0 * pow(y - 0.22e2, 0.2e1)) / 0.3141592654e1;




  // // double gauss6a = pow(10,3)*
  // double gauss6a =

  //   exp(-(double) (int) pow((double) (x - 25), (double) 2) / 0.2e1 + (double) (int) pow((double) (y - 17), (double) 2) / 0.6e1) / 0.3141592654e1 / 0.20e2 -
  //   exp(-(double) (int) pow((double) (x - 25), (double) 2) / 0.16e2 + (double) (int) pow((double) (y - 10), (double) 2) / 0.20e2) / 0.3141592654e1 / 0.24e2 - 
  //   exp(-(double) (int) pow((double) (x - 25), (double) 2) / 0.20e2 + (double) (int) pow((double) (y - 20), (double) 2) / 0.16e2) / 0.3141592654e1 / 0.16e2 - 
  //   exp(-(double) (int) pow((double) (x - 20), (double) 2) / 0.2e1 + (double) (int) pow((double) (y - 25), (double) 2) / 0.6e1) / 0.3141592654e1 / 0.6e1 + 
  //   exp(-(double) (int) pow((double) (x - 30), (double) 2) / 0.6e1 + (double) (int) pow((double) (y - 19), (double) 2) / 0.4e1) / 0.3141592654e1 / 0.12e2 + 
  //   exp(-(double) (int) pow((double) (x - 20), (double) 2) / 0.10e2 + (double) (int) pow((double) (y - 22), (double) 2) / 0.4e1) / 0.3141592654e1 / 0.20e2;
  // std::cout<<"Evaluator energy: "<<gauss6a<<" "<<x<<" "<<y<<std::endl;
  s_timer.stop();
  return gauss6a;
}
};
CGAL::Timer Gauss6a_evaluator::s_timer;

struct Himmelblau_evaluator{

  double operator()(const Sample_rep* p)const{

    return pow((*p)[0]*(*p)[0]+(*p)[1]-11,2) + pow((*p)[0]+(*p)[1]*(*p)[1]-7,2);
  }
};

struct Constant_evaluator{

  double operator()(const Sample_rep* p)const{

    return 1;
  }
};

typedef Gauss6a_evaluator Evaluator;
//typedef Himmelblau_evaluator Evaluator;
// typedef Constant_evaluator Evaluator;

typedef T_TRRT_sampler_traits<Sample_generator, NNG_query, Evaluator> TRRT_sampler_traits;
typedef T_TRRT_sampler_manager<TRRT_sampler_traits>  TRRT_sampler_manager;

int main(int argc, char *argv[])
{
  TRRT_sampler_manager app;
  app.parse_command_line(argc, argv);
  app.run_application();
  std::cout << NNG_query::s_timer_query.time() << " seconds were spent in searching a nearest neighbor" << std::endl;
  std::cout << NNG_query::s_timer_insert.time() << " seconds were spent in inserting a node in the rtree" << std::endl;
  std::cout << Evaluator::s_timer.time() << " seconds were spent in energy calculations" << std::endl;
  app.dump_tree_eps();
  app.make_compare_distances<Euclidean_distance>();
  app.dump_tree_xml();

  return 0;
}
