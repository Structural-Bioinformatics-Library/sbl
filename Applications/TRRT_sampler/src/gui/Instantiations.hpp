#include "TRRT_sampler_traits.hpp"
#include <CGAL/Cartesian_d.h>
#include <ABS-models/Serialized_point_d.hpp>
#include "ABS-core/CADS/Nearest_neighbour_query_with_rtree.hpp"
#include "ABS-core/CADS/Nearest_neighbour_query_with_LAESA.hpp"

typedef CGAL::Cartesian_d<double>          Kernel_d; 
typedef T_Serialized_point_d<Kernel_d>     Sample_rep;
typedef Kernel_d::Squared_distance_d      Squared_distance;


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


//typedef CADS::T_Nearest_neighbour_query_with_rtree<Sample_rep_wrapper, Euclidean_distance>   NNG_query;
typedef CADS::T_K_nearest_neighbour_query_with_LAESA<Sample_rep, Euclidean_distance>   NNG_query;

//height evaluator

struct Gauss6a_evaluator{

double operator()(const Sample_rep* p)const{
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
  return gauss6a;
}
};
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

template <class TRRTSamplerTraits>
struct T_Is_lower_vertex
{

  //Attributes

private:

  const typename TRRTSamplerTraits::TRRT_sampler::Tree* m_tree;

  typename TRRTSamplerTraits::Height_evaluator          m_height;

  //Constructors
  
public:

  T_Is_lower_vertex
  (const typename TRRTSamplerTraits::TRRT_sampler::Tree& tree)
    : m_tree(&tree)
  {
  }

  bool operator()(typename TRRTSamplerTraits::TRRT_sampler::Traits::vertex_descriptor u,
		  typename TRRTSamplerTraits::TRRT_sampler::Traits::vertex_descriptor v)const
  {
    assert(this->m_tree != NULL);
    return this->m_height((*this->m_tree)[u].sample) < this->m_height((*this->m_tree)[v].sample);
  }

};

template <class TRRTSamplerTraits>
struct T_Get_embedding
{

  //Attributes

private:

  const typename TRRTSamplerTraits::TRRT_sampler::Tree* m_tree;
  
  double                                                m_normalized_energy;

  typename TRRTSamplerTraits::Height_evaluator          m_height;

  //Constructors
  
public:

  T_Get_embedding
  (const typename TRRTSamplerTraits::TRRT_sampler::Tree& tree)
    : m_tree(&tree),
      m_normalized_energy(1)
  {
  }

  //Accessors

public:

  void set_normalized_energy(double d)
  {
    this->m_normalized_energy =  d;
  }

public:

  double operator()(const Sample_rep* sample, unsigned i)const
  {
    assert(sample->dimension() == 2 || sample->dimension() == 3);
    switch(i)
      {
      case 0:
	return (*sample)[0];
      case 1: 
	return (*sample)[1];
      case 2: 
	return (sample->dimension() == 2) ? 
	  this->m_height(sample)/this->m_normalized_energy :
	(*sample)[2];
      }
  }

  double operator()(typename TRRTSamplerTraits::TRRT_sampler::Traits::vertex_descriptor v, unsigned i)const
  {
    assert(this->m_tree != NULL);
    assert(i <= (*this->m_tree)[v].sample->dimension());
    return (*this)((*this->m_tree)[v].sample, i);
  }

  double operator()(typename TRRTSamplerTraits::TRRT_sampler::Traits::edge_descriptor e, unsigned i, bool is_source)const
  {
    assert(this->m_tree != NULL);

    if(is_source)
      return (*this)(boost::source(e, *this->m_tree), i);
    else
      return (*this)(boost::target(e, *this->m_tree), i);
  }

};

typedef T_TRRT_sampler_traits<Sample_generator, NNG_query, Himmelblau_evaluator>  TRRT_sampler_traits_himmelblau;
typedef T_Is_lower_vertex<TRRT_sampler_traits_himmelblau> Is_lower_vertex_himmelblau;
typedef T_Get_embedding<TRRT_sampler_traits_himmelblau> Get_embedding_himmelblau;


typedef T_TRRT_sampler_traits<Sample_generator, NNG_query, Gauss6a_evaluator>  TRRT_sampler_traits_gaussian_6;
typedef T_Is_lower_vertex<TRRT_sampler_traits_gaussian_6> Is_lower_vertex_gaussian_6;
typedef T_Get_embedding<TRRT_sampler_traits_gaussian_6> Get_embedding_gaussian_6;

typedef T_TRRT_sampler_traits<Sample_generator, NNG_query, Constant_evaluator>  TRRT_sampler_traits_constant;
typedef T_Is_lower_vertex<TRRT_sampler_traits_constant> Is_lower_vertex_constant;
typedef T_Get_embedding<TRRT_sampler_traits_constant> Get_embedding_constant;
