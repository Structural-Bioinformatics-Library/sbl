#include "ABS-core/CADS/Nearest_neighbour_query_with_LAESA.hpp"
#include <CGAL/Cartesian_d.h>
#include <ABS-models/Serialized_point_d.hpp>
#include <ABS-core/CSB/TRRT_sampler.hpp>
// #include <string>
#include <iostream>
#include <fstream>
#include "Forest_embedder.hpp"
#include "Eps_graph_displayer.hpp"
#include <stdlib.h>     /* srand, rand */
#include <time.h> 


typedef CGAL::Cartesian_d<double>          Kernel_d; 

typedef T_Serialized_point_d<Kernel_d>     Point_d;
typedef Kernel_d::Squared_distance_d    Squared_distance;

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

typedef CADS::T_K_nearest_neighbour_query_with_LAESA<Point_d, Euclidean_distance>   NNG_query;

struct Himmelblau_evaluator{

  double operator()(const Point_d* p)const{

    return pow((*p)[0]*(*p)[0]+(*p)[1]-11,2) + pow((*p)[0]+(*p)[1]*(*p)[1]-7,2);
  }
};

struct Constant_evaluator{

  double operator()(const Point_d* p)const{

    return 1;
  }
};

struct Sample_generator{
  
  std::vector<Point_d*> generated_points;

  Sample_generator() {srand (time(NULL));}
  ~Sample_generator()
  {
    for(unsigned i = 0; i < generated_points.size(); i++)
      delete generated_points[i];
    generated_points.clear();
  }
  Point_d* get_next_sample(){
    
    int max = 10;
int min = -10; double x,y;
if (generated_points.size() == 0){
  x = 0;

 y = 0;}
 else{
      x =  min + static_cast <float> (rand()) /( static_cast <float> (RAND_MAX/(max-min)));
      y =  min + static_cast <float> (rand()) /( static_cast <float> (RAND_MAX/(max-min)));}

    std::vector<double> coords;
    coords.push_back(x);  coords.push_back(y);
    Point_d* p = new Point_d(2, coords.begin(),coords.end());
    generated_points.push_back(p);
    //    std::cout<<"Point generation:"<<*p<<std::endl;
    return p;
  }
};

typedef T_RRT_sampler<Point_d,Sample_generator,Himmelblau_evaluator,NNG_query> TRRT_sampler;

typedef T_Forest_with_roots_embedder<TRRT_sampler::Tree, TRRT_sampler::Vertex>         Forest_embedder;
typedef T_Eps_graph_displayer<Forest_embedder>                                         Eps_displayer;
int main(int argc, char *argv[])
{

unsigned nb_samples = atoi(argv[1]);

  NNG_query* query = new NNG_query(1);
  Euclidean_distance dist;
  query->init(dist);
  TRRT_sampler trrt(*query);
  trrt.run(nb_samples);
  std::string output_samples = "himmelblau_trrrt_1000.enl";
  std::ofstream out_samples(output_samples.c_str());

  Forest_embedder embedder(trrt.get_tree(), boost::vertices(trrt.get_tree()).first,  boost::vertices(trrt.get_tree()).second);
  std::ofstream out_eps("test.eps");
  Eps_displayer displayer(embedder, out_eps);
  //for each vertex v:

  // typename TRRT_sampler::Tree& tree = trrt.get_tree();
  typename TRRT_sampler::Vertex_iterator vit = boost::vertices(trrt.get_tree()).first, 
    vie = boost::vertices(trrt.get_tree()).second;
  for(; vit != vie; vit++)    displayer(*vit);

  typename TRRT_sampler::Edge_iterator eit = boost::edges(trrt.get_tree()).first, 
    eie = boost::edges(trrt.get_tree()).second;
  for(; eit != eie; eit++)  displayer(boost::source(*eit, trrt.get_tree()), boost::target(*eit, trrt.get_tree()));
    

  trrt.dump_samples(out_samples);
  delete query;
  return 0;
}
