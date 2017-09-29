#include <SBL/CSB/Real_value_function_minimizer_LBFGS.hpp>
#include <SBL/Models/Conformation_traits_vector.hpp>

#include <map>
#include <iostream>
#include <fstream>
#include <chrono>


typedef std::vector<double> Point;

class Energy_evaluator
{
public:  
  double operator()(const Point& p)const
  {
    double e = 0;
    for(std::size_t i = 0; i < 2; i++)
      e += p[i]*p[i];
    return e;
  }
};

class Gradient_evaluator
{
public:  
  void operator()(const Point& p, Point& G)const
  {
    G.reserve(p.size());
    G.resize(p.size());
    for(std::size_t i = 0; i < 2; i++)
      G[i] = 2*p[i];
  }
};

typedef SBL::CSB::T_Real_value_function_minimizer_LBFGS
<Point, Energy_evaluator, Gradient_evaluator>                Quencher;

int main(int argv, char** argc){

  if(argv < 2)
    return -1;

  Point* p = new Point();
  for(std::size_t i = 1; i < 3; i++)
    p->push_back(atof(argc[i]));
  Quencher quencher;
  std::pair<bool, Point*> res = quencher(p);
  if(res.first)
    std::cout << *res.second << std::endl;

  unsigned nb_repeat = 1000;
  auto start = std::chrono::steady_clock::now();
  for(std::size_t j = 0; j < nb_repeat; j++){
    std::pair<bool, Point*> res = quencher(p);
  }
  auto finish = std::chrono::steady_clock::now();
  double elapsed_seconds = std::chrono::duration_cast<std::chrono::duration<double> >(finish - start).count();
  std::cout << "average time: " << elapsed_seconds/nb_repeat << "s" << std::endl;
  
  delete p;
  return 0;
 
}
