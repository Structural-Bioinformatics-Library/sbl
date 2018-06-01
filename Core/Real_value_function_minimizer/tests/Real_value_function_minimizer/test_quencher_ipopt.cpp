#include <SBL/CSB/Real_value_function_minimizer_Ipopt.hpp>
#include <SBL/Models/Conformation_traits_vector.hpp>

#include <map>
#include <iostream>
#include <fstream>


typedef std::vector<double> Point;

class Energy_evaluator
{
public:  
  double operator()(double* p)const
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
  void operator()(double* p, double* G)const
  {
    for(std::size_t i = 0; i < 2; i++)
      G[i] = 2*p[i];
  }
};

typedef SBL::CSB::T_Real_value_function_minimizer_Ipopt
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

  delete p;
  return 0;
 
}
