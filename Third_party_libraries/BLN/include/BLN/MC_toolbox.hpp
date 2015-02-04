#ifndef _MC_TOOLBOX_HPP_
#define _MC_TOOLBOX_HPP_

// CHR Some Monte Carlo related functions (many adapted from pele)

//#define DEBUG
#define TESTING

#include <iostream>
#include <fstream>
#include <cstdlib>
#include <cmath>
#include <ctime>
  #include <assert.h>

#include "boost/random.hpp"
#include "boost/generator_iterator.hpp"
#include <boost/math/distributions/normal.hpp>

#include "boost/date_time/posix_time/posix_time.hpp"
class MC_toolbox{

typedef boost::mt19937 RNGType;

public:
RNGType* rng;

boost::uniform_real<>* distribution;
boost::normal_distribution<>* normal_distribution;

boost::variate_generator< RNGType, boost::uniform_real<> >*
    dice;
boost::variate_generator< RNGType, boost::normal_distribution<> >*
    dice_normal;

MC_toolbox(){
  boost::posix_time::time_duration diff = boost::posix_time::microsec_clock::local_time().time_of_day();

  rng = new RNGType(diff.total_microseconds());
  
  distribution = new boost::uniform_real<>(0,1);
  normal_distribution = new boost::normal_distribution<>(0.0, 1.0);
  
  dice = new boost::variate_generator< RNGType, boost::uniform_real<> >(*rng, *distribution);
  dice_normal =  new boost::variate_generator< RNGType, boost::normal_distribution<> >(*rng, *normal_distribution);
}
~MC_toolbox(){
delete(distribution);
delete(normal_distribution);

delete(rng);
delete(dice);
delete(dice_normal);

}
public:
double norm(double v[], int n=3)
{
  double ssq = 0.0;
  for (int i = 0; i < n; i++){
    ssq += v[i]*v[i];
  }
  return sqrt(ssq);
}

double random_double01()
{

double r  = (*dice)();
return r;
}
double random_normal_double01()
{

double r  = (*dice_normal)();
return r;
}
double *random_vec3()
{
  // Uniform random 3D unit vector (adapted from pele)
  double u1 = random_double01();
  double u2 = random_double01();
  double z = 2*u1 - 1.0;
  static double p[3];
  p[0] = sqrt(1.0 - z*z) * cos(2.0 * M_PI * u2);
  p[1] = sqrt(1.0 - z*z) * sin(2.0 * M_PI * u2);
  p[2] = z;
  #ifdef TESTING
    assert (abs(norm(p) - 1.0) < 1e-10);
  #endif
  return p;
}
double *random_vecn(int n)
{
  int i, j;
  double* p = new double[n];
  for (i = 0; i < n; i++)
    p[i] = random_normal_double01(); 
  double norm_vec = norm(p, n);
  for (j = 0; j < n; j++)
    p[j] /= norm_vec; 
  
  return p;
}

  template <class FT>
  void uniform_displace(const FT& stepsize, FT q[], int n)
{
  double *dr;
  for(int i = 0; i < n; i++)
  {
    dr = random_vec3();
    q[3*i] += stepsize * dr[0];
    q[3*i+1] += stepsize * dr[1];
    q[3*i+2] += stepsize * dr[2];
  }
}

  template <class FT>
  void uniform_displace_on_sphere(const FT& stepsize, FT q[], int n)
{
  double *dr;
  dr = random_vecn(3*n);

  for (int i = 0; i <3*n; i++)
    q[i] += stepsize * dr[i];

}

  int main()
  {
    double *a;
    a = random_vec3();
    for (int i = 0; i < 3; i++)
      {
	std::cout << a[i] << " ";
      }
    std::cout << "\n";

    // Test coords q for 2 atom molecule
    int n = 2;
    double q[] = {1.0, 2.0, 3.0, 4.0, 5.0, 6.0};
    for (int i=0; i<3*n; i++){std::printf("%8.3f", q[i]);}
    std::printf("\n");

    int num_trials = 100;
    for (int k = 0; k < num_trials; k++)
      {
	uniform_displace(0.2, q, n);
	for (int i=0; i<3*n; i++){std::printf("%8.3f", q[i]);}
	std::printf("\n");
      }

    return 0;
  }

};

#endif
