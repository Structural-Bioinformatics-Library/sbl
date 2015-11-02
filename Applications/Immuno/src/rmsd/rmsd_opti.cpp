#include <cstdlib>
#include <iostream>
#include <fstream>
#include <boost/progress.hpp>

#ifndef _CGAL_CARTESIAN_D_H_
#define _CGAL_CARTESIAN_D_H_
#include <CGAL/Cartesian_d.h>
#endif

#ifndef _CSB_LEAST_RMSD_CARTESIAN_HPP_
#include <SBL/CSB/Least_RMSD_cartesian.hpp>
#endif


// max so far: 6.2386
// 2nd run:    6.2021

typedef CGAL::Cartesian_d<double>                            K;

typedef K::Point_d                                           Point_d;

// A conformation is a point in a space of dimension (d = 3 * #points)
typedef Point_d                                              Conformation;

typedef SBL::CSB::T_Least_RMSD_cartesian_with_chirality<Conformation>            LRMSD;



// functor to generate number between 0 and f
struct gen_rand { 
private:
  double factor;
public:

  gen_rand(double f = 1): factor(f){}

  double operator()(void) 
  { 
    return (factor * rand() / (double)RAND_MAX);
  }
};


// Conformation = [x1, y1, z1, x2, y2, z2, ..., xn, yn, zn]
double rmsdd(Conformation conf1, Conformation conf2)
{
  assert(conf1.dimension() == conf2.dimension());
  assert(conf1.dimension() % 3 == 0);
  unsigned n = conf1.dimension();
  double acc = 0;

  for (unsigned i = 0; i < n - 4; i += 3)
    {
      for (unsigned j = i + 3; j < n - 1; j += 3)
	{
	  // squared internal distances between two points
	  double dist1, dist2;
	  // temporary variables for squaring
	  double dx1, dy1, dz1, dx2, dy2, dz2;
	  double diff;
	  
	  // std::cerr << "#####  "<< n << " " << i << " " << j << std::endl;
	  dx1 = conf1[i] - conf1[j];
	  dy1 = conf1[i + 1] - conf1[j + 1];
	  dz1 = conf1[i + 2] - conf1[j + 2];
	  dx2 = conf2[i] - conf2[j];
	  dy2 = conf2[i + 1] - conf2[j + 1];
	  dz2 = conf2[i + 2] - conf2[j + 2];
	   
	  /*
	  std::cerr << "    " 
		    << dx1 << " "
		    << dy1 << " " 
		    << dz1 << " ;  " 
		    << dx2 << " "
		    << dy2 << " " 
		    << dz2 << " " 
		    << std::endl;
	  */

	  // internal distances
	  dist1 = sqrt(dx1 * dx1 + dy1 * dy1 + dz1 * dz1);
	  dist2 = sqrt(dx2 * dx2 + dy2 * dy2 + dz2 * dz2);
	  
	  /*
	  std::cerr << "  " << dist1 << " " 
		    << dist2  << std::endl;
	  */

	  diff = dist1 - dist2;
	  acc += diff * diff;

	  // std::cerr << acc << std::endl;
	  
	}      
    }
  // divide by the number of distances = n(n-1)/2
  return sqrt(acc / (0.5 * n * (n-1)));
}


template <class Conformation, class Perturbation, class Neighbourhood, class Temperature_schedule>
class ILD_minimizer
{
private:
  unsigned m_max_steps;
  double m_tolerance;
  double m_temperature_start;

private:
  bool metropolis_criterion(double temp, double val1, double val2);

public:  
  ILD_minimizer(unsigned max_steps_, double tolerance_,
		double temperature_start_):
    m_max_steps = max_steps_,
    m_tolerance = tolerance_,
    m_temperature_start = temperature_start_
  {};
  
  minimization(Conformation conf1, Conformation conf2);
};


// implementation

template <class Conformation, class Perturbation, class Neighbourhood, class Temperature_schedule>
bool
ILD_minimizer<Conformation, Perturbation,
	      Neighbourhood, Temperature_schedule>::metropolis_criterion(double temp, double val1, double val2);
{
  if (gen_rand > exp(- temp * (val1 - val2)))
    return true;
  return false;
}


// TODO: how to do the direct maximization?
template <class Conformation, class Perturbation, class Neighbourhood, class Temperature_schedule>
Conformation
ILD_minimizer<Conformation, Perturbation,
	      Neighbourhood, Temperature_schedule>::quench(Conformation conf1, Conformation conf2,
							   Neighbourhood neighbourhood)
{
  LRMSD lrmsd;
  double improvement = this->m_tolerance + 1;
  Conformation candidate_conf2 = conf2;
    Conformation best_candidate_conf2 = conf2;
  double last_diff = std::numeric_limits<double>::max;
  double cur_diff;
  Neighbourhood neighbourhood(conf2);
  
  while (! neighbourhood.done())
    {
      double lrmsdc_value = lrmsd(conf1, candidate_conf2);
      double rmsdd_value = rmsdd(conf1, candidate_conf2);
      cur_diff = lrmsdc_value - rmsdd_value;

      if (curr_diff - last_diff > this->m_tolerance)
	{
	  improvement = cur_diff - last_diff;
	  last_diff = cur_diff;
	  conf2 = candidate_conf2;
	  neighbourhood = Neighbourhood(conf2);
	}
      candidate_conf2 = neighbourhood.next_conformation();
    }
}


template <class Conformation, class Perturbation, class Neighbourhood, class Temperature_schedule>
void
ILD_minimizer<Conformation, Perturbation,
	      Neighbourhood, Temperature_schedule>::minimization(Conformation conf1, Conformation conf2)
{
  LRMSD lrmsd;
  Perturbation perturbation;
  Neighbourhood neighbourhood;
  Temperature_schedule temperature_schedule;
  Conformation candidate_conf2 = conf2;
  
  double improvement = this->m_tolerance + 1;
  double last_diff = std::numeric_limits<double>::max;
  double cur_diff;
  double temperature = this->m_temperature_start;
  unsigned nb_accepted = 0, nb_tried = 0;
  double acceptation_ratio;
  
  srand(time(NULL));
  
  while (improvement > this->m_tolerance || nb_tried > this->m_max_step)
    {
      // evaluate the current conformation
      double lrmsdc_value = lrmsd(conf1, candidate_conf2);
      double rmsdd_value = rmsdd(conf1, candidate_conf2);
      cur_diff = lrmsdc_value - rmsdd_value;

      // metropolis criterion
      if (curr_diff > last_diff || metropolis_criterion(last_diff, curr_diff, temperature))
	{
	  improvement = cur_diff - last_diff;
	  last_diff = cur_diff;
	  conf2 = candidate_conf2;
	  nb_accepted++;
	}
      
      nb_tried++;
      acceptation_ratio = nb_tried / nb_accepted;
      temperature = temperature_schedule.update(temperature, acceptation_ratio);

      // Try to jump out of the current local minimum by perturbing
      // the coordinates of candidate_conf2
      candidate_conf2 = perturbation(conf2);
      // Get nearest local minimum, by searching the neighbourhood of
      // candidate_conf2
      candidate_conf2 = quench(conf1, candidate_conf2, neighbourhood);
    }
}

// End ILS_optimizer






Conformation get_random_conformation(unsigned dim, double max)
{
  std::vector<double> coords;
  coords.reserve(dim);
  std::generate_n(std::back_inserter(coords), dim, gen_rand(max));
  return(Conformation(dim, coords.begin(), coords.end()));
}

// not good: point cloud should be rotated by the lRMSDc procedure
void print_3D_conformation(Conformation conf, std::string fname)
{
  assert(conf.dimension() % 3 == 0);
  std::ofstream ofs(fname.c_str());
  assert(ofs.good());

  ofs << static_cast<double>(conf.dimension()) / 3 << std::endl << std::endl;
  for (Conformation::Cartesian_const_iterator it = conf.cartesian_begin(); 
       it != conf.cartesian_end(); ++it)
    {
      ofs << "C ";
      ofs << *it << " ";
      ++it;
      ofs << *it << " ";
      ++it;
      ofs << *it << " ";
      ofs << std::endl;
    }
  ofs.close();
}


// Maximize (LRMSDc - RMSDd) to get bounds on f in LRMSDc <= f(RMSDd)
void run_optimization(unsigned max_steps, unsigned conformations_size, 
		      double space_size)
{
  LRMSD lrmsd;
  Conformation conf1 = get_random_conformation(conformations_size, space_size);
  Conformation conf2 = get_random_conformation(conformations_size, space_size);
  Conformation best_conf1 = conf1, best_conf2 = conf2;
  double best_ratio;
  // unsigned no_improv = 0;
  boost::progress_display progress(max_steps);
  srand(time(NULL));
 
  for (unsigned i = 0; i < max_steps; i++)
    {
      double lrmsdc_value = lrmsd(conf1, conf2);
      double rmsdd_value = rmsdd(conf1, conf2);
      
      /*
	std::cerr << lrmsdc_value << " "
		<< rmsdd_value 
		<< std::endl;
      */
      double ratio = lrmsdc_value / rmsdd_value;
      if (i == 0)
	  best_ratio = ratio;
      if (ratio > best_ratio)
	{
	  best_conf1 = conf1;
	  best_conf2 = conf2;
	  best_ratio = ratio;
	  // no_improv = 0;
	}
      else
	// no_improv ++;
      conf1 = get_random_conformation(conf1.dimension(), space_size);
      conf2 = get_random_conformation(conf2.dimension(), space_size);
      ++progress;
    }

  // print best conformations
  // print_3D_conformation(best_conf1, "conf1.xyz");
  // print_3D_conformation(best_conf2, "conf2.xyz");
  
  std::cout << best_ratio << std::endl;
}


int main (int argc, const char* argv[])
{
  if (argc != 4)
    {
      std::cerr << "Usage: " << argv[0] 
		<< " max_steps conf_size space_size" 
		<< std::endl;
      exit(1);
    }
  // maximum number of configurations sampled
  unsigned max_steps = atoi(argv[1]);
  // size of the two point clouds (3 coordinates per point)
  unsigned conf_size = 3 * atoi(argv[2]);
  // points will be contained in a 3-dimensional cube with edge length
  // equal to space_size
  double space_size = atof(argv[3]);

  run_optimization(max_steps, conf_size, space_size);

  return(0);
}
