
#include "BLN69_traits.hpp"
#include <SBL/CSB/Molecular_potential_energy.hpp>
#include <SBL/CSB/Molecular_potential_energy_gradient.hpp>
#include <SBL/Models/Conformation_with_implicit_height_traits.hpp>

#include <SBL/CSB/Least_RMSD_cartesian.hpp>
#include <SBL/CSB/Real_value_function_minimizer.hpp>


#include <map>
#include <iostream>
#include <fstream>
#include <boost/program_options.hpp>

typedef BLN69_traits::K                                           K;
typedef BLN69_traits::Conformation                                Sample_type;

class Energy_evaluator : public SBL::CSB::T_Molecular_potential_energy<BLN69_traits::Covalent_structure, BLN69_traits::Potential_energy_parameters> 
{
public:
  typedef SBL::CSB::T_Molecular_potential_energy<BLN69_traits::Covalent_structure, BLN69_traits::Potential_energy_parameters> Base;
  
  //For the minimizer, the input is a const array of double. We make a
  //sample and compute the energy from the sample.
  inline K::FT operator()(double* const C)const
  {
    std::vector<K::FT> coords;
    for(unsigned i = 0; i < 207; i++)
      coords.push_back(C[i]);
    Sample_type s(coords.size(), coords.begin(), coords.end());
    return Base::operator()(s.get_covalent_structure());
  }
  
  template <class ConformationWithCovalentStructure>
  inline K::FT operator()(const ConformationWithCovalentStructure& C)const
  {
    return Base::operator()(C.get_covalent_structure());
  }
};

class Distance
{
public:
  typedef double      FT;
  typedef Sample_type* Point;
  typedef SBL::CSB::T_Least_RMSD_cartesian_with_chirality<Sample_type> Lrmsd;
  
  FT operator()(const Point& p, const Point& q)const
  {
    return Lrmsd()(*p, *q);
  }
};

typedef K::FT                                                     FT;


typedef SBL::CSB::T_Molecular_potential_energy_gradient<BLN69_traits::Covalent_structure, BLN69_traits::Potential_energy_parameters> Gradient_evaluator;

//Quench a conformation of BLN69
typedef SBL::CSB::T_Real_value_function_minimizer
<Sample_type,
 Energy_evaluator,
 Gradient_evaluator>                                   Quencher;


struct Is_lower_sample
{
  double m_epsilon;
  inline Is_lower_sample(double epsilon)
    : m_epsilon(epsilon)
  {
  }

  inline bool operator()(double e1, double e2)const
  {
    return e1 + this->m_epsilon < e2;
  }
};

struct Options
{
  bool help;

  std::string conformations_fn;
  std::string output_prefix;
  double      tau_e;
  double      tau_d;
  double      tolerance;
  bool        use_quencher;
  
  inline Options(void)
    : help(false),
      conformations_fn(""),
      output_prefix("quenched_"),
      tau_e(0.001),
      tau_d(0.001),
      tolerance(0.001),
      use_quencher(false)
  {
  }
};

void parse_command_line(int argc, char *argv[], Options& options)
{
  boost::program_options::options_description description("Options");

  description.add_options()
    ("help,h", boost::program_options::bool_switch(&options.help)->implicit_value(true)->default_value(false), "Print this help message")
    ("conformations,c", boost::program_options::value<std::string>(&options.conformations_fn), "List of conformations")
    ("output-prefix,o", boost::program_options::value<std::string>(&options.output_prefix), "Output prefix to add to all the output files")
    ("use-quencher,q", boost::program_options::bool_switch(&options.use_quencher)->implicit_value(true)->default_value(false), "If true, quench all the conformations before comparison")
    ("tau_e,e", boost::program_options::value<double>(&options.tau_e)->default_value(0.001, "0.001"), "Epsilon value over the energy under which two conformations are considered equal")
    ("tau_d,d", boost::program_options::value<double>(&options.tau_d)->default_value(0.001, "0.001"), "Epsilon value over the distance under which two conformations are considered equal")
    ("tolerance,t", boost::program_options::value<double>(&options.tolerance)->default_value(0.001, "0.001"), "Tolerance factor for the minimizer");

  boost::program_options::variables_map vm; 
  boost::program_options::store(boost::program_options::parse_command_line(argc, argv, description), vm);
  boost::program_options::notify(vm);

  if(options.help)
    {
      std::cout << description << std::endl;
      exit(EXIT_SUCCESS);
    }
} 

template <class OutputIterator>
OutputIterator load_conformations(const std::string& file_name, OutputIterator out)
{
  std::ifstream in(file_name.c_str());
  assert(in.is_open());
  while(!in.eof())
    {
      Sample_type s;
      in >> s;
      if(!in.eof())
	{
	  *out = new Sample_type(s);
	}
    }
  in.close();

  return out;
}

int main(int argv, char** argc){

  Options options;
  parse_command_line(argv, argc, options);

  if(options.conformations_fn.compare("") == 0)
    {
      std::cerr << "Error: Conformations file is mandatory" << std::endl;
      return EXIT_FAILURE;
    }

  std::vector<Sample_type*> conformations;
  if(options.conformations_fn.compare("") != 0)
    {
      std::cout << "Loading conformations ensemble:" << options.conformations_fn << std::endl;
      load_conformations(options.conformations_fn, std::back_inserter(conformations));
      std::cout << conformations.size() << " conformations loaded" << std::endl;
    }
  
  
  Quencher quench;
  quench.set_tolerance(options.tolerance);
  Energy_evaluator energy_comp;
  
  std::vector<std::pair<bool, Sample_type*> > quenched(conformations.size());
  std::vector<double> energies(conformations.size());
	
#ifdef SBL_OPENMP
#pragma omp parallel for
#endif
  for(unsigned i = 0; i < conformations.size(); i++)
    {
      if(options.use_quencher)
	quenched[i] = quench(conformations[i]);
      else
	quenched[i] = std::make_pair(true, conformations[i]);
      if(quenched[i].first)
	{
	  energies[i] = energy_comp(*quenched[i].second);
	  
	  std::cout << "Conformation " << i << " / " << conformations.size() << ", energy quenched: " << energies[i] << std::endl;
	}
      else
	{
	  std::cout << "Conformation " << i << " / " << conformations.size() << ", quench failed" << std::endl;
	}
    }

  //typedef std::multimap<double, unsigned, Is_lower_sample>  Energy_to_index_map;
  typedef std::multimap<double, unsigned>                   Energy_to_index_map;
  
  // Energy_to_index_map sample_to_index(options.tau_e);
  Energy_to_index_map sample_to_index;
  std::ofstream out_conformations((options.output_prefix + "_conformations.txt").c_str());
  std::ofstream out_energies((options.output_prefix + "_energies.txt").c_str());
  std::ofstream out_s2q((options.output_prefix + "_samples_to_quench.txt").c_str());
  Distance distance;
  for(unsigned i = 0; i < conformations.size(); i++)
    {
      if(quenched[i].first)
	{
	  std::pair<Energy_to_index_map::iterator, Energy_to_index_map::iterator> equal_range = std::make_pair(sample_to_index.lower_bound(energies[i] - options.tau_e),
													       sample_to_index.upper_bound(energies[i] + options.tau_e));
	  while(equal_range.first != sample_to_index.begin() &&
		equal_range.first != sample_to_index.end() &&
		equal_range.first->first == energies[i] - options.tau_e)
		equal_range.first++;
	  while(equal_range.second != sample_to_index.begin() &&
		equal_range.second != sample_to_index.end() &&
		equal_range.second->first == energies[i] + options.tau_e)
		equal_range.second--;

	  //	  std::pair<Energy_to_index_map::iterator, Energy_to_index_map::iterator> equal_range = sample_to_index.equal_range(energies[i]);
	  bool found = false;
	  for(Energy_to_index_map::iterator it = equal_range.first; it != equal_range.second && !found; it++)
	    if(distance(quenched[(*it).second].second, quenched[i].second) < options.tau_d)
	      {
		found = true;
		out_s2q << i << " " << (*it).second << std::endl;
	      }
	  if(!found)
	    {
	      out_s2q << i << " " << sample_to_index.size() << std::endl;
	      sample_to_index.insert(std::make_pair(energies[i], sample_to_index.size()));
	      out_conformations << *quenched[i].second << std::endl;
	      out_energies << energies[i] << std::endl;
	    }	  
	}

    }
  
  out_conformations.close();
  out_energies.close();
  out_s2q.close();

  for(unsigned i = 0; i < conformations.size(); i++)
    {
      delete conformations[i];
      // if(quenched[i].first)
      // 	delete quenched[i].second;
    }

  return 0;
 
}
