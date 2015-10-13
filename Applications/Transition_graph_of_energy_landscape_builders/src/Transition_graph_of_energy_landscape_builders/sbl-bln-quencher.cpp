#include <SBL/Models/BLN_quencher_with_unconstrained_optimization.hpp>
#include <boost/program_options.hpp>
#include <SBL/Models/Sample_manipulators.hpp>
#include <SBL/Models/Elevated_sample.hpp>
#include <map>
#include <iostream>
#include <fstream>

//Types
typedef double                                     NT;
typedef SBL::Models::T_Sample_as_point_d<NT>       Sample;
typedef Sample*                                    Sample_rep;

struct Is_lower_energy
{
  double m_epsilon;
  inline Is_lower_energy(double epsilon)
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
  double      epsilon;
  
  inline Options(void)
    : help(false),
      conformations_fn(""),
      output_prefix("quenched_"),
      epsilon(0.01)
  {
  }
};

void parse_command_line(int argc, char *argv[], Options& options)
{
  boost::program_options::options_description description("Options");

  description.add_options()
    ("help,h", boost::program_options::value<bool>(&options.help)->implicit_value(true)->default_value(false), "Print this help message")
    ("conformations,c", boost::program_options::value<std::string>(&options.conformations_fn), "List of conformations")
    ("output-prefix,o", boost::program_options::value<std::string>(&options.output_prefix), "Output prefix to add to all the output files")
    ("epsilon,e", boost::program_options::value<double>(&options.epsilon), "Epsilon value under which two energies are considered equal (and the conformations so)");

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
      Sample_rep s;
      SBL::Models::default_sample(s); 
      SBL::Models::make_sample(s);
      in >> (Sample&)SBL::Models::get_sample(s);
      if(in.eof())
	SBL::Models::delete_sample(s);
      else
	*out = s;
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

  std::vector<Sample_rep> conformations;
  if(options.conformations_fn.compare("") != 0)
    {
      std::cout << "Loading conformations ensemble:" << options.conformations_fn << std::endl;
      load_conformations(options.conformations_fn, std::back_inserter(conformations));
      std::cout << conformations.size() << " conformations loaded" << std::endl;
    }

  std::map<double, unsigned, Is_lower_energy> energy_to_index(options.epsilon);
  SBL::Models::BLN_quencher_with_unconstrained_optimization quench;
  
  std::vector<std::pair<bool, Sample_rep> > quenched(conformations.size());
  std::vector<double> energies(conformations.size());
  
#ifdef SBL_OPENMP
#pragma omp parallel for
#endif
  for(unsigned i = 0; i < conformations.size(); i++)
    {
      double energy;
      quenched[i] = quench(conformations[i], energy);
      energies[i] = energy;
      if(quenched[i].first)
	std::cout << "Conformation " << i << " / " << conformations.size() << ", energy quenched: " << energies[i] << std::endl;
      else
	std::cout << "Conformation " << i << " / " << conformations.size() << ", quench failed" << std::endl;
    }

  std::ofstream out_conformations((options.output_prefix + "_conformations.txt").c_str());
  std::ofstream out_energies((options.output_prefix + "_energies.txt").c_str());
  std::ofstream out_s2q((options.output_prefix + "_samples_to_quench.txt").c_str());
  
  for(unsigned i = 0; i < conformations.size(); i++)
    {
      if(quenched[i].first)
	{
	  std::map<double, unsigned>::iterator find = energy_to_index.find(energies[i]);
	  if(find == energy_to_index.end()) 
	    {
	      find = energy_to_index.insert(std::make_pair(energies[i], energy_to_index.size())).first;
	      out_conformations << SBL::Models::get_sample(quenched[i].second) << std::endl;
	      out_energies << energies[i] << std::endl;
	    }
	  out_s2q << i << " " << find->second << std::endl;
	  
	}

    }
  
  out_conformations.close();
  out_energies.close();
  out_s2q.close();

  return 0;
 
}
