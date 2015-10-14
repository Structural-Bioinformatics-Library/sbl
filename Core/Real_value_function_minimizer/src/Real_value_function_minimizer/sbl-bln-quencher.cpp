
#include <BLN/BLN_energy_evaluator.hpp>
#include <BLN/BLN_gradient_evaluator.hpp>
#include <SBL/Models/Sample_as_point_d.hpp>

#include <CGAL/Cartesian_d.h>
#include <CGAL/Cartesian.h>
#include <SBL/CSB/Least_RMSD_cartesian.hpp>
#include <SBL/CSB/Real_value_function_minimizer.hpp>

// #include <SBL/CADS/ANN_metric_space_proximity_tree.hpp>
// #include <SBL/CADS/ANN_meta.hpp>

#include <map>
#include <iostream>
#include <fstream>
#include <boost/program_options.hpp>


typedef CGAL::Cartesian_d<double>                                 K;
typedef SBL::Models::T_Sample_as_point_d<double>                  Sample_type;

// class Distance
// {
// public:
//   typedef double      FT;
//   typedef Sample_type* Point;
//   typedef SBL::CSB::T_Least_RMSD_cartesian<K::Point_d> Lrmsd;

//   FT operator()(const Point& p, const Point& q)const
//   {
//     return Lrmsd()(p->get_point(), q->get_point());
//   }
// };

typedef double FT;

//Quench a conformation of BLN69
typedef SBL::CSB::T_Real_value_function_minimizer
<Sample_type,
 T_BLN_energy_evaluator<FT>,
 T_BLN_gradient_evaluator<FT> >                                   Quencher;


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

// namespace std
// {
//   inline bool operator<(Sample_type& p, Sample_type& q)
//   {
//     return p.get_height() < q.get_height();
//   }
// }

// //Selector hybridizing basins hopping selections with TRRT selections
// typedef SBL::CADS::T_ANN_metric_space_proximity_tree<Distance>  ANN_proximity_tree;
// typedef SBL::CADS::T_ANN_meta<ANN_proximity_tree>               Search_engine;

struct Options
{
  bool help;

  std::string conformations_fn;
  std::string output_prefix;
  double      epsilon;
  double      tolerance;
  // bool        soft_compare;
  
  inline Options(void)
    : help(false),
      conformations_fn(""),
      output_prefix("quenched_"),
      epsilon(0.01),
      tolerance(0.001)// ,
      // soft_compare(false)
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
    // ("soft-compare,s", boost::program_options::value<bool>(&options.soft_compare)->implicit_value(true)->default_value(false), "If true, compare energies rather than distances between conformations")
    ("epsilon,e", boost::program_options::value<double>(&options.epsilon)->default_value(0.001), "Epsilon value under which two conformations are considered equal")
    ("tolerance,t", boost::program_options::value<double>(&options.tolerance)->default_value(0.001), "Tolerance factor for the minimizer");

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
  T_BLN_energy_evaluator<FT> energy_comp;
  
  std::vector<std::pair<bool, Sample_type*> > quenched(conformations.size());
  std::vector<double> energies(conformations.size());
	
#ifdef SBL_OPENMP
#pragma omp parallel for
#endif
  for(unsigned i = 0; i < conformations.size(); i++)
    {
      quenched[i] = quench(conformations[i]);
      if(quenched[i].first)
	{
	  energies[i] = energy_comp(*quenched[i].second);
	  
#ifndef SBL_OPENMP
	  std::cout << "Conformation " << i << " / " << conformations.size() << ", energy quenched: " << energies[i] << std::endl;
#endif
	}
      else
	{
#ifndef SBL_OPENMP
	  std::cout << "Conformation " << i << " / " << conformations.size() << ", quench failed" << std::endl;
#endif
	}
    }


  // Search_engine ann;
    
  // std::multimap<Sample_rep*, unsigned> indices_map;
  std::map<double, unsigned, Is_lower_sample> sample_to_index(options.epsilon);
  std::ofstream out_conformations((options.output_prefix + "_conformations.txt").c_str());
  std::ofstream out_energies((options.output_prefix + "_energies.txt").c_str());
  std::ofstream out_s2q((options.output_prefix + "_samples_to_quench.txt").c_str());
  
  for(unsigned i = 0; i < conformations.size(); i++)
    {
      if(quenched[i].first)
	{
	  std::map<double, unsigned, Is_lower_sample>::iterator find = sample_to_index.find(energies[i]);
	  if(find == sample_to_index.end()) 
	    {
	      find = sample_to_index.insert(std::make_pair(energies[i], sample_to_index.size())).first;
	      out_conformations << *quenched[i].second << std::endl;
	      out_energies << energies[i] << std::endl;
	      out_s2q << i << " " << find->second << std::endl;
	    }
	  else
	    {
	      // if(!options.soft_compare)
	      // 	{
	      // 	  Sample_type* nn = NULL;
	      // 	  if(!ann.empty())
	      // 	    nn = ann(quenched[i].second, true);
	      // 	  if(ann.empty() || ann.get_distance(quenched[i].second, nn) > options.epsilon)
	      // 	    {
	      // 	      out_conformations << *quenched[i].second << std::endl;
	      // 	      out_energies << energies[i] << std::endl;
	      // 	      out_s2q << i << " " << i << std::endl;
	      // 	      ann.insert(quenched[i].second);
	      // 	      indices_map.insert(std::make_pair(quenched[i].second, i));
	      // 	    }
	      // 	  else
	      // 	    out_s2q << i << " " << indices_map[nn] << std::endl;
	      // 	}
	      // else
		out_s2q << i << " " << find->second << std::endl;
		
	    }
	  
	}

    }
  
  out_conformations.close();
  out_energies.close();
  out_s2q.close();

  for(unsigned i = 0; i < conformations.size(); i++)
    {
      delete conformations[i];
      if(quenched[i].first)
	delete quenched[i].second;
    }

  return 0;
 
}
