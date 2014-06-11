#ifndef _SBL_LRMSD_HPP_
#define _SBL_LRMSD_HPP_

#ifndef _BOOST_PROGRESS_HPP_
#define _BOOST_PROGRESS_HPP_
#include <boost/progress.hpp>
#endif

#ifndef _BOOST_PROGRAM_OPTIONS_HPP_
#define _BOOST_PROGRAM_OPTIONS_HPP_
#include <boost/program_options.hpp>
#endif

#ifndef _CGAL_CARTESIAN_D_H_
#define _CGAL_CARTESIAN_D_H_
#include <CGAL/Cartesian_d.h>
#endif

#ifndef _CSB_LEAST_RMSD_CARTESIAN_HPP_
#include <SBL/CSB/Least_RMSD_cartesian.hpp>
#endif

typedef CGAL::Cartesian_d<double>                            K;

typedef K::FT                                                FT;

typedef K::Point_d                                           Point_d;

typedef Point_d                                              Conformation;

typedef SBL::CSB::T_Least_RMSD_cartesian<Conformation>            LRMSD;

template <class FileLoader>
void parse_command_line(int argc, char*argv[], FileLoader& loader)
{
  try
    {
      boost::program_options::options_description desc("Options");
      desc.add_options()
	("help,h","Print this help message.");
      desc.add(loader.get_options_description());
      boost::program_options::variables_map vm;        
      boost::program_options::command_line_parser parser(argc,argv);
      parser.allow_unregistered().options(desc);
      boost::program_options::parsed_options parsed=parser.run();
      boost::program_options::store(parsed, vm);
      boost::program_options::notify(vm); // recognized options
      
      if(vm.count("help"))
	{
	  std::cerr << "Compute the least-RMSD between the first given conformation and all other ones." << std::endl;
	  std::cerr << desc << std::endl;
	  exit(EXIT_SUCCESS);
	}  
      
      std::string message;
      if(!loader.is_valid_options(message))
	{
	  std::cerr << message << std::endl;
	  exit(EXIT_FAILURE);
	}  
    }
  catch(std::exception& e) 
    {
      std::cerr << "Program options error: " << e.what() << std::endl;
      std::exit(1);
    }

}

template <class FileLoader>
void parse_command_line(int argc, char*argv[], FileLoader& loader, FT& threshold)
{
  try
    {
      boost::program_options::options_description desc("Options");
      desc.add_options()
	("help,h","Print this help message.")
	("epsilon,e", 
	 boost::program_options::value<double>(&threshold)->default_value(0.00001),
	 "Set a threshold for the lrmsd when comparing conformations.");
      desc.add(loader.get_options_description());
      boost::program_options::variables_map vm;        
      boost::program_options::command_line_parser parser(argc,argv);
      parser.allow_unregistered().options(desc);
      boost::program_options::parsed_options parsed=parser.run();
      boost::program_options::store(parsed, vm);
      boost::program_options::notify(vm); // recognized options
      
      if(vm.count("help"))
	{
	  std::cerr << "Compute the least-RMSD between the first given conformation and all other ones." << std::endl;
	  std::cerr << desc << std::endl;
	  exit(EXIT_SUCCESS);
	}  
      
      std::string message;
      if(!loader.is_valid_options(message))
	{
	  std::cerr << message << std::endl;
	  exit(EXIT_FAILURE);
	}  
      if(!threshold < 0)
	{
	  std::cerr << "Error: epsilon has to be non-negative" << std::endl;
	  exit(EXIT_FAILURE);
	}  
    }
  catch(std::exception& e) 
    {
      std::cerr << "Program options error: " << e.what() << std::endl;
      std::exit(1);
    }

}

template <class InputIterator>
void compute_bounding_box(InputIterator begin, InputIterator end)
{
  assert(std::distance(begin, end) > 0);
  assert(begin->dimension() % 3 == 0);

  typedef Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic>         Matrix;
  std::vector<Matrix> matrices;
  unsigned n = std::distance(begin, end);
  unsigned dim = begin->dimension();

  //todo: compute the mqtrix centered with the centroid
  for(InputIterator it = begin; it != end; it++)
    compute_centered_matrix(*it, std::back_inserter(matrices));
    
  //todo: compute the bounding box using CGAL
}

template <class InputIterator>
void run_first_against_others(InputIterator begin, InputIterator end)
{
  LRMSD lrmsd;
  if(begin == end)
    return;
  InputIterator it = begin;
  it++;
  for(unsigned i = 1; it != end; i++, it++)
    std::cout << "LRMSD between first and " << (i+1) << "th conformations: " << lrmsd(*begin, *it) << std::endl;
}

template <class InputIterator, class OutputIterator>
OutputIterator collect_common_conformations(InputIterator begin1, InputIterator end1, InputIterator begin2, InputIterator end2, 
					    const FT& threshold, OutputIterator out)
{
  LRMSD lrmsd;
  std::vector<std::vector<FT> > lrmsd_map;
  std::cout << "Computing all lrmsd..." << std::endl;
  boost::progress_display show_progress_1(std::distance(begin1, end1)*std::distance(begin2, end2));
  for(InputIterator it = begin1; it != end1; it++)
    {
      lrmsd_map.push_back(std::vector<FT>());
      for(InputIterator jt = begin2; jt != end2; jt++)
	{
	  lrmsd_map.back().push_back(lrmsd(*it, *jt));
	  ++show_progress_1;
	}
    }

  std::cout << "Collecting similar conformations..." << std::endl;
  boost::progress_display show_progress_2(lrmsd_map.size()*lrmsd_map[0].size()*2);
  for(unsigned i = 0; i < lrmsd_map.size(); i++)
    {
      int min = -1;
      for(unsigned j = 0; j < lrmsd_map[i].size(); j++)
	{
	  ++show_progress_2;
	  if(lrmsd_map[i][j] < threshold && (min < 0 || lrmsd_map[i][j] < lrmsd_map[i][min]))
	    min = j;
	}
      if(min >= 0)
	{
	  *out = std::make_pair(i, min);
	  out++;	
	}
    }

  for(unsigned j = 0; j < lrmsd_map[0].size(); j++)
    {
      int min = -1;
      for(unsigned i = 0; i < lrmsd_map.size(); i++)
	{
	  ++show_progress_2;
	  if(lrmsd_map[i][j] < threshold && (min < 0 || lrmsd_map[i][j] < lrmsd_map[min][j]))
	    min = i;
	}
      if(min >= 0)
	{
	  *out = std::make_pair(min, j);
	  out++;	
	}
    }
  
  return out;
}

#endif
