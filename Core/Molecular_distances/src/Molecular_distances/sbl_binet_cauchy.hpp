// Copyright (c) 2008-2014 Inria Sophia Antipolis - Méditerranée (France).
// All rights reserved.
//
// This file is part of the STRUCTURAL BIOINFORMATICS LIBRARY (SBL, see http://sbl.inria.fr).
// Inria freely grants, for the duration of the copyright, the worldwide non-exclusive right
// to use this file for non-commercial research purposes only.
// This file remains at your institution and is not published, distributed, 
// or otherwise transferred or made available to other than institution employees
// and students involved in research under your supervision.
//
// NO COMMERCIAL USE, EXPLOITATION NOR DISTRIBUTION IS AUTHORIZED BY THIS LICENSE. 
// PLEASE CONTACT Inria IF SUCH USE IS DESIRED (sbl-contact@inria.fr).
//
// This file is provided "as is" and user undertakes to use the file on its own and entire liability. 
// Any express or implied warranties, including, but not limited to, the implied warranties of merchantability 
// and fitness for a particular purpose are disclaimed.
//
// You should have received a copy of the license along with SBL (see LICENSE.txt). 
// If not, see <http://sbl.inria.fr/license>
//
// Author(s)     : Frédéric Cazals <frederic.cazals@inria.fr>
//                 Romain Tetley <romain.tetley@inria.fr>
//                
//                
#ifndef _SBL_BINET_CAUCHY_HPP_
#define _SBL_BINET_CAUCHY_HPP_

#ifndef _BOOST_PROGRESS_HPP_
#define _BOOST_PROGRESS_HPP_
#include <boost/timer/progress_display.hpp>
#endif

#ifndef _BOOST_PROGRAM_OPTIONS_HPP_
#define _BOOST_PROGRAM_OPTIONS_HPP_
#include <boost/program_options.hpp>
#endif

#ifndef _CGAL_CARTESIAN_D_H_
#define _CGAL_CARTESIAN_D_H_
#include <CGAL/Cartesian_d.h>
#endif

#ifndef _STL_FSTREAM_
#define _STL_FSTREAM_
#include <fstream>
#endif

#ifndef _SBL_CSB_BINET_CAUCHY_KERNEL_HPP_
#include <SBL/CSB/Binet_Cauchy_kernel_score.hpp>
#endif

#ifndef _SBL_MODELS_CONFORMATION_TRAITS_POINT_D_HPP_
#include <SBL/CSB/Conformation_traits_point_d.hpp>
#endif

#ifndef _SBL_MODELS_CONFORMATION_TRAITS_VECTOR_HPP_
#include <SBL/CSB/Conformation_traits_vector.hpp>
#endif

#include<iostream>

typedef Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic>  Matrix;
typedef CGAL::Cartesian<double>                              K3;
typedef K3::Point_3                                          Point_3;
typedef CGAL::Cartesian_d<double>                            K;
typedef K::FT                                                FT;
typedef K::Point_d                                           Point_d;
typedef Point_d                                              Conformation;
typedef SBL::CSB::T_Binet_Cauchy_kernel_score<Conformation>  Molecular_distance;
 
template <class MolecularGeometryLoader>
void parse_command_line(int argc, char*argv[], MolecularGeometryLoader& loader, bool& list_values, bool& save_registered_conformations)
{
  try
    {
      boost::program_options::options_description desc("Options");
      desc.add_options()
	("help,h","Print this help message.")
	("list,l", 
	 boost::program_options::bool_switch(&list_values)->default_value(false)->implicit_value(true),
	 "List individual Binet Cauchy values")
	("registered-conformations,r", 
	 boost::program_options::bool_switch(&save_registered_conformations)->default_value(false)->implicit_value(true),
	 "Save in a file the registered conformations");

      desc.add(loader.add_options());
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
      if(!loader.check_options(message))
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

template <class MolecularGeometryLoader>
void parse_command_line_pdb_pair(int argc, char*argv[], MolecularGeometryLoader& loader, int& grain_mode, bool& skip_chain_ids)
{
  try
    {
      boost::program_options::options_description desc("Options");
      desc.add_options()
	("help,h","Print this help message.")
	("grain-mode", 
	 boost::program_options::value(&grain_mode)->default_value(0),
   "Grain mode :\n\t-- 0 for c-alpha (default)\n\t-- 1 for back-bone atoms\n\t-- 2 for heavy atoms\n\t-- 3 for all atoms (hydrogens should be in the same order)")
	("skip-chain-ids",boost::program_options::bool_switch(&skip_chain_ids)->default_value(false)->implicit_value(true), "Do not use chain ids to match atoms")
	;

      desc.add(loader.add_options());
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
      if(!loader.check_options(message))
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

template <class MolecularGeometryLoader>
void parse_command_line(int argc, char*argv[], MolecularGeometryLoader& loader, bool& list_values)
{
  try
    {
      boost::program_options::options_description desc("Options");
      desc.add_options()
	("help,h","Print this help message.")
	("list,l", 
	 boost::program_options::bool_switch(&list_values)->default_value(true),
	 "List individual Binet Cauchy values");

      desc.add(loader.add_options());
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
      if(!loader.check_options(message))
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

template <class MolecularGeometryLoader>
void parse_command_line(int argc, char*argv[], MolecularGeometryLoader& loader, FT& threshold)
{
  try
    {
      boost::program_options::options_description desc("Options");
      desc.add_options()
	("help,h","Print this help message.")
	("epsilon,e", 
	 boost::program_options::value<double>(&threshold)->default_value(0.00001),
	 "Set a threshold for the Binet Cauchy when comparing conformations.");

      desc.add(loader.add_options());
      boost::program_options::variables_map vm;        
      boost::program_options::command_line_parser parser(argc,argv);
      parser.allow_unregistered().options(desc);
      boost::program_options::parsed_options parsed=parser.run();
      boost::program_options::store(parsed, vm);
      boost::program_options::notify(vm); // recognized options
      
      if(vm.count("help"))
	{
	  std::cerr << "Compute the symmetric difference between two sets of conformations (load each with -f)" << std::endl;
	  std::cerr << desc << std::endl;
	  exit(EXIT_SUCCESS);
	}  
      
      std::string message;
      if(!loader.check_options(message))
	{
	  std::cerr << message << std::endl;
	  exit(EXIT_FAILURE);
	}  
      if(threshold < 0)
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

template <class InputIterator, class OutputIterator>
OutputIterator run_all_against_all(InputIterator begin, InputIterator end, 
				   OutputIterator out)
{
  Molecular_distance bc;
  std::cout << "Computing all Binet Cauchy kernel scores..." << std::endl;
  boost::timer::progress_display show_progress_1(std::distance(begin, end)*(std::distance(begin, end) - 1) / 2);
  for(InputIterator it = begin; it != end; it++)
    {
      std::vector<double> bcs;
      for(InputIterator jt = it; jt != end; jt++)
	if(it != jt)
	  {
	    bcs.push_back(bc(*it, *jt));
	    ++show_progress_1;
	  }
      *out = bcs;
    }
  return out;
}

#endif
