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
//                 Tom Dreyfus <tom.dreyfus@inria.fr>
//                
//                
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

#ifndef _STL_FSTREAM_
#define _STL_FSTREAM_
#include <fstream>
#endif

#ifndef _SBL_CSB_LEAST_RMSD_CARTESIAN_HPP_
#include <SBL/CSB/Least_RMSD_cartesian.hpp>
#endif

#ifndef _SBL_MODELS_CONFORMATION_TRAITS_POINT_D_HPP_
#include <SBL/Models/Conformation_traits_point_d.hpp>
#endif

#ifndef _SBL_MODELS_CONFORMATION_TRAITS_VECTOR_HPP_
#include <SBL/Models/Conformation_traits_vector.hpp>
#endif

#include<iostream>

typedef Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic>  Matrix;
typedef CGAL::Cartesian<double>                              K3;
typedef K3::Point_3                                          Point_3;
typedef CGAL::Cartesian_d<double>                            K;
typedef K::FT                                                FT;
typedef K::Point_d                                           Point_d;
typedef Point_d                                              Conformation;
typedef SBL::CSB::T_Least_RMSD_cartesian<Conformation>       LRMSD;
typedef SBL::GT::T_Point_cloud_rigid_registration_3<FT>      Registration_3;

//i===============================================================================
// Command line parsers
//i===============================================================================
template <class MolecularGeometryLoader>
void parse_command_line(int argc, char*argv[], MolecularGeometryLoader& loader, bool& list_values, bool& save_registered_conformations)
{
  try
    {
      boost::program_options::options_description desc("Options");
      desc.add_options()
	("help,h","Print this help message.")
	("list,l", boost::program_options::bool_switch(&list_values)->default_value(false)->implicit_value(true),
	 "List individual lrmsd values")
	("registered-conformations,r", 
	 boost::program_options::bool_switch(&save_registered_conformations)->default_value(false)->implicit_value(true),
	 "Save in a file the registered conformations")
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
void parse_command_line_pdb_pair(int argc, char*argv[], MolecularGeometryLoader& loader, int& grain_mode, bool& verbose, bool& dump_xyz, bool& skip_chain_ids)
{
  try
    {
      boost::program_options::options_description desc("Options");
      desc.add_options()
	("help,h","Print this help message.")
	("grain-mode", 
	 boost::program_options::value(&grain_mode)->default_value(0),
   "Grain mode :\n\t-- 0 for c-alpha (default)\n\t-- 1 for back-bone atoms\n\t-- 2 for heavy atoms\n\t-- 3 for all atoms (hydrogens should be in the same order)")
	("xyz",  boost::program_options::bool_switch(&dump_xyz)->implicit_value(true)->default_value(false), "Dump xyz coords of points involved in the lRMSD calculation into file1.yz and file2.xyz")
	("verbose,v",  boost::program_options::bool_switch(&verbose)->implicit_value(true)->default_value(false), "Dump stats for PDB files loaded")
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
	  std::cerr << "Compute the least-RMSD between the first specified PDB and the second one. Use the '--filename' option twice to specify the two PDB files." << std::endl;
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
void parse_command_line_pdb_models(int argc, char*argv[], MolecularGeometryLoader& loader, int& grain_mode)
{
  try
    {
      boost::program_options::options_description desc("Options");
      desc.add_options()
	("help,h","Print this help message.")
	("grain-mode", 
	 boost::program_options::value(&grain_mode)->default_value(0),
   "Grain mode :\n\t-- 0 for c-alpha (default)\n\t-- 1 for back-bone atoms\n\t-- 2 for heavy atoms\n\t-- 3 for all atoms (hydrogens should be in the same order)");

      desc.add(loader.add_options());
      boost::program_options::variables_map vm;        
      boost::program_options::command_line_parser parser(argc,argv);
      parser.allow_unregistered().options(desc);
      boost::program_options::parsed_options parsed=parser.run();
      boost::program_options::store(parsed, vm);
      boost::program_options::notify(vm); // recognized options
      
      if(vm.count("help"))
	{
	  std::cerr << "Compute the least-RMSD between all the models of the input PDB file." << std::endl;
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
	 "List individual lrmsd values");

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
	 "Set a threshold for the lrmsd when comparing conformations.");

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

//i===============================================================================
// Various utilities
//i===============================================================================

// translates p from the centroid and stores the result into M
template <class PointD>
void compute_centered_matrix(const PointD& p, Matrix& M)
{
  assert(p.dimension() % 3 == 0);

  std::list<Point_3> points;
  for(unsigned i = 0; i < p.dimension(); i += 3)
    points.push_back(Point_3(p[i], p[i+1], p[i+2]));

  Point_3 centroid = CGAL::centroid(points.begin(), points.end());
  for(unsigned i = 0; i < p.dimension(); i++)
    M(i % 3, i / 3) = p[i] - centroid[p.dimension() % 3]; 

}

// Optimal rotation matrix to superimpose M onto ref; store the result into res
void compute_rotated_matrix(int dimension, const Matrix& ref, const Matrix& M, Matrix& res)
{
  // 2. opt translation
  // 2a. Covariance matrix C = M1 * M2^t; then, decompose C as C = V S W^t
  Matrix C  = ref * M.transpose();

  // Computes / recomputes the SVD decomposition C = V S W^*
  Eigen::JacobiSVD<Matrix> svd(C, Eigen::ComputeFullU | Eigen::ComputeFullV);
  Matrix V = svd.matrixU();
  Matrix W = svd.matrixV();
  assert(CGAL::sign((W*V.transpose()).determinant()) == CGAL::sign(C.determinant()));

  Matrix E(dimension, dimension);
  for(unsigned i = 0; i < dimension; i++)
    for(unsigned j = 0; j < dimension; j++)
      if(i == j && i + 1 < dimension)
	E(i, j) = 1;
      else if(i == j && i + 1 == dimension)
	E(i, j) = CGAL::sign(C.determinant());
      else
	E(i, j) = 0;
    
  // Finally, the optimation rigid motion
  Matrix U = W * E * V.transpose();

  res = U.transpose()*M;
}

// Conformations are Point_d; align all (but the first) onto the first, and compute
// the bounding box of the aligned conformations
template <class InputIterator>
void compute_bounding_box(InputIterator begin, InputIterator end)
{
  assert(std::distance(begin, end) > 0);
  assert(begin->dimension() % 3 == 0);

  unsigned n = std::distance(begin, end); // number of conformations
  unsigned dim = begin->dimension();      // dimension of the space of conformations

  // one matrix per conformation
  std::list<Matrix> centered_matrices;
  for(InputIterator it = begin; it != end; it++)
    {
      Matrix M(3, (begin->dimension() / 3));
      compute_centered_matrix(*it, M);
      centered_matrices.push_back(M);
    }
    
  // one matrix per conformation
  std::list<Matrix> rotated_matrices;
  for(std::list<Matrix>::const_iterator it = centered_matrices.begin(); it != centered_matrices.end(); it++)
    if(it == centered_matrices.begin())
      rotated_matrices.push_back(*it);
    else
      {
	Matrix M(3, (begin->dimension() / 3));
	compute_rotated_matrix(3, *centered_matrices.begin(), *it, M);
	rotated_matrices.push_back(M);
      }
    
  // corners of the bounding box
  std::vector<double> min(dim, 0.);
  std::vector<double> max(dim, 0.);
  for(typename std::list<Matrix>::const_iterator it = rotated_matrices.begin(); it != rotated_matrices.end(); it++)
    for(unsigned j = 0; j < dim; j++)
      {
	if(it == centered_matrices.begin() || (*it)(j % 3, j / 3) < min[j])
	  min[j] = (*it)(j % 3, j / 3);
	if(it == centered_matrices.begin() || (*it)(j % 3, j / 3) > max[j])
	  max[j] = (*it)(j % 3, j / 3);
      }

  // we also store the index, to know which direction yields the min/max/median value
  std::multimap<double, unsigned> lengths;
  for(unsigned i = 0; i < min.size(); i++)
    lengths.insert(std::make_pair(max[i] - min[i], i));

  typename std::multimap<double, unsigned>::const_iterator median = lengths.begin();
  std::advance(median, lengths.size() / 2);

  double mean = 0;
  for(typename std::multimap<double, unsigned>::const_iterator it = lengths.begin(); it != lengths.end(); it++)
    mean += it->first / lengths.size();

  std::cout << "min length in bounding box: " << lengths.begin()->first << std::endl;
  std::cout << "median length in bounding box: " << median->first << std::endl;
  std::cout << "max length in bounding box: " << lengths.rbegin()->first << std::endl;
  std::cout << "mean length in bounding box: " << mean << std::endl;

  // make sure that 
  if(dim %3 == 0){
    int n_atoms = dim/3;
    std::cout << "\nAssuming that the number of particles is the dimension / 3 i.e. " << n_atoms << std::endl;
    
    std::cout << "min length in bounding box normlized by sqrt(num_atoms): " << lengths.begin()->first/sqrt(1.*n_atoms) << std::endl;
    std::cout << "median length in bounding box normlized by sqrt(num_atoms): " << median->first/sqrt(1.*n_atoms) << std::endl;
    std::cout << "max length in bounding box normlized by sqrt(num_atoms): " << lengths.rbegin()->first/sqrt(1.*n_atoms) << std::endl;
    std::cout << "mean length in bounding box normlized by sqrt(num_atoms): " << mean/sqrt(1.*n_atoms) << std::endl;
  }

  //todo: compute the bounding box using CGAL
}

template <class Conformation, class InputIterator>
void run_first_against_others(const Conformation& ref, InputIterator begin, InputIterator end, bool list_values, bool save_registered_conformations)
{
  LRMSD lrmsd;
  if(begin == end) return;

  boost::progress_display* show_progress = NULL;
  if(!list_values)
    show_progress = new boost::progress_display(std::distance(begin, end));
    
  
  // first structure is the reference one
  InputIterator it = begin; it++;

  std::multiset<double> distances;
  double sum = 0.;
  std::ofstream* out = NULL;

  for(unsigned i = 1; it != end; i++, it++){
    double d = lrmsd(ref, *it); sum += d;
    if (list_values)
      std::cout << "LRMSD between ref and " << (i+1) << "th conformations: " << d << std::endl;
    else 
      ++(*show_progress);
    if(save_registered_conformations)
      {
	if(out == NULL)
	  out = new std::ofstream("registered_conformations.txt");
	std::vector<FT> points_registered;
	Registration_3()(ref.dimension(), ref.cartesian_begin(), ref.cartesian_end(),
			 (*it).dimension(), (*it).cartesian_begin(), (*it).cartesian_end(), std::back_inserter(points_registered));
	*out << points_registered.size();
	for(unsigned j = 0; j < points_registered.size(); j++)
	  *out << " " << points_registered[j];
	*out << std::endl;
      }
    distances.insert(d);
  }

  if(out != NULL)
    delete out;
  if(show_progress != NULL)
    delete show_progress;

  typename std::multiset<double>::const_iterator median = distances.begin();
  std::advance(median, distances.size() / 2);

  std::cout << "\nmin lrmsd:    " << *distances.begin() << std::endl;
  std::cout << "median lrmsd: " << *median << std::endl;
  std::cout << "max lrmsd:    " << *distances.rbegin() << std::endl;
  std::cout << "mean   lrmsd: " << (sum / std::distance(distances.begin(), distances.end())) << std::endl;
 
  std::cout << std::endl;
}

template <class InputIterator, class OutputIterator>
OutputIterator run_all_against_all(InputIterator begin, InputIterator end, 
				   OutputIterator out)
{
  LRMSD lrmsd;
  std::cout << "Computing all lrmsd..." << std::endl;
  boost::progress_display show_progress_1(std::distance(begin, end)*(std::distance(begin, end) - 1) / 2);
  for(InputIterator it = begin; it != end; it++)
    {
      std::vector<double> lrmsds;
      for(InputIterator jt = it; jt != end; jt++)
	if(it != jt)
	  {
	    lrmsds.push_back(lrmsd(*it, *jt));
	    ++show_progress_1;
	  }
      *out = lrmsds;
    }
  return out;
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

// translates p from the centroid and stores the result into M
template <class InputIterator>
Conformation compute_centroid_per_atom_without_registration(InputIterator begin, InputIterator end)
{
  assert(begin != end);
  assert(begin->dimension() % 3 == 0);
  std::list<FT> centroid_coordinates;
  for(unsigned i = 0; i < begin->dimension(); i+=3)
    {
      std::list<Point_3> atom_in_conformations;
      for(InputIterator it = begin; it != end; it++)
	atom_in_conformations.push_back(Point_3((*it)[i], (*it)[i+1], (*it)[i+2]));
      Point_3 centroid = CGAL::centroid(atom_in_conformations.begin(), atom_in_conformations.end());
      centroid_coordinates.push_back(centroid.x());
      centroid_coordinates.push_back(centroid.y());
      centroid_coordinates.push_back(centroid.z());
    }

  return Conformation(centroid_coordinates.size(), centroid_coordinates.begin(), centroid_coordinates.end());
}

// translates p from the centroid and stores the result into M
template <class InputIterator>
Conformation compute_centroid_per_atom_with_registration(InputIterator begin, InputIterator end)
{
  assert(begin != end);
  assert(begin->dimension() % 3 == 0);

  //compute centered matrices
  std::list<Matrix> centered_matrices;
  for(InputIterator it = begin; it != end; it++)
    {
      Matrix M(3, (begin->dimension() / 3));
      compute_centered_matrix(*it, M);
      centered_matrices.push_back(M);
    }
    
  //compute roated matrices (rigid registration done over the first conformation)
  std::list<Matrix> rotated_matrices;
  for(std::list<Matrix>::const_iterator it = centered_matrices.begin(); it != centered_matrices.end(); it++)
    if(it == centered_matrices.begin())
      rotated_matrices.push_back(*it);
    else
      {
	Matrix M(3, (begin->dimension() / 3));
	compute_rotated_matrix(3, *centered_matrices.begin(), *it, M);
	rotated_matrices.push_back(M);
      }

  //compute centroid for each atom
  std::list<FT> centroid_coordinates;
  for(unsigned i = 0; i < begin->dimension(); i+=3)
    {
      std::list<Point_3> atom_in_conformations;
      for(std::list<Matrix>::const_iterator it = rotated_matrices.begin(); it != rotated_matrices.end(); it++)
	atom_in_conformations.push_back(Point_3((*it)(0, i/3), (*it)(1, i/3), (*it)(2, i/3)));
      Point_3 centroid = CGAL::centroid(atom_in_conformations.begin(), atom_in_conformations.end());
      centroid_coordinates.push_back(centroid.x());
      centroid_coordinates.push_back(centroid.y());
      centroid_coordinates.push_back(centroid.z());
    }
  
  return Conformation(centroid_coordinates.size(), centroid_coordinates.begin(), centroid_coordinates.end());
}

#endif
