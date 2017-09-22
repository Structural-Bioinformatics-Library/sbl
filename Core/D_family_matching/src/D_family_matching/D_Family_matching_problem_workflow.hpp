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
// Author(s)     : Frédéric Cazals
//                 Tom Dreyfus
//                 Romain Tetley
// Contact       : sbl-contact@inria.fr
//                
//                
#ifndef D_FAMILY_MATCHING_PROBLEM_WORKFLOW_HPP_
#define D_FAMILY_MATCHING_PROBLEM_WORKFLOW_HPP_
  
#ifndef _BOOST_ARCHIVE_XML_OARCHIVE_HPP_
#define _BOOST_ARCHIVE_XML_OARCHIVE_HPP_
#include <boost/archive/xml_oarchive.hpp>
#endif

#ifndef _BOOST_ARCHIVE_XML_IARCHIVE_HPP_
#define _BOOST_ARCHIVE_XML_IARCHIVE_HPP_
#include <boost/archive/xml_iarchive.hpp>
#endif

#ifndef SBL_MODULES_MODULE_BASED_WORKFLOW_HPP_
#define SBL_MODULES_MODULE_BASED_WORKFLOW_HPP_
#include <SBL/Modules/Module_based_workflow.hpp>
#endif

//Standard libraries

#ifndef _STL_MAP_
#define _STL_MAP_
#include <map>
#endif

#ifndef _STL_MATH_H_
#define _STL_MATH_H_
#include <math.h>
#endif

#ifndef _BOOST_FILESYSTEM_PATH_HPP_
#define _BOOST_FILESYSTEM_PATH_HPP_
#include <boost/filesystem/path.hpp>
#endif

#ifndef _BOOST_RANDOM_VARIATE_GENERATOR_HPP_
#define _BOOST_RANDOM_VARIATE_GENERATOR_HPP_
#include <boost/random/variate_generator.hpp>
#endif

#ifndef _BOOST_RANDOM_MERSENNE_TWISTER_HPP_
#define _BOOST_RANDOM_MERSENNE_TWISTER_HPP_
#include <boost/random/mersenne_twister.hpp>
#endif

#ifndef _BOOST_RANDOM_POISSON_DISTRIBUTION_HPP_
#define _BOOST_RANDOM_POISSON_DISTRIBUTION_HPP_
#include <boost/random/poisson_distribution.hpp>
#endif

#ifndef _BOOST_RANDOM_UNIFORM_SMALLINT_HPP_
#define _BOOST_RANDOM_UNIFORM_SMALLINT_HPP_
#include <boost/random/uniform_smallint.hpp>
#endif

#include <sstream>
#include <fstream>
#include <iostream>

#ifndef _SBL_CADS_SOLUTION_COMPUTERS_HPP_
#include <SBL/CADS/Solution_computers.hpp>
#endif

#ifndef _SBL_MODULES_D_FAMILY_MATCHING_MODULE_HPP_
#include <SBL/Modules/D_Family_matching_module.hpp>
#endif

#ifndef _SBL_MODULES_RST_MST_D_FAMILY_MATCHING_MODULE_HPP_
#include <SBL/Modules/RST_MST_D_Family_matching_module.hpp>
#endif

//List of classes
template <class Traits> 
class T_D_Family_matching_problem_workflow;

template <class Traits>
class T_D_Family_matching_problem_workflow
{

  //Types
  
  typedef typename Traits::Graph_loader                                         File_loader;

private:
  
  //! \copydoc SBL::Modules::Module_based_workflow::Vertex
  typedef typename SBL::Modules::Module_based_workflow::Vertex                  Workflow_vertex;

  typedef typename Traits::Graph                                                Graph;

  // typedef T_MST_Solution_computer<typename Traits::Graph>                       MST_Solution_computer;

  // typedef T_D_Family_matching_module<Traits, T_MST_Solution_computer>   D_Family_matching_module;

  // typedef SBL::Modules::T_D_Family_matching_module<Traits, SBL::CADS::T_RST_solution_computer>   D_Family_matching_module;

  typedef SBL::Modules::T_RST_MST_D_Family_matching_module<Traits>   D_Family_matching_module;

  //! \name Attributes
  //! @{

private:

  //! Instance of the workflow representing this generic application.
  SBL::Modules::Module_based_workflow         m_workflow;

  Workflow_vertex                             m_kd_matching;

  static File_loader*                         s_file_loader;               
  
  //! @}
  // \name Constructor
  //! @{

public:

  //! Initializes the workflow by setting the application name, the help, and building the workflow graph.
  inline T_D_Family_matching_problem_workflow(const std::string& application_name, const std::string& specific_help);

  
  //! \cond INTERNAL_PUBLIC_METHODS

  //! @}
  //! \name Public methods
  //! @{

public:

  //! Starts the workflow by reading the command line options, and pushing the start vertex on the stack
  inline void start(int argc, char *argv[]);

  //! Initialize the workflow
  inline void initialize(void);

public:
  
  //! Build a custom prefix for the output names
  inline std::string make_prefixed_filename(const std::string& name);
  
  //! Initializes the workflow by adding loaders, modules, and flows.
  inline void build(void);

  inline void serialize_solution();
  
  //
  //! @}
  //

};//end class T_D_Family_matching_problem

//Implementation

template <class Traits>
typename T_D_Family_matching_problem_workflow<Traits>::File_loader*
T_D_Family_matching_problem_workflow<Traits>::s_file_loader;

//Constructors

template <class Traits>
T_D_Family_matching_problem_workflow<Traits>::
T_D_Family_matching_problem_workflow(const std::string& application_name, const std::string& specific_help)
  : m_workflow(application_name)
{
  this->m_workflow.add_helper("Cluster_matching is an application to compare two clustering of the same data set.\n" + specific_help);
  
  this->build();
}

//! \cond INTERNAL_PUBLIC_METHODS

template <class Traits>
void
T_D_Family_matching_problem_workflow<Traits>::
start(int argc, char *argv[])
{
  this->m_workflow.parse_command_line(argc, argv);
  this->m_workflow.load();
  this->initialize();
  this->m_workflow.start();
}


template <class Traits>
void
T_D_Family_matching_problem_workflow<Traits>::
initialize(void)
{
  D_Family_matching_module& kd_family_matching = (D_Family_matching_module&) this->m_workflow.get_module(m_kd_matching);
  kd_family_matching.get_graph() = this->s_file_loader->get_graph();
}

template <class Traits>
std::string
T_D_Family_matching_problem_workflow<Traits>::
make_prefixed_filename(const std::string& name)
{
  std::string prefix = this->m_workflow.get_output_prefix();
  std::ostringstream filename;
  filename << prefix << "_" << name;
  return filename.str();
}


template <class Traits>
void
T_D_Family_matching_problem_workflow<Traits>::
build(void)
{
  this->m_kd_matching = this->m_workflow.template register_module<D_Family_matching_module>("KD Family matching");
  this->s_file_loader = this->m_workflow.template add_loader<File_loader>("Graph File Loader");

  this->m_workflow.set_end_module(m_kd_matching);
  this->m_workflow.set_start_module(m_kd_matching);
}


template <class Traits>
void
T_D_Family_matching_problem_workflow<Traits>::
serialize_solution()
{
  D_Family_matching_module& kd_matching = (D_Family_matching_module&) this->m_workflow.get_module(this->m_kd_matching);

  //Print solution graph
  std::ofstream gout(this->make_prefixed_filename("graph.dot").c_str());
  kd_matching.print_graph(gout);

  //Print meta clusters
  std::ofstream mout1(this->make_prefixed_filename("clust1_meta_clusters.txt").c_str());
  kd_matching.write_meta_cluster_mapping(mout1, 1);

  std::ofstream mout2(this->make_prefixed_filename("clust2_meta_clusters.txt").c_str());
  kd_matching.write_meta_cluster_mapping(mout2, 2);

  //Serialize
  std::ofstream out(this->make_prefixed_filename("k_family_matching.xml").c_str());
  { //To make sure the archive closes
    
  boost::archive::xml_oarchive ar(out);
  ar & boost::serialization::make_nvp("d_family_matching", kd_matching);
  
  } //To make sure the archive closes

  out.close();
  gout.close();
  mout1.close();
  mout2.close();
}



#endif
