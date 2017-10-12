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
#include <boost/progress.hpp>
#endif

#ifndef _BOOST_PROGRAM_OPTIONS_HPP_
#define _BOOST_PROGRAM_OPTIONS_HPP_
#include <boost/program_options.hpp>
#endif

#ifndef _CGAL_CARTESIAN_H_
#define _CGAL_CARTESIAN_H_
#include <CGAL/Cartesian.h>
#endif

#ifndef _CGAL_CARTESIAN_D_H_
#define _CGAL_CARTESIAN_D_H_
#include <CGAL/Cartesian_d.h>
#endif

#ifndef _STL_FSTREAM_
#define _STL_FSTREAM_
#include <fstream>
#endif

#ifndef _STL_IOSTREAM_
#define _STL_IOSTREAM_
#include<iostream>
#endif

#ifndef _CSB_BINET_CAUCHY_KERNEL_SCORE_HPP_
#define _CSB_BINET_CAUCHY_KERNEL_SCORE_HPP_
#include <SBL/CSB/Binet_Cauchy_kernel_score.hpp>
#endif

#ifndef _MODELS_ATOM_WITH_HIERARCHICAL_INFO_AND_ANNOTATIONS_TRAITS_HPP_
#define _MODELS_ATOM_WITH_HIERARCHICAL_INFO_AND_ANNOTATIONS_TRAITS_HPP_
#include <SBL/Models/Atom_with_hierarchical_info_and_annotations_traits.hpp>
#endif

// #ifndef _MODELS_ATOM_WITH_FLAT_INFO_AND_ANNOTATIONS_TRAITS_HPP_
// #define _MODELS_ATOM_WITH_FLAT_INFO_AND_ANNOTATIONS_TRAITS_HPP_
// #include <SBL/Models/Atom_with_flat_info_and_annotations_traits.hpp>
// #endif

#ifndef _MODELS_DOMAIN_LABEL_TRAITS_HPP_
#define _MODELS_DOMAIN_LABEL_TRAITS_HPP_
#include <SBL/Models/Domain_label_traits.hpp>
#endif

#ifndef _MODELS_PDB_FILE_LOADER_HPP_
#define _MODELS_PDB_FILE_LOADER_HPP_
#include <SBL/Models/PDB_file_loader.hpp>
#endif


#ifndef _SBL_IO_PRIMITIVE_LABELS_LOADER_HPP_
#include <SBL/IO/Primitive_labels_loader.hpp>
#endif


#ifndef SBL_CSB_ALIGNMENT_ENGINE_STRUCTURES_APURVA_HPP_
#define SBL_CSB_ALIGNMENT_ENGINE_STRUCTURES_APURVA_HPP_
#include <SBL/CSB/Alignment_engine_structures_apurva.hpp>
#endif


#include <boost/iterator/indirect_iterator.hpp>

#include "Subdomain_comparator.hpp"

#include "residue_to_one_letter_code.hpp"

typedef Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic>                                 Matrix;

typedef CGAL::Cartesian<double>                                                               K3;

typedef K3::Point_3                                                                           Point_3;

typedef CGAL::Cartesian_d<double>                                                             K;

typedef K::FT                                                                                 FT;

typedef K::Point_d                                                                            Point_d;

typedef Point_d                                                                               Conformation;

typedef SBL::CSB::T_Binet_Cauchy_kernel_score<Conformation>                                   BC_score;

typedef SBL::CSB::T_Least_RMSD_cartesian<Conformation>                                        Least_RMSD;

typedef SBL::Models::T_Atom_with_hierarchical_info_and_annotations_traits<>                   Particle_traits;

typedef SBL::Models::Domain_label_traits                                                      Partner_label_traits;

typedef typename Particle_traits::Molecular_system                                            Molecular_system;

typedef typename Molecular_system::Residue                                                    Residue;

typedef typename Molecular_system::Model                                                      Molecular_model;


//XRT: Their probably is a more elegant way of doing this...
bool all_to_all = false;
  
// --------------------------- Alignment residue (for Apurva) -------------------------------//
  
class Alignment_residue
{
    
public:
    
  typedef char Residue_name;
    
private:
    
  Residue* m_res;
  double   m_x;
  double   m_y;
  double   m_z;

public:
    
  inline Alignment_residue(const Alignment_residue& other)
    : m_res(other.m_res),
      m_x(other.m_x),
      m_y(other.m_y),
      m_z(other.m_z)
  {
  }
    
  inline Alignment_residue()
    : m_res(NULL),
      m_x(0),
      m_y(0),
      m_z(0)
  {
  }
    
  inline Alignment_residue(Residue& res)
    : m_res(&res),
      m_x(0),
      m_y(0),
      m_z(0)
  {
    this->set_coordinates(this->m_res->atoms_begin(), this->m_res->atoms_end());
  }
    
private:
    
  template <class InputIterator>
  inline void set_coordinates(InputIterator begin, InputIterator end)
  {
    for(InputIterator it = begin; it != end; it++)
      if((*it).atom_name().compare("CA") == 0)
	{
	  this->m_x = (*it).x();
	  this->m_y = (*it).y();
	  this->m_z = (*it).z();
	  break;
	}
  }
    
public:
    
  inline Residue* residue(void){return this->m_res;}
  inline const Residue* residue(void)const{return this->m_res;}
  inline Residue_name get_name(void)const{return residue_to_one_letter_code(*this->m_res);}
  inline double x(void)const{return this->m_x;}
  inline double y(void)const{return this->m_y;}
  inline double z(void)const{return this->m_z;}
  inline unsigned residue_sequence_number(void)const{return this->m_res->residue_sequence_number();}

  template <class Viewer>
  inline static void Molecular_view(Viewer& viewer, Alignment_residue& other)
  {
    SBL::IO::Molecular_view<Viewer, Residue>(viewer, *other.residue());
  }

  template <class Archive>
  inline void serialize(Archive& ar, const unsigned BOOST_PFTO int version)
  {
    typename Residue::Atoms_iterator a_it;

    for(a_it = m_res->atoms_begin(); a_it != m_res->atoms_end(); a_it++)
      ar & boost::serialization::make_nvp("atom", *a_it);
  }
    
};

//------------------------ Structure (for Apurva) ------------------------------------------//

class Structure : public std::vector<Alignment_residue>
{
    
public:

  typedef std::vector<Alignment_residue>               Base;
    
  typedef Alignment_residue                            Alignment_unit;
  typedef typename Alignment_residue::Residue_name     Alignment_unit_name;
  typedef int                                          Alignment_unit_rep;

  inline Structure(){};
    
  template <class InputIterator>
  inline Structure(InputIterator begin, InputIterator end)
  {
    std::copy(begin, end, std::back_inserter(*this));
  }

    
  template <class Archive>
  void serialize(Archive& ar, const unsigned BOOST_PFTO int version)
  {
    boost::serialization::serialize(ar, boost::serialization::base_object<Base>(*this), version);
    // ar & boost::serialization::base_object<Base>(*this, version);
  }
};


typedef T_Specialized_structure_accessor<Structure>                                           Specialized_structure_accessor;

//The alignment engine! Builds structural alignments using Apurva
typedef SBL::CSB::T_Alignment_engine_structures_apurva<Structure>                             Alignment_engine;

typedef T_Subdomain_comparator<Structure, Least_RMSD,
                               Partner_label_traits,
                               Alignment_engine>                                              Subdomain_comparator;

typedef SBL::Models::T_PDB_file_loader<Molecular_system>                                      File_loader;

typedef SBL::IO::T_Primitive_labels_loader<Partner_label_traits>                              Labels_loader;


//end of typedefs


void parse_command_line(int argc, char*argv[], File_loader& fl, Labels_loader* ll)
{
  try
    {
      boost::program_options::options_description desc("Options");
      desc.add_options()
        ("help,h","Print this help message.")
        ("all", "Compare all structures independent of their labeling");
      
      desc.add(fl.add_options());
      desc.add(ll->add_options());
      boost::program_options::variables_map vm;        
      boost::program_options::command_line_parser parser(argc,argv);
      parser.allow_unregistered().options(desc);
      boost::program_options::parsed_options parsed=parser.run();
      boost::program_options::store(parsed, vm);
      boost::program_options::notify(vm); // recognized options
      
      if(vm.count("help"))
        {
          std::cerr << "Compute the distance (Binet-Cauchy or lRMSD) between the subdomains of the two chains passed as parameter." << std::endl;
          std::cerr << desc << std::endl;
          exit(EXIT_SUCCESS);
        }
      
      if(vm.count("all"))
        {
          std::cout << "Launching an all to all subdomain comparison..." << std::endl;
          all_to_all = true;
        }  
      
      std::string message;
      if(!fl.check_options(message))
        {
          std::cerr << message << std::endl;
          exit(EXIT_FAILURE);
        }
      if(!ll->check_options(message))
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


int main(int argc, char *argv[])
{
  File_loader fl;
  Subdomain_comparator* comp;
  Labels_loader* ll = new Labels_loader();
  
  parse_command_line(argc, argv, fl, ll);
  fl.load(true, std::cout);
  ll->load(true, std::cout);
  std::vector<Molecular_model*> models;
  std::vector<string> partner_names;
  if(fl.get_number_of_loaded_geometric_models() >= 2)
    for(unsigned i = 0; i < fl.get_number_of_loaded_geometric_models(); i++)
      {
        models.push_back(&fl.get_geometric_model(i));
        boost::filesystem::path p(fl.get_input_file_name(i));
        partner_names.push_back(p.stem().string());
      }
  comp = new Subdomain_comparator(boost::make_indirect_iterator(models.begin()), boost::make_indirect_iterator(models.end()), &ll->get_partner_classifier());
  comp->set_partner_names(partner_names.begin(), partner_names.end());
  comp->run(all_to_all);
  
}


#endif
