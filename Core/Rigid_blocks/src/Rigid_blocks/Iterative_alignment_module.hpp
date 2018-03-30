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
//                 Romain Tetley <romain.tetley@inria.fr>
//                
//                
#ifndef _ITERATIVE_ALIGNMENT_MODULE_HPP_
#define _ITERATIVE_ALIGNMENT_MODULE_HPP_

#ifndef _SBL_MODULES_MODULE_BASE_HPP_
#include <SBL/Modules/Module_base.hpp>
#endif

#ifndef _SBL_IO_VMD_VIEWER_HPP_
#include <SBL/IO/VMD_viewer.hpp>
#endif

#ifndef _SBL_IO_PYMOL_VIEWER_HPP_
#include <SBL/IO/PyMOL_viewer.hpp>
#endif

#ifndef _BOOST_ARCHIVE_XML_OARCHIVE_HPP_
#define _BOOST_ARCHIVE_XML_OARCHIVE_HPP_
#include <boost/archive/xml_oarchive.hpp>
#endif

#ifndef _BOOST_ARCHIVE_XML_IARCHIVE_HPP_
#define _BOOST_ARCHIVE_XML_IARCHIVE_HPP_
#include <boost/archive/xml_iarchive.hpp>
#endif

#ifndef _SBL_MODULES_ALIGNMENT_STRUCTURES_MODULE_HPP_
#include <SBL/Modules/Alignment_structures_module.hpp>
#endif

//List of classes
template <class ModuleTraits> class T_Iterative_alignment_module;

template <class ModuleTraits>
class T_Iterative_alignment_module :
  public SBL::Modules::T_Alignment_structures_module<ModuleTraits, typename ModuleTraits::Iterative_aligner_engine>
{

  //Types

public:

  typedef T_Iterative_alignment_module<ModuleTraits>                                          Self;

  typedef typename ModuleTraits::Iterative_aligner_engine                                     Iterative_aligner_engine;

  typedef SBL::Modules::T_Alignment_structures_module<ModuleTraits, Iterative_aligner_engine> Base;

  typedef typename Base::Aligner_algorithm::Seed_type                                         Seed_type;

  typedef typename Base::Aligner_algorithm::Seeder                                            Seeder;





private:

  std::vector<Seed_type> m_seeds;
  
  //! \cond INTERNAL_PUBLIC_METHODS
  
  //! @}
  //! \name Constructors / Destructors
  //! @{
  
public:
  
  //! Constructs the module with default parameters, and no input / output..
  inline T_Iterative_alignment_module(void);
  
  //! Constructs the module by cloning the parameters but not the input / output.
  inline T_Iterative_alignment_module(const Self& other);
  
  //! \endcond
  
public:

  //! \copydoc SBL::Modules::Module_base::run
  inline void run(unsigned verbose, std::ostream& out);

  inline std::vector<Seed_type>& get_seeds() {return this->m_seeds; };

  //! \copydoc SBL::Modules::Module_base::add_options
  inline boost::program_options::options_description add_options() const;

  // //! \copydoc SBL::Modules::Module_base::get_name
  // inline std::string get_name(void)const;
  
};//end class T_Iterative_alignment_module

//Implementation


//! \cond INTERNAL_PUBLIC_METHODS

template <class ModuleTraits>
T_Iterative_alignment_module<ModuleTraits>::
T_Iterative_alignment_module(void)
  : Base()
{
}

template <class ModuleTraits>
T_Iterative_alignment_module<ModuleTraits>::
T_Iterative_alignment_module(const Self& other)
  : Base()
{
}

//! \endcond

template <class ModuleTraits>
boost::program_options::options_description
T_Iterative_alignment_module<ModuleTraits>::
add_options(void)const
{
  boost::program_options::options_description program_options("Iterative alignment");
  Base::Aligner_algorithm::add_options(program_options);
  return program_options;
}

template <class ModuleTraits>
void
T_Iterative_alignment_module<ModuleTraits>::
run(unsigned verbose, std::ostream& out)
{

  //Initialize the seeder with the current seeds
  //this->get_aligner_algorithm().get_seeder() = new Seeder();
  this->get_aligner_algorithm().get_seeder().get_seeds() = this->m_seeds;

  //Initialize the engine
  this->initialize_engine();

  //Align
  this->get_alignment_engine()->align();
}

#endif

