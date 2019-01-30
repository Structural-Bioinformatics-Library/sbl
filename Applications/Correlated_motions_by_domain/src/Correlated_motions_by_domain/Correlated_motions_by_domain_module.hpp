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
#ifndef _CORRELATED_MOTIONS_BY_DOMAIN_MODULE_HPP_
#define _CORRELATED_MOTIONS_BY_DOMAIN_MODULE_HPP_

/**
\file Correlated_motions_by_domain_module.hpp
   \brief Module computing the rigid motion between domains and comparing the rotations of the rigid motions.
   \author  Frederic Cazals and Tom Dreyfus
   \details 
   <b>Namespace</b>: Modules\n

   <b>Dependency level</b>: ??\n

   <b>Dependency list</b>: None\n
 
   <b>External Dependency list</b> :

 */

#ifndef _SBL_MODULES_MODULE_BASE_HPP_
#include <SBL/Modules/Module_base.hpp>
#endif

#ifndef _SBL_MODELS_ONE_LABEL_TRAITS_HPP_
#include <SBL/Models/One_label_traits.hpp>
#endif

#ifndef _SBL_MODELS_NO_LABEL_TRAITS_HPP_
#include <SBL/Models/No_label_traits.hpp>
#endif

#ifndef _SBL_MODELS_PARTICLE_WITH_SYSTEM_LABEL_TRAITS_HPP_
#include <SBL/Models/Particle_with_system_label_traits.hpp>
#endif
 
#ifndef _BOOST_TUPLE_TUPLE_COMPARISON_HPP_
#define _BOOST_TUPLE_TUPLE_COMPARISON_HPP_
#include <boost/tuple/tuple_comparison.hpp>
#endif

#ifndef _BOOST_ARCHIVE_XML_OARCHIVE_HPP_
#define _BOOST_ARCHIVE_XML_OARCHIVE_HPP_
#include <boost/archive/xml_oarchive.hpp>
#endif

#ifndef _SBL_IO_VMD_VIEWER_HPP_
#include <SBL/IO/VMD_viewer.hpp>
#endif

#ifndef _SBL_IO_PYMOL_VIEWER_HPP_
#include <SBL/IO/PyMOL_viewer.hpp>
#endif

#ifndef _SBL_IO_POINT_3_MOLECULAR_VIEW_HPP_
#include <SBL/IO/Point_3_molecular_view.hpp>
#endif

#ifndef _SBL_IO_TEXT_MOLECULAR_VIEW_HPP_
#include <SBL/IO/Text_molecular_view.hpp>
#endif
 
//List of classes
template <class ModuleTraits> 
class T_Correlated_motions_by_domain_module; 

/**
   \sbl_add_package_internal_class{Correlated_motions_by_domain, 

   \class T_Correlated_motions_by_domain_module

   \brief Module computing the rigid motion between domains and comparing the rotations of the rigid motions.

   \details Module computing the rigid motion between domains and comparing the rotations of the rigid motions.

   \tparam ModuleTraits Traits class defining the types T_Correlated_motions_by_domain_module::Particle_traits\, T_Correlated_motions_by_domain_module::Particles_container\, T_Correlated_motions_by_domain_module::Get_label_identifier.
   } 
  */
template <class ModuleTraits>
class T_Correlated_motions_by_domain_module : public SBL::Modules::Module_base
{

  //Types

public:

  typedef T_Correlated_motions_by_domain_module<ModuleTraits>            Self;

  typedef SBL::Modules::Module_base                                      Base;

public:

  //! \copydoc T_Correlated_motions_by_domain_traits::Particle_traits
  typedef typename ModuleTraits::Particle_traits                         Particle_traits;

  //! \copydoc T_Correlated_motions_by_domain_traits::Particles_container
  typedef typename ModuleTraits::Particles_container                     Particles_container;

  //! \copydoc T_Correlated_motions_by_domain_traits::Get_label_identifier
  typedef typename ModuleTraits::Get_label_identifier                    Get_label_identifier;

private:

  //! Classifier for primitive mediators' labels.
  typedef typename Particle_traits::Primitive_mediator_classifier        Mediator_classifier;

  //! Type of the partner's identifier.
  typedef typename Get_label_identifier::result_type                     Identifier_type;

  //! \name Attributes
  //! @{
    
private:

  //! Input container of particles.
  Particles_container*   m_particles;

  //! Input functor identifying the labels.
  Get_label_identifier  m_identifier;

  //! \cond INTERNAL_PUBLIC_METHODS

  //! @}
  //! \name Constructors
  //! @{
    
public:

  //! Constructs the module with default parameters, and no input / output..
  inline T_Correlated_motions_by_domain_module(void);

  //! Constructs the module by cloning the parameters but not the input / output.
  inline T_Correlated_motions_by_domain_module(const Self& other);

  //! Deletes the \sbl_eql{\alpha}-complex.
  inline ~T_Correlated_motions_by_domain_module(void);

  //! \endcond

  //! @}
  //! \name Input Accessors
  //! @{
    
public:

  //! Reference to the container of particles.
  inline Particles_container*& get_particles(void);

  //! Reference to the functor labeling the particles.
  inline Get_label_identifier& get_label_identifier(void);

  //! @}
  //! \name Mandatory Requirements
  //! @{
    
public:

  //! \copydoc SBL::Modules::Module_base::run
  inline void run(unsigned verbose, std::ostream& out);

  //! \copydoc SBL::Modules::Module_base::is_runnable
  inline bool is_runnable(void)const;

  //! \copydoc SBL::Modules::Module_base::statistics
  inline void statistics(std::ostream& out);

  //! \copydoc SBL::Modules::Module_base::clone
  inline Self* clone(void)const;

  //! \copydoc SBL::Modules::Module_base::get_name
  inline std::string get_name(void)const;

  //! @}
  //! \name Optional Requirements
  //! @{
    
public:

  //! \copydoc SBL::Modules::Module_base::add_options(void)const
  inline boost::program_options::options_description add_options(void)const;

  //! \copydoc SBL::Modules::Module_base::check_options
  inline bool check_options(std::string& message)const;

  //! \copydoc SBL::Modules::Module_base::get_output_prefix
  inline std::string get_output_prefix(void)const;

  //! \copydoc SBL::Modules::Module_base::report
  inline void report(const std::string& prefix);

  //! @}
  
};//end class T_Correlated_motions_by_domain_module
  
//Implementation

template <class ModuleTraits>
T_Correlated_motions_by_domain_module<ModuleTraits>::
T_Correlated_motions_by_domain_module(void)
  : Base()
{
}

template <class ModuleTraits>
T_Correlated_motions_by_domain_module<ModuleTraits>::
T_Correlated_motions_by_domain_module(const Self& other)
  : Base(other)
{
}

template <class ModuleTraits>
T_Correlated_motions_by_domain_module<ModuleTraits>::
~T_Correlated_motions_by_domain_module(void)
{
}

//!   \endcond

template <class ModuleTraits>
typename T_Correlated_motions_by_domain_module<ModuleTraits>::Particles_container*&
T_Correlated_motions_by_domain_module<ModuleTraits>::
get_particles(void)
{
  return this->m_particles;
}

template <class ModuleTraits>
typename T_Correlated_motions_by_domain_module<ModuleTraits>::Get_label_identifier&
T_Correlated_motions_by_domain_module<ModuleTraits>::
get_label_identifier(void)
{
  return this->m_identifier;
}

template <class ModuleTraits>
void
T_Correlated_motions_by_domain_module<ModuleTraits>::
run(unsigned verbose, std::ostream& out)
{
  // this->run(this->m_particles->begin(), this->m_particles->end(), this->m_graph, Self::s_threshold);
}

template <class ModuleTraits>
bool
T_Correlated_motions_by_domain_module<ModuleTraits>::
is_runnable(void)const
{
  return !this->m_particles->empty();
}

template <class ModuleTraits>
void
T_Correlated_motions_by_domain_module<ModuleTraits>::
statistics(std::ostream& out)
{

}

template <class ModuleTraits>
T_Correlated_motions_by_domain_module<ModuleTraits>*
T_Correlated_motions_by_domain_module<ModuleTraits>::
clone(void)const
{
  return new Self(*this);
}

template <class ModuleTraits>
std::string
T_Correlated_motions_by_domain_module<ModuleTraits>::
get_name(void)const
{
  return "Correlated_motions_by_domain";
}

template <class ModuleTraits>
boost::program_options::options_description
T_Correlated_motions_by_domain_module<ModuleTraits>::
add_options(void)const
{
  boost::program_options::options_description options("Comodo");
  options.add_options()
    // ("interchains-contacts-only",
    //  boost::program_options::bool_switch(&Self::s_only_interchains_contacts)->default_value(false)->implicit_value(true), "Inspect only  interfaces involving different chains")
    // ("bif-threshold",boost::program_options::value<unsigned>(&Self::s_threshold)->default_value(0),"Threshold on the number of atoms at an interface")
    // ("bif-viewer",
    //  boost::program_options::value<std::string>(&Self::s_bif_viewer_name)->default_value("none"), "Viewer for the binary interfaces graph (vmd or pymol or none)")
    ;
  return options;
}

template <class ModuleTraits>
bool
T_Correlated_motions_by_domain_module<ModuleTraits>::
check_options(std::string& message)const
{
  return Base::check_options(message);
}

template <class ModuleTraits>
std::string
T_Correlated_motions_by_domain_module<ModuleTraits>::
get_output_prefix(void)const
{
  std::string prefix = "";
  return prefix;
}

template <class ModuleTraits>
void
T_Correlated_motions_by_domain_module<ModuleTraits>::
report(const std::string& prefix)
{
}

#endif
