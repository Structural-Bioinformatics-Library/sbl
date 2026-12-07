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
#ifndef _SBL_MODELS_PARTICLE_ANNOTATOR_COLLECTOR_HPP_
#define _SBL_MODELS_PARTICLE_ANNOTATOR_COLLECTOR_HPP_

/** \file Particle_annotator_collector.hpp
   \brief Collector for models of ParticleAnnotator.
   \author Tom Dreyfus
   \details 
   <b>Namespace</b>: None\n

   <b>Dependency level</b>: 1\n

   <b>Dependency list</b>: None\n
 
   <b>External Dependency list</b> :  

   \li ESBTL

   \li CGAL

   \li boost/serialization
*/

#ifndef _SBL_IO_LOADER_BASE_HPP_
#include <SBL/IO/Loader_base.hpp>
#endif

#ifndef _BOOST_FILESYSTEM_HPP_
#define _BOOST_FILESYSTEM_HPP_
#include <boost/filesystem.hpp>
#endif

#ifndef _STL_STRING_
#define _STL_STRING_
#include <string>
#endif

namespace SBL
{

  namespace Models
  {


    //List of classes
    template <class ParticleAnnotator1, class ParticleAnnotator2>
    class T_Particle_annotator_collector;

    /**
       \sbl_add_package_main_class{ParticleAnnotator, T_Particle_annotator_collector,
       Collector for models of ParticleAnnotator.,
       
       \tparam ParticleAnnotator1 Annotator that will be called in first.
       
       \tparam ParticleAnnotator2 Annotator that will be called in second.
       }
    */
    template <class ParticleAnnotator1, class ParticleAnnotator2>
    class T_Particle_annotator_collector : public SBL::IO::Loader_base
    {

    public:

      typedef T_Particle_annotator_collector<ParticleAnnotator1, ParticleAnnotator2> Self;

      typedef SBL::IO::Loader_base                                              Base;

    private:

      ParticleAnnotator1 m_annotator_1;

      ParticleAnnotator2 m_annotator_2;

    public:

      inline T_Particle_annotator_collector(void)
	: Base()
      {
	Base::set_loader_instance_name("Particle Annotator");
      }

      inline ~T_Particle_annotator_collector(void)
      {
      }

      //! Returns the first annotator of this collector.
      inline ParticleAnnotator1& get_first_annotator(void)
      {
	return this->m_annotator_1;
      }

      //! Returns the second annotator of this collector.
      inline ParticleAnnotator2& get_second_annotator(void)
      {
	return this->m_annotator_2;
      }

      //! Returns the annotator in the collector whose instance name is the input name, or the NULL pointer if there is none.
      inline Base* get_annotator(const std::string& name)
      {
	Base* annotator = NULL;
	if(Base::get_loader_instance_name().compare(name) == 0)
	  return this;
	else
	  {
	    annotator = this->m_annotator_1.get_annotator(name);
	    if(annotator != NULL)
	      return annotator;
	    annotator = this->m_annotator_2.get_annotator(name);
	    if(annotator != NULL)
	      return annotator;
	  }

	return annotator;
      }

      inline bool set_options(boost::program_options::options_description& options)const
      {
	bool b1 = this->m_annotator_1.set_options(options);
	bool b2 = this->m_annotator_2.set_options(options);
	return b1 || b2;
      }

      inline boost::program_options::options_description add_options(void) override
      {
	boost::program_options::options_description options(Base::get_loader_instance_name().c_str());
	this->set_options(options);
	return options;
      }

      inline bool check_options(std::string& message) const override
      {
	if(!this->m_annotator_1.check_options(message))
	  return false;
	if(!this->m_annotator_2.check_options(message))
	  return false;
	return true;
      }

      inline std::string get_output_prefix(void) const override
      {
	return this->m_annotator_1.get_output_prefix() + this->m_annotator_2.get_output_prefix();
      }

      inline bool load(unsigned verbose, std::ostream& out) override
      { 
	bool b1 = this->m_annotator_1.load(verbose, out);
	bool b2 = this->m_annotator_2.load(verbose, out);
	return b1 && b2;
      }

      inline std::string get_name(void) const override
      { 
	return "SBL::Models::T_Particle_annotator_collector";
      }

      template <class Particle>
      void operator()(Particle& p)const
      {
	this->m_annotator_1(p);
	this->m_annotator_2(p);
      }

    };

  }//end namespace Models

}//end namespace SBL

#endif
