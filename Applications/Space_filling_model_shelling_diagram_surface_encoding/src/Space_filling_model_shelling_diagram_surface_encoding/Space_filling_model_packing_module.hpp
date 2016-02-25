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
#ifndef _SPACE_FILLING_MODEL_PACKING_MODULE_HPP_
#define _SPACE_FILLING_MODEL_PACKING_MODULE_HPP_

/**
   \file Space_filling_model_packing_module.hpp

   \brief Traits class defining the types for encoding the shelling diagram of the binding patches at the interface between two partners.

   \author Tom Dreyfus

*/

//Biological models

#ifndef _SBL_IO_HIERARCHICAL_SERIALIZATION_XML_ARCHIVE_HPP_
#include <SBL/IO/Multiple_archives_serialization_xml_archive.hpp>
#endif

#ifndef _STL_IOSTREAM_
#define _STL_IOSTREAM_
#include <iostream>
#endif

#ifndef _STL_FSTREAM_
#define _STL_FSTREAM_
#include <fstream>
#endif

namespace SBL
{

  namespace Modules
  {

    /**
       \sbl_add_package_internal_class{Space_filling_model_shelling_diagram_surface_encoding, 
       \class T_Space_filling_model_packing_module

       \brief Computes packing properties of particles of at an interface w.r.t to their volume.
       }
     */
    template <class ModuleTraits, class BallShellingForest, class Volume>
    class T_Space_filling_model_packing_module : public SBL::Modules::Module_base
    {

      //Types

    public:

      typedef T_Space_filling_model_packing_module<ModuleTraits, BallShellingForest, Volume>          Self;

      typedef Module_base                                                         Base;

      typedef typename ModuleTraits::Alpha_complex                                Alpha_complex;

      class Packing_particle_oserialization;

      class Packing_oserialization;

      //! \name Attributes
      //! @{

    private:

      BallShellingForest*  m_ball_shelling_forest;

      Volume*              m_volume;

      //! @}
      //! \name Constructors
      //! @{
    
    public:

  
      //! Constructs the module.
      inline T_Space_filling_model_packing_module(void);
  
      //! Constructs the module.
      inline T_Space_filling_model_packing_module(const Self& other);

      inline BallShellingForest*& get_ball_shelling_forest(void);

      inline  Volume*& get_volume(void);

      //! @}
      //! \name Requirements
      //! @{
    
    public:

      inline void run(unsigned verbose, std::ostream& out);

      inline void statistics(std::ostream& out);

      inline Self* clone(void)const;

      //! Report the alpha-complex in an output file.
      inline void report(const std::string& prefix);

      inline std::string get_name(void)const;

      //! @}
    
    private:    

    };//end class T_Space_filling_model_packing_module
  
    //Implementation

    template <class ModuleTraits, class BallShellingForest, class Volume>
    class T_Space_filling_model_packing_module<ModuleTraits, BallShellingForest, Volume>::
      Packing_particle_oserialization
    {
      typename Alpha_complex::Vertex_handle  m_vertex;
      double                                 m_volume; 
      unsigned                               m_shelling;
      double                                 m_radius;

    public:

      inline Packing_particle_oserialization(typename Alpha_complex::Vertex_handle vertex, double volume, unsigned shelling)
	: m_vertex(vertex),
	  m_volume(volume),
	  m_shelling(shelling),
	  m_radius(CGAL::sqrt(CGAL::to_double(vertex->point().weight())))
      {
      }

      //! \cond INTERNAL_PUBLIC_METHODS
      friend class boost::serialization::access;
      //! \endcond

      template <class Archive>
      void save(Archive& ar, const unsigned BOOST_PFTO int version)const
      {
	ar & boost::serialization::make_nvp("particle", *this->m_vertex);
	ar & boost::serialization::make_nvp("volume", this->m_volume);
	double d = this->m_volume / (4./3.*CGAL_PI*this->m_radius*this->m_radius*this->m_radius);
	ar & boost::serialization::make_nvp("volume_ratio", d);
	ar & boost::serialization::make_nvp("shelling_order", this->m_shelling);
      }

      template <class Archive>
      void load(Archive& ar, const unsigned BOOST_PFTO int version)
      {
	assert(false);
      }

      BOOST_SERIALIZATION_SPLIT_MEMBER();

    };//end class Packing_particle_oserialization

    template <class ModuleTraits, class BallShellingForest, class Volume>
    class T_Space_filling_model_packing_module<ModuleTraits, BallShellingForest, Volume>::
      Packing_oserialization
    {

      BallShellingForest*            m_ball_shelling_forest;
      Volume* m_volume;

    public:

      inline Packing_oserialization(BallShellingForest* ball_shelling_forest, Volume* volume)
	: m_ball_shelling_forest(ball_shelling_forest),
	  m_volume(volume)
      {
      }

      //! \cond INTERNAL_PUBLIC_METHODS
      friend class boost::serialization::access;
      //! \endcond
      
      template <class Archive>
      void save(Archive& ar, const unsigned BOOST_PFTO int version)const
      {
	for(typename BallShellingForest::Shells_iterator it = this->m_ball_shelling_forest->shells_begin(); 
	    it != this->m_ball_shelling_forest->shells_end(); it++)
	  for(typename BallShellingForest::Cells_of_shell_iterator jt = this->m_ball_shelling_forest->cells_begin(*it); 
	      jt != this->m_ball_shelling_forest->cells_end(*it); jt++)
	    {
	      double d;
	      if(this->m_volume->inexact == NULL)
		d = CGAL::to_double(this->m_volume->exact->volume(**jt));
	      else
		d = CGAL::to_double(this->m_volume->inexact->volume(**jt));
	      unsigned i = this->m_ball_shelling_forest->get_shelling_order_of_shell(*it);
	      Packing_particle_oserialization ppo(**jt, d, i);
	      ar << boost::serialization::make_nvp("particle_packing", ppo);
	    }
      }
  
      template <class Archive>
      void load(Archive& ar, const unsigned BOOST_PFTO int version)
      {
	assert(false);
      }
  
      BOOST_SERIALIZATION_SPLIT_MEMBER();
  
    };//end class Packing_oserialization

    template <class ModuleTraits, class BallShellingForest, class Volume>
    T_Space_filling_model_packing_module<ModuleTraits, BallShellingForest, Volume>::
    T_Space_filling_model_packing_module(void)
      : Base(),
	m_ball_shelling_forest(NULL),
	m_volume(NULL)
    {
    }

    template <class ModuleTraits, class BallShellingForest, class Volume>
    T_Space_filling_model_packing_module<ModuleTraits, BallShellingForest, Volume>::
    T_Space_filling_model_packing_module(const Self& other)
      : Base(),
	m_ball_shelling_forest(other.m_ball_shelling_forest),
	m_volume(other.m_volume)
    {
    }

    template <class ModuleTraits, class BallShellingForest, class Volume>
    T_Space_filling_model_packing_module<ModuleTraits, BallShellingForest, Volume>*
    T_Space_filling_model_packing_module<ModuleTraits, BallShellingForest, Volume>::
    clone(void)const
    {
      return new Self(*this);
    }

    template <class ModuleTraits, class BallShellingForest, class Volume>
    BallShellingForest*&
    T_Space_filling_model_packing_module<ModuleTraits, BallShellingForest, Volume>::get_ball_shelling_forest(void)
    {
      return this->m_ball_shelling_forest;
    }

    template <class ModuleTraits, class BallShellingForest, class Volume>
    Volume*&
    T_Space_filling_model_packing_module<ModuleTraits, BallShellingForest, Volume>::get_volume(void)
    {
      return this->m_volume;
    }

    template <class ModuleTraits, class BallShellingForest, class Volume>
    void
    T_Space_filling_model_packing_module<ModuleTraits, BallShellingForest, Volume>::
    run(unsigned verbose, std::ostream& out)
    {
    }

    template <class ModuleTraits, class BallShellingForest, class Volume>
    void
    T_Space_filling_model_packing_module<ModuleTraits, BallShellingForest, Volume>::
    statistics(std::ostream& out)
    {
      if(this->m_ball_shelling_forest == NULL)
	return;

      std::vector<std::vector<double> > ratios_per_shelling_order(this->m_ball_shelling_forest->get_maximal_shelling_order());


      for(typename BallShellingForest::Shells_iterator it = this->m_ball_shelling_forest->shells_begin(); 
	  it != this->m_ball_shelling_forest->shells_end(); it++)
	for(typename BallShellingForest::Cells_of_shell_iterator jt = this->m_ball_shelling_forest->cells_begin(*it); 
	    jt != this->m_ball_shelling_forest->cells_end(*it); jt++)
	  {
	    unsigned i = this->m_ball_shelling_forest->get_shelling_order_of_shell(*it) - 1;
	    if(this->m_volume->inexact == NULL)
	      ratios_per_shelling_order[i].push_back(CGAL::to_double(this->m_volume->exact->volume(**jt)));
	    else
	      ratios_per_shelling_order[i].push_back(CGAL::to_double(this->m_volume->inexact->volume(**jt)));

	    double r = CGAL::sqrt(CGAL::to_double((**jt)->point().weight()));
	    ratios_per_shelling_order[i].back() /= (4./3.*CGAL_PI*r*r*r);
	  }

      if(ratios_per_shelling_order.empty())
	return;

      out << "Packing per shelling order:" << std::endl;
      for(unsigned i = 0; i < ratios_per_shelling_order.size(); i++)
	{
	  if(ratios_per_shelling_order[i].empty())
	    continue;
	  std::sort(ratios_per_shelling_order[i].begin(), ratios_per_shelling_order[i].end());
	  unsigned med_index = ratios_per_shelling_order.size()/2;
	  if(ratios_per_shelling_order[i].size() > 1)
	    out << "-- shelling order " << (i+1) << " (min / median / max): " 
		<< ratios_per_shelling_order[i].front() << " "
		<< ratios_per_shelling_order[i][med_index] << " " 
		<< ratios_per_shelling_order[i].back() << std::endl;
	    else 
	    out << "-- shelling order " << (i+1) << " (min / median / max): " 
		<< ratios_per_shelling_order[i].front() << " "
		<< ratios_per_shelling_order[i].front() << " " 
		<< ratios_per_shelling_order[i].front() << std::endl;
	}
	
    }

    template <class ModuleTraits, class BallShellingForest, class Volume>
    void
    T_Space_filling_model_packing_module<ModuleTraits, BallShellingForest, Volume>::
    report(const std::string& prefix)
    {
      std::string file_name = prefix + "_packing.xml";
      std::ofstream out(file_name.c_str());
#ifndef WINDOWS_PLATFORM
      SBL::IO::T_Multiple_archives_serialization_xml_oarchive<typename Alpha_complex::Particle_vertex>* xml = 
	new SBL::IO::T_Multiple_archives_serialization_xml_oarchive<typename Alpha_complex::Particle_vertex>(out);
#else
      boost::archive::xml_oarchive* xml = new boost::archive::xml_oarchive(out);
#endif
  
      Packing_oserialization packing(this->m_ball_shelling_forest, this->m_volume);
      *xml << boost::serialization::make_nvp("packing", packing);
      
      delete xml;
      out.close();
    }

    template <class ModuleTraits, class BallShellingForest, class Volume>
    std::string
    T_Space_filling_model_packing_module<ModuleTraits, BallShellingForest, Volume>::
    get_name(void)const
    {
      return "Space_filling_model_shelling_diagram_surface_encoding";
    }

  }
}

#endif
