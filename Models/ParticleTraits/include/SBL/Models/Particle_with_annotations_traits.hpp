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
#ifndef _SBL_MODELS_PARTICLE_WITH_ANNOTATIONS_TRAITS_HPP_
#define _SBL_MODELS_PARTICLE_WITH_ANNOTATIONS_TRAITS_HPP_

/** \file Particle_with_annotations_traits.hpp
   \brief Model of ParticleTraits for defining atoms.
   \author Tom Dreyfus
   \details 
   <b>Namespace</b>: None\n

   <b>Dependency level</b>: 0\n

   <b>Dependency list</b>: None\n
 
   <b>External Dependency list</b> :  

   \li ESBTL

   \li CGAL

   \li boost/serialization
*/

#ifndef _SBL_MODELS_DEFAULT_ATOM_TRAITS_HPP_
#include <SBL/Models/Default_atom_traits.hpp>
#endif

#ifndef _BOOST_SERIALIZATION_BASE_OBJECT_HPP_
#define _BOOST_SERIALIZATION_BASE_OBJECT_HPP_
#include <boost/serialization/base_object.hpp>
#endif

namespace SBL
{

  namespace Models
  {

    //List of classes
    template <class ParticleBase, class AnnotationsType> class T_Particle_with_annotations;
    template <class ParticleTraitsBase, class AnnotationsType> class T_Particle_with_annotations_traits;

    /**
       \sbl_add_package_internal_class{ParticleTraits,
   
       \struct T_Particle_with_annotations

       \brief Traits class defining particles traits with annotations.
       }
    */
    template <class ParticleBase, class AnnotationsType>
    class T_Particle_with_annotations : public ParticleBase
    {

    public:

      typedef T_Particle_with_annotations<ParticleBase, AnnotationsType>  Self;

      typedef ParticleBase                                                Base;

    private:

      AnnotationsType   m_annotations;

    public:

      inline T_Particle_with_annotations(void) : 
	Base(),
	m_annotations()
      {
      }

      template <class Particle>
      inline T_Particle_with_annotations(const Particle& p) : 
	Base(p),
	m_annotations()
      {
      }

      inline T_Particle_with_annotations(const T_Particle_with_annotations& p) : 
	Base(p),
	m_annotations(p.get_annotations())
      {
      }

    public:

      //! Returns the annotations of the atom.
      inline const AnnotationsType& get_annotations()const
      {
	return this->m_annotations;
      }

      //! Returns the annotations of the atom.
      inline AnnotationsType& get_annotations()
      {
	return this->m_annotations;
      }

      inline void build(void)
      {
	Base::build();
      }

      inline void build(const typename Base::Atom& particle)
      {
	Base::build(particle);
      }

      template <class ParticleBase>
      inline void build(const ParticleBase& particle)
      {
	Base::build(particle);
	this->m_annotations = particle.m_annotations;
      }

    public:

      friend class access;
      
      template<class Archive>
      void serialize(Archive& ar, const unsigned BOOST_PFTO int file_version)
      {
	boost::serialization::serialize(ar, boost::serialization::base_object<Base>(*this), file_version);
	ar & boost::serialization::make_nvp("annotations", this->m_annotations);
      }

    };//end class T_Particle_with_annotations

    /**
       \sbl_add_package_internal_class{ParticleTraits,
   
       \struct T_Particle_with_annotations_traits

       \brief Traits class defining patricles traits with annotations.
       }
    */
    template <class ParticleTraitsBase, class AnnotationsType>
    class T_Particle_with_annotations_traits : public ParticleTraitsBase
    {

    public:

      typedef T_Particle_with_annotations_traits<ParticleTraitsBase, AnnotationsType>    Self;

      typedef ParticleTraitsBase                                                         Base;

      typedef T_Particle_with_annotations<typename Base::Particle_base, AnnotationsType> Particle_base;

    public:

      //! \brief Wrapper representing the atom.
      //! \details In particular, the data structure is serializible.
      struct Particle_base : public Base::Particle_base
      {

      private:

	AnnotationsType   m_annotations;

      public:

	inline Particle_base(void) : 
	  Base::Particle_base(),
	  m_annotations()
	{
	}

	template <class Particle>
	inline Particle_base(const Particle& p) : 
	  Base::Particle_base(p),
	  m_annotations()
	{
	}

	inline Particle_base(const Particle_base& p) : 
	  Base::Particle_base(p),
	  m_annotations(p.get_annotations())
	{
	}

      public:

	//! Returns the annotations of the atom.
	inline const AnnotationsType& get_annotations()const
	{
	  return this->m_annotations;
	}

	//! Returns the annotations of the atom.
	inline AnnotationsType& get_annotations()
	{
	  return this->m_annotations;
	}

	inline void build(void)
	{
	  Base::Particle_base::build();
	}

	inline void build(const typename Base::Atom& particle)
	{
	  Base::Particle_base::build(particle);
	}

	template <class ParticleBase>
	inline void build(const ParticleBase& particle)
	{
	  Base::Particle_base::build(particle);
	  this->m_annotations = particle.m_annotations;
	}

      public:

	friend class access;
      
      	template<class Archive>
      	void serialize(Archive& ar, const unsigned BOOST_PFTO int file_version)
      	{
	  boost::serialization::serialize(ar, boost::serialization::base_object<typename Base::Particle_base>(*this), file_version);
	  ar & boost::serialization::make_nvp("annotations", this->m_annotations);
      	}

      };//end struct Particle_base

    };//end class Particle_with_annotations_traits

  }//end namespace Models

}//end namespace SBL

#endif
