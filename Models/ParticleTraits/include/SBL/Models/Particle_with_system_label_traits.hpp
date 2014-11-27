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
#ifndef _SBL_MODELS_PARTICLE_WITH_SYSTEM_LABEL_TRAITS_HPP_
#define _SBL_MODELS_PARTICLE_WITH_SYSTEM_LABEL_TRAITS_HPP_

/** \file Particle_with_system_label_traits.hpp
   \brief Model of ParticleTraits for defining particles with a system's label.
   \author Tom Dreyfus
   \details 
   <b>Namespace</b>: None\n

   <b>Dependency level</b>: 0\n

   <b>Dependency list</b>: None\n
 
   <b>External Dependency list</b> :  

   \li boost/serialization
*/

#ifndef _STL_ASSERT_H_
#define _STL_ASSERT_H_
#include <assert.h>
#endif

#ifndef _BOOST_SERIALIZATION_NVP_HPP_
#define _BOOST_SERIALIZATION_NVP_HPP_
#include <boost/serialization/nvp.hpp>
#endif

#ifndef _BOOST_SERIALIZATION_BASE_OBJECT_HPP_
#define _BOOST_SERIALIZATION_BASE_OBJECT_HPP_
#include <boost/serialization/base_object.hpp>
#endif

#ifndef _SBL_MODELS_NO_LABEL_TRAITS_HPP_
#include <SBL/Models/No_label_traits.hpp>
#endif

#ifndef _SBL_MODELS_EXTRA_LABEL_TRAITS_HPP_
#include <SBL/Models/Extra_label_traits.hpp>
#endif

#ifndef _SBL_IO_HIERARCHICAL_SERIALIZATION_XML_ARCHIVE_HPP_
#include <SBL/IO/Hierarchical_serialization_xml_archive.hpp>
#endif

#ifndef _SBL_IO_MOLECULAR_DRAW_HPP_
#include <SBL/IO/Molecular_draw.hpp>
#endif

#ifndef _SBL_IO_VMD_DRAWER_HPP_
#include <SBL/IO/VMD_drawer.hpp>
#endif

#ifndef _SBL_IO_PYMOL_DRAWER_HPP_
#include <SBL/IO/PyMOL_drawer.hpp>
#endif

//! \cond
using namespace boost::serialization;
//! \endcond 

namespace SBL
{

  namespace Models
  {
    
    /**
       \addPackageInternalComponent{ParticleTraits,

       \struct T_Particle_with_system_label_traits

       \brief  Model of ParticleTraits for defining particles with a system\'s label.

       \tparam ParticleTraitsBase Base model of \refPackage{ParticleTraits}.

       \tparam PartnerLabelsTraits Model of \refPackage{MolecularSystemLabelsTraits} for partners\' labels.

       \tparam MediatorLabelsTraits Model of \refPackage{MolecularSystemLabelsTraits} for mediators\' labels.

       \tparam ExtraLabelsTraits Model of \refPackage{MolecularSystemLabelsTraits} for extra labels.

       \tparam IsSerializedLabel Boolean that checks that the labels are serialized in the output (default is false).
       }
    */
    template <class ParticleTraitsBase,
	      class PartnerLabelsTraits,
	      class MediatorLabelsTraits = SBL::Models::No_label_traits, 
	      class ExtraLabelsTraits = SBL::Models::Extra_label_traits,
	      bool IsSerializedLabel = false>
    struct T_Particle_with_system_label_traits : public ParticleTraitsBase
    {

    public:

      //! Alias for the template parameter.
      typedef  PartnerLabelsTraits                        Partner_labels_traits;

      //! Alias for the template parameter.
      typedef  MediatorLabelsTraits                       Mediator_labels_traits;

      //! Alias for the template parameter.
      typedef  ExtraLabelsTraits                          Extra_labels_traits;
      
      //! Representation of a partner's label.
      typedef typename PartnerLabelsTraits::Label         Partner_label;
      
      //! Classification of the primitive partners.
      typedef typename PartnerLabelsTraits::
      Primitive_label_classifier                          Primitive_partner_classifier;

      //! Representation of a mediator's label.
      typedef typename MediatorLabelsTraits::Label        Mediator_label;
      
      //! Classification of the primitive mediators.
      typedef typename MediatorLabelsTraits::
      Primitive_label_classifier                          Primitive_mediator_classifier;

      //! Representation of an extra's label.
      typedef typename ExtraLabelsTraits::Label           Extra_label;
      
      //! Classification of the primitive extras.
      typedef typename ExtraLabelsTraits::
      Primitive_label_classifier                          Primitive_extra_classifier;

      //! Representation of a system's label, that can be either a partner, a mediator or an extra label.
      union System_label
      {
	Partner_label  partner;
	Mediator_label mediator;
	Extra_label    extra;
      };

      //! Representation of a particle with attached Molecular system information.
      struct Particle_base : public ParticleTraitsBase::Particle_base
      {

	typedef typename ParticleTraitsBase::Particle_base Base;

      private:
      
	System_label    m_label;
      
	bool            m_is_partner;
            
	bool            m_is_mediator;

	bool            m_is_init;

	bool            m_serialize_labels;

      public:

	inline Particle_base(void)
	  : ParticleTraitsBase::Particle_base(),
	    m_is_partner(false),
	    m_is_mediator(false),
	    m_is_init(false),
	    m_serialize_labels(false)
	{
	}

	inline Particle_base(const typename ParticleTraitsBase::Atom& particle)
	  : ParticleTraitsBase::Particle_base(particle),
	    m_is_partner(false),
	    m_is_mediator(false),
	    m_is_init(false),
	    m_serialize_labels(false)
	{
	}

	inline bool is_partner(void)const
	{
	  return this->m_is_partner;
	}

	inline bool is_mediator(void)const
	{
	  return this->m_is_mediator;
	}

	inline bool is_extra(void)const 
	{
	  return this->m_is_init && !this->is_partner() && !this->is_mediator();
	}

	inline Partner_label get_partner_label(void)const
	{
	  assert(this->is_partner());
	  return this->m_label.partner;
	}

	inline Mediator_label get_mediator_label(void)const
	{
	  assert(this->is_mediator());
	  return this->m_label.mediator;
	}

	inline Extra_label get_extra_label(void)const
	{
	  assert(this->is_extra());
	  return this->m_label.extra;
	}

      public:

	void set_partner_label(Partner_label label)
	{
	  this->m_is_partner = true;
	  this->m_is_mediator = false;
	  this->m_label.partner = label;
	  this->m_is_init = true;
	}

	void set_mediator_label(Mediator_label label)
	{
	  this->m_is_partner = false;
	  this->m_is_mediator = true;
	  this->m_label.mediator = label;
	  this->m_is_init = true;
	}

	void set_extra_label(Extra_label label)
	{
	  this->m_is_partner = false;
	  this->m_is_mediator = false;
	  this->m_label.extra = label;
	  this->m_is_init = true;
	}

	bool set_system_label(const  Primitive_partner_classifier& partner_classifier = Primitive_partner_classifier(),
			      const  Primitive_mediator_classifier& mediator_classifier = Primitive_mediator_classifier(),
			      const  Primitive_extra_classifier& extra_classifier = Primitive_extra_classifier())
	{
	  this->m_serialize_labels = partner_classifier.get_serialize_labels();
	  std::pair<bool, Partner_label> p_pair = partner_classifier(*this);
	  if(p_pair.first)
	    this->set_partner_label(p_pair.second);
	  else
	    {
	      std::pair<bool, Mediator_label> m_pair = mediator_classifier(*this);
	      if(m_pair.first)
		this->set_mediator_label(m_pair.second);
	      else
		{
		  std::pair<bool, Extra_label> e_pair = extra_classifier(*this);
		  if(!e_pair.first)
		    return false;
		  this->set_extra_label(e_pair.second);
		}
	    }

	  return true;      
	}


      public:
      
	friend class access;

	template<class Archive>
	void serialize(Archive& ar, const unsigned int file_version)
	{
	  boost::serialization::serialize(ar, boost::serialization::base_object<typename ParticleTraitsBase::Particle_base>(*this), file_version);
	  if(IsSerializedLabel)
	    {
	      if(this->m_serialize_labels)
		{
		  bool is_partner;
		  bool is_mediator;
		  int label_num;
		  std::string label_str;
		  if(this->is_partner())
		    {
		      is_partner = true;
		      is_mediator = false;
		      label_num = (int)this->get_partner_label();
		      label_str =
			PartnerLabelsTraits::to_string(this->get_partner_label());
		    }
		  else if(this->is_mediator())
		    {
		      is_partner = false;
		      is_mediator = true;
		      label_num = (int)this->get_mediator_label();
		      label_str = 
			MediatorLabelsTraits::to_string(this->get_mediator_label());
		    }
		  else if(this->is_extra())
		    {
		      is_partner = false;
		      is_mediator = false;
		      label_num = (int)this->get_extra_label();
		      label_str = 
			ExtraLabelsTraits::to_string(this->get_extra_label());
		    }
		  if(!SBL::IO::is_hierarchical_archive(ar))
		    {
		      ar & boost::serialization::make_nvp("is_partner", is_partner);
		      this->m_is_partner = is_partner;
		      ar & boost::serialization::make_nvp("is_mediator", is_mediator);
		      this->m_is_mediator = is_mediator;
		      ar & boost::serialization::make_nvp("label_str", label_str);
		      ar & boost::serialization::make_nvp("label_num", label_num);
		      if(this->m_is_partner)
			this->set_partner_label((Partner_label)label_num);
		      else if(this->m_is_mediator)
			this->set_mediator_label((Mediator_label)label_num);
		      else
			this->set_extra_label((Extra_label)label_num);
		    }
		  else
		    ar & boost::serialization::make_nvp("label_str", label_str);
		}
	    }
	    
	}

	template <class Drawer>
	static inline void Molecular_draw(Drawer& drawer, Particle_base& p)
	{
	  SBL::IO::Molecular_draw<Drawer, Base>(drawer, p);
	}

	template <class Drawer, class InputIterator>
	static inline void Molecular_draw(Drawer& drawer, const std::pair<InputIterator, InputIterator>& range)
	{
	  SBL::IO::Molecular_draw<Drawer, Base>(drawer, range);
	}

      };//end struct Particle_base

    };//end struct T_Particle_with_system_label_traits

  }//end namespace Models

}//end namespace SBL

#endif
