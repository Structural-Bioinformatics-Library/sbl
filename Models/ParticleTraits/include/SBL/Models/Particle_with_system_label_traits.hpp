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

#ifndef _SBL_IO_MULTIPLE_ARCHIVES_SERIALIZATION_XML_ARCHIVE_HPP_
#include <SBL/IO/Multiple_archives_serialization_xml_archive.hpp>
#endif

#ifndef _SBL_IO_MOLECULAR_VIEW_HPP_
#include <SBL/IO/Molecular_view.hpp>
#endif

#ifndef _SBL_IO_VMD_VIEWER_HPP_
#include <SBL/IO/VMD_viewer.hpp>
#endif

#ifndef _SBL_IO_PYMOL_VIEWER_HPP_
#include <SBL/IO/PyMOL_viewer.hpp>
#endif

#ifndef _SBL_IO_CHIMERAX_VIEWER_HPP_
#include <SBL/IO/ChimeraX_viewer.hpp>
#endif

//! \cond
using namespace boost::serialization;
//! \endcond 

namespace SBL
{

  namespace Models
  {
    
    /**
       \sbl_add_package_main_class{ParticleTraits,T_Particle_with_system_label,
       Model of Particle with a system's label.,

       \details ...

       \tparam ParticleBase Base model of \sbl_ref_package{ParticleTraits}.

       \tparam PartnerLabelsTraits Model of \sbl_ref_package{MolecularSystemLabelsTraits} for partners' labels.

       \tparam MediatorLabelsTraits Model of \sbl_ref_package{MolecularSystemLabelsTraits} for mediators' labels.

       \tparam ExtraLabelsTraits Model of \sbl_ref_package{MolecularSystemLabelsTraits} for extra labels.

       \tparam IsSerializedLabel Boolean that checks that the labels are serialized in the output (default is true).
       }
    */
    template <class ParticleBase,
	      class PartnerLabelsTraits,
	      class MediatorLabelsTraits, 
	      class ExtraLabelsTraits,
	      bool IsSerializedLabel>
    class T_Particle_with_system_label : public ParticleBase
    {

    public:

      typedef T_Particle_with_system_label<ParticleBase, PartnerLabelsTraits, MediatorLabelsTraits, ExtraLabelsTraits, IsSerializedLabel> Self;

      typedef ParticleBase                                Base;

      //! Model of \sbl_ref_package{MolecularSystemLabelsTraits} for partners' labels.
      typedef  PartnerLabelsTraits                        Partner_labels_traits;

      //! Model of \sbl_ref_package{MolecularSystemLabelsTraits} for mediators' labels.
      typedef  MediatorLabelsTraits                       Mediator_labels_traits;

      //! Model of \sbl_ref_package{MolecularSystemLabelsTraits} for extra labels.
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

    private:
      
      System_label    m_label;
      
      bool            m_is_partner;
            
      bool            m_is_mediator;

      bool            m_is_init;

    public:

      inline T_Particle_with_system_label(void)
	: Base(),
	  m_is_partner(false),
	  m_is_mediator(false),
	  m_is_init(false)
      {
      }

      inline T_Particle_with_system_label(const Self& particle)
	: Base(particle),
	  m_is_partner(particle.m_is_partner),
	  m_is_mediator(particle.m_is_mediator),
	  m_is_init(particle.m_is_init)
      {
      }

      inline T_Particle_with_system_label(const Base& particle)
	: Base(particle),
	  m_is_partner(false),
	  m_is_mediator(false),
	  m_is_init(false)
      {
      }

      template <class Particle>
      inline T_Particle_with_system_label(const Particle& particle)
	: Base(particle),
	  m_is_partner(false),
	  m_is_mediator(false),
	  m_is_init(false)
      {
      }

      //! \name Labels Management
      //! @{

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

      //! Updates the system's label of this particle using the input classifiers of primitive labels.
      bool set_system_label(const  Primitive_partner_classifier& partner_classifier = Primitive_partner_classifier(),
			    const  Primitive_mediator_classifier& mediator_classifier = Primitive_mediator_classifier(),
			    const  Primitive_extra_classifier& extra_classifier = Primitive_extra_classifier())
      {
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

      //!@}

    public:
      
      friend class access;

      template<class Archive>
      void serialize(Archive& ar, const unsigned int file_version)
      {
	boost::serialization::serialize(ar, boost::serialization::base_object<Base>(*this), file_version);
	if(IsSerializedLabel)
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
	    if(!SBL::IO::is_main_archive(ar))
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
      
    };//end struct T_Particle_with_system_label

    
    /**
       \sbl_add_package_main_class{ParticleTraits,T_Particle_with_system_label_traits,
       Model of ParticleTraits for defining particles with a system's label.,

       \details ...

       \tparam ParticleTraitsBase Base model of \sbl_ref_package{ParticleTraits}.

       \tparam PartnerLabelsTraits Model of \sbl_ref_package{MolecularSystemLabelsTraits} for partners' labels.

       \tparam MediatorLabelsTraits Model of \sbl_ref_package{MolecularSystemLabelsTraits} for mediators' labels.

       \tparam ExtraLabelsTraits Model of \sbl_ref_package{MolecularSystemLabelsTraits} for extra labels.

       \tparam IsSerializedLabel Boolean that checks that the labels are serialized in the output (default is true).
       }
    */
    template <class ParticleTraitsBase,
	      class PartnerLabelsTraits,
	      class MediatorLabelsTraits = SBL::Models::No_label_traits, 
	      class ExtraLabelsTraits = SBL::Models::Extra_label_traits,
	      bool IsSerializedLabel = true>
    class T_Particle_with_system_label_traits : public ParticleTraitsBase
    {

    public:

      typedef T_Particle_with_system_label<typename ParticleTraitsBase::Particle_type,
					   PartnerLabelsTraits,
					   MediatorLabelsTraits,
					   ExtraLabelsTraits,
					   IsSerializedLabel>                            Particle_type;

      //! Model of \sbl_ref_package{MolecularSystemLabelsTraits} for partners' labels.
      typedef  PartnerLabelsTraits                        Partner_labels_traits;

      //! Model of \sbl_ref_package{MolecularSystemLabelsTraits} for mediators' labels.
      typedef  MediatorLabelsTraits                       Mediator_labels_traits;

      //! Model of \sbl_ref_package{MolecularSystemLabelsTraits} for extra labels.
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
      typedef typename Particle_type::System_label        System_label;

    };//end struct T_Particle_with_system_label_traits

  }//end namespace Models

  namespace IO
  {
    template <class Dummy, class ParticleBase, class PartnerLabelsTraits, class MediatorLabelsTraits, class ExtraLabelsTraits, bool IsSerializedLabel> 
    class Molecular_view<T_VMD_viewer<Dummy>, SBL::Models::T_Particle_with_system_label<ParticleBase, PartnerLabelsTraits, MediatorLabelsTraits, ExtraLabelsTraits, IsSerializedLabel> >
    {
    public:
      inline Molecular_view(T_VMD_viewer<Dummy>& viewer, const SBL::Models::T_Particle_with_system_label<ParticleBase, PartnerLabelsTraits, MediatorLabelsTraits, ExtraLabelsTraits, IsSerializedLabel>& p)
      {
	Molecular_view<T_VMD_viewer<Dummy>, ParticleBase>(viewer, (ParticleBase&)p);
      }
    };
    template <class Dummy, class ParticleBase, class PartnerLabelsTraits, class MediatorLabelsTraits, class ExtraLabelsTraits, bool IsSerializedLabel> 
    class Molecular_view<T_PyMOL_viewer<Dummy>, SBL::Models::T_Particle_with_system_label<ParticleBase, PartnerLabelsTraits, MediatorLabelsTraits, ExtraLabelsTraits, IsSerializedLabel> >
    {
    public:
      inline Molecular_view(T_PyMOL_viewer<Dummy>& viewer, const SBL::Models::T_Particle_with_system_label<ParticleBase, PartnerLabelsTraits, MediatorLabelsTraits, ExtraLabelsTraits, IsSerializedLabel>& p)
      {
	Molecular_view<T_PyMOL_viewer<Dummy>, ParticleBase>(viewer, (ParticleBase&)p);
      }
    };

    //! Views the base particle in ChimeraX format.
    template <class Dummy, class ParticleBase, class PartnerLabelsTraits, class MediatorLabelsTraits, class ExtraLabelsTraits, bool IsSerializedLabel>
    class Molecular_view<T_ChimeraX_viewer<Dummy>, SBL::Models::T_Particle_with_system_label<ParticleBase, PartnerLabelsTraits, MediatorLabelsTraits, ExtraLabelsTraits, IsSerializedLabel> >
    {
    public:
      inline Molecular_view(T_ChimeraX_viewer<Dummy>& viewer, const SBL::Models::T_Particle_with_system_label<ParticleBase, PartnerLabelsTraits, MediatorLabelsTraits, ExtraLabelsTraits, IsSerializedLabel>& p)
      {
        Molecular_view<T_ChimeraX_viewer<Dummy>, ParticleBase>(viewer, (ParticleBase&)p);
      }
    };

  }//end namespace IO

}//end namespace SBL

#endif
