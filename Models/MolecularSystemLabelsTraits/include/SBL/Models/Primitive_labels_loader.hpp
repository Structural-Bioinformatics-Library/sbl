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
#ifndef _SBL_MODELS_PRIMITIVE_LABELS_LOADER_HPP_
#define _SBL_MODELS_PRIMITIVE_LABELS_LOADER_HPP_

/** \file Primitive_labels_loader.hpp
   \brief  Loader for systems' labels specification.
   \author Frederic Cazals and Tom Dreyfus
   \details 
   <b>Namespace</b>: None\n

   <b>Dependency level</b>: 0\n

   <b>Dependency list</b>: None\n
 
   <b>External Dependency list</b> :

   \li ESBTL
*/


#ifndef _SBL_MODULES_LOADER_BASE_HPP_
#include <SBL/Modules/Loader_base.hpp>
#endif

#ifndef _SBL_MODELS_NO_LABEL_TRAITS_HPP_
#include <SBL/Models/No_label_traits.hpp>
#endif

#ifndef _SBL_MODELS_EXTRA_LABEL_TRAITS_HPP_
#include <SBL/Models/Extra_label_traits.hpp>
#endif

namespace SBL
{

  namespace Models
  {

    //List of classes
    template <class PartnerLabelsTraits, class MediatorLabelsTraits, class ExtraLabelsTraits>
    class T_Primitive_labels_loader;

    /**
       \addLoader{MolecularSystemLabelsTraits, T_Primitive_labels_loader,
       Loader for systems' labels specification.,
       
       \details 

       The molecular systems's labels are defined by the concept
       \refPackage{MolecularSystemLabelsTraits}. That is\, a model of
       \refPackage{MolecularSystemLabelsTraits} defines the type \em
       System_label which enumerates all the different labels of one
       category (partners or mediators or extras). A model of
       \refPackage{MolecularSystemLabelsTraits} describing the
       partners (resp. mediators or extras) is said to follows the \em
       \TParam{PartnerLabelsTraits} concept
       (resp. \TParam{MediatorLabelsTraits} or
       \TParam{ExtraLabelsTraits} concept).

       This loader allows to load the specifications for each label's category.

       \tparam PartnerLabelsTraits Traits class defining the partners' labels hierarchy.

       \tparam MediatorLabelsTraits Traits class defining the mediators' labels hierarchy (by default\, it is SBL::Models::No_label_traits).

       \tparam ExtraLabelsTraits Traits class defining the extras' labels hierarchy (by default\, it is SBL::Models::No_label_traits).
       }
    */
    template <class PartnerLabelsTraits,
	      class MediatorLabelsTraits = SBL::Models::No_label_traits,
	      class ExtraLabelsTraits = SBL::Models::Extra_label_traits>
    class T_Primitive_labels_loader : public SBL::Modules::Loader_base
    {

      //Types

    public:
  
      typedef T_Primitive_labels_loader<PartnerLabelsTraits, MediatorLabelsTraits, ExtraLabelsTraits>   Self;
  
      typedef SBL::Modules::Loader_base                                                                 Base;

      //! \name Other Types
      //! @{

    public:

      //! Functor checking that a particle is in a partner, and returns the corresponding label if it is.
      typedef typename PartnerLabelsTraits::Primitive_label_classifier       Primitive_partner_classifier;

      //! Functor checking that a particle is in a mediator, and returns the corresponding label if it is.
      typedef typename MediatorLabelsTraits::Primitive_label_classifier      Primitive_mediator_classifier;

      //! Functor checking that a particle is in an extra, and returns the corresponding label if it is.
      typedef typename ExtraLabelsTraits::Primitive_label_classifier         Primitive_extra_classifier;

      //! @}
      //! \name Attributes
      //! @{

    private:

      //! Classifier for the partners.
      Primitive_partner_classifier  m_partner_classifier;

      //! Classifier for the mediators.
      Primitive_mediator_classifier m_mediator_classifier;

      //! Classifier for the extra.
      Primitive_extra_classifier    m_extra_classifier;

      //! Tag for serializing the labels (default false)
      bool                          m_serialize_labels;

      //! \cond INTERNAL_PUBLIC_METHODS

      //! @}
      //! \name Constructors / Destructors
      //! @{
    
    public:
    
      inline T_Primitive_labels_loader(void);

      //! \endcond

      //! @}
      //! \name Accessors
      //! @{
    
    public:

      //! Classifier for the partners (const).
      inline const Primitive_partner_classifier& get_partner_classifier(void)const;

      //! Classifier for the partners.
      inline Primitive_partner_classifier& get_partner_classifier(void);

      //! Classifier for the mediators (const).
      inline const Primitive_mediator_classifier& get_mediator_classifier(void)const;

      //! Classifier for the mediators.
      inline Primitive_mediator_classifier& get_mediator_classifier(void);

      //! Classifier for the extra (const).
      inline const Primitive_extra_classifier& get_extra_classifier(void)const;

      //! Classifier for the extra.
      inline Primitive_extra_classifier& get_extra_classifier(void);


      //! @}
      //! \name Mandatory Requirements
      //! @{
    
    public:

      //! \copydoc SBL::Modules::Loader_base::load
      inline bool load(bool verbose, std::ostream& out);

      //! \copydoc SBL::Modules::Loader_base::check_options
      inline bool check_options(std::string& message)const;

      //! \copydoc SBL::Modules::Loader_base::get_output_prefix
      inline std::string get_output_prefix(void)const;

      //! \copydoc SBL::Modules::Loader_base::get_name
      inline std::string get_name(void)const;

      //! @}
      //! \name Optional Requirements
      //! @{

    public:

      //! \copydoc SBL::Modules::Loader_base::get_options(void)const
      inline const boost::program_options::options_description* get_options(void)const;

      //! \copydoc SBL::Modules::Loader_base::get_options(void)
      inline boost::program_options::options_description*& get_options(void);

      //! @}
      
    };//end class T_Primitive_labels_loader

    //Implementation

    //! \cond INTERNAL_PUBLIC_METHODS

    template <class PartnerLabelsTraits, class MediatorLabelsTraits, class ExtraLabelsTraits>
    T_Primitive_labels_loader<PartnerLabelsTraits, MediatorLabelsTraits, ExtraLabelsTraits>::
    T_Primitive_labels_loader(void)
      : Base("System's Labels Loader"),
	m_serialize_labels(false)
    {
      bool b1 = this->m_partner_classifier.set_options(*Base::get_options());
      bool b2 = this->m_mediator_classifier.set_options(*Base::get_options());
      bool b3 = this->m_extra_classifier.set_options(*Base::get_options());
      if(!b1 && !b2 && !b3)
	{
	  delete  Base::get_options();
	  Base::get_options() = NULL;
	}
      else
	{
	  Base::get_options()->add_options()
	    ("serialize-labels",boost::program_options::value<bool>(&this->m_serialize_labels)->default_value(false)->implicit_value(true),"Tag checking that labels are serialized with the particles.");
	}
    }

    //! \endcond

    template <class PartnerLabelsTraits, class MediatorLabelsTraits, class ExtraLabelsTraits>
    const typename T_Primitive_labels_loader<PartnerLabelsTraits, MediatorLabelsTraits, ExtraLabelsTraits>::Primitive_partner_classifier&
    T_Primitive_labels_loader<PartnerLabelsTraits, MediatorLabelsTraits, ExtraLabelsTraits>::
    get_partner_classifier(void)const
    {
      return this->m_partner_classifier;
    }

    template <class PartnerLabelsTraits, class MediatorLabelsTraits, class ExtraLabelsTraits>
    typename T_Primitive_labels_loader<PartnerLabelsTraits, MediatorLabelsTraits, ExtraLabelsTraits>::Primitive_partner_classifier&
    T_Primitive_labels_loader<PartnerLabelsTraits, MediatorLabelsTraits, ExtraLabelsTraits>::
    get_partner_classifier(void)
    {
      return this->m_partner_classifier;
    }

    template <class PartnerLabelsTraits, class MediatorLabelsTraits, class ExtraLabelsTraits>
    const typename T_Primitive_labels_loader<PartnerLabelsTraits, MediatorLabelsTraits, ExtraLabelsTraits>::Primitive_mediator_classifier&
    T_Primitive_labels_loader<PartnerLabelsTraits, MediatorLabelsTraits, ExtraLabelsTraits>::
    get_mediator_classifier(void)const
    {
      return this->m_mediator_classifier;
    }

    template <class PartnerLabelsTraits, class MediatorLabelsTraits, class ExtraLabelsTraits>
    typename T_Primitive_labels_loader<PartnerLabelsTraits, MediatorLabelsTraits, ExtraLabelsTraits>::Primitive_mediator_classifier&
    T_Primitive_labels_loader<PartnerLabelsTraits, MediatorLabelsTraits, ExtraLabelsTraits>::
    get_mediator_classifier(void)
    {
      return this->m_mediator_classifier;
    }

    template <class PartnerLabelsTraits, class MediatorLabelsTraits, class ExtraLabelsTraits>
    const typename T_Primitive_labels_loader<PartnerLabelsTraits, MediatorLabelsTraits, ExtraLabelsTraits>::Primitive_extra_classifier&
    T_Primitive_labels_loader<PartnerLabelsTraits, MediatorLabelsTraits, ExtraLabelsTraits>::
    get_extra_classifier(void)const
    {
      return this->m_extra_classifier;
    }

    template <class PartnerLabelsTraits, class MediatorLabelsTraits, class ExtraLabelsTraits>
    typename T_Primitive_labels_loader<PartnerLabelsTraits, MediatorLabelsTraits, ExtraLabelsTraits>::Primitive_extra_classifier&
    T_Primitive_labels_loader<PartnerLabelsTraits, MediatorLabelsTraits, ExtraLabelsTraits>::
    get_extra_classifier(void)
    {
      return this->m_extra_classifier;
    }

    template <class PartnerLabelsTraits, class MediatorLabelsTraits, class ExtraLabelsTraits>
    bool
    T_Primitive_labels_loader<PartnerLabelsTraits, MediatorLabelsTraits, ExtraLabelsTraits>::
    load(bool verbose, std::ostream& out)
    {
      if(!this->m_partner_classifier.load(verbose, out))
	return false;
      if(!this->m_mediator_classifier.load(verbose, out))
	return false;
      if(!this->m_extra_classifier.load(verbose, out))
	return false;
      return true;
    }

    template <class PartnerLabelsTraits, class MediatorLabelsTraits, class ExtraLabelsTraits>
    bool
    T_Primitive_labels_loader<PartnerLabelsTraits, MediatorLabelsTraits, ExtraLabelsTraits>::
    check_options(std::string& message)const
    {
      if(!this->m_partner_classifier.check_options(message))
	return false;
      else if(!this->m_mediator_classifier.check_options(message))
	return false;
      else if(!this->m_extra_classifier.check_options(message))
	return false;

      return true;
    }
  
    template <class PartnerLabelsTraits, class MediatorLabelsTraits, class ExtraLabelsTraits>
    std::string 
     T_Primitive_labels_loader<PartnerLabelsTraits, MediatorLabelsTraits, ExtraLabelsTraits>::
    get_output_prefix(void)const
    {
      return this->m_partner_classifier.get_output_prefix() + this->m_mediator_classifier.get_output_prefix() + this->m_extra_classifier.get_output_prefix();
    }

    template <class PartnerLabelsTraits, class MediatorLabelsTraits, class ExtraLabelsTraits>
    std::string
    T_Primitive_labels_loader<PartnerLabelsTraits, MediatorLabelsTraits, ExtraLabelsTraits>::
    get_name(void)const
    {
      return "SBL::Models::T_Primitive_labels_loader";
    }
  
    template <class PartnerLabelsTraits, class MediatorLabelsTraits, class ExtraLabelsTraits>
    const boost::program_options::options_description*  
    T_Primitive_labels_loader<PartnerLabelsTraits, MediatorLabelsTraits, ExtraLabelsTraits>::
    get_options(void)const
    {
      return Base::get_options();
    }
  
    template <class PartnerLabelsTraits, class MediatorLabelsTraits, class ExtraLabelsTraits>
    boost::program_options::options_description*&
    T_Primitive_labels_loader<PartnerLabelsTraits, MediatorLabelsTraits, ExtraLabelsTraits>::
    get_options(void)
    {
      return Base::get_options();
    }

  }//end namespace Models

}//end namespace SBL

#endif
