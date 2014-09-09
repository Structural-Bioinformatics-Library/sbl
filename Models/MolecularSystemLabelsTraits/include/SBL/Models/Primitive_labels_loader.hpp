#ifndef _SBL_MODELS_PRIMITIVE_LABELS_LOADER_HPP_
#define _SBL_MODELS_PRIMITIVE_LABELS_LOADER_HPP_

/** \file Primitive_labels_loader.hpp
   \brief Application's loader for constructing the hierarchy of system's labels.
   \author Tom Dreyfus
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
       Loader for constructing the hierarchy of molecular system's labels.,
       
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

      //! @}
      //! \name Other Types
      //! @{

    public:

      typedef typename PartnerLabelsTraits::Primitive_label_classifier       Primitive_partner_classifier;

      typedef typename MediatorLabelsTraits::Primitive_label_classifier      Primitive_mediator_classifier;

      typedef typename ExtraLabelsTraits::Primitive_label_classifier         Primitive_extra_classifier;

      //! \name Attributes
      //! @{

    private:

      Primitive_partner_classifier  m_partner_classifier;

      Primitive_mediator_classifier m_mediator_classifier;

      Primitive_extra_classifier    m_extra_classifier;

      //! @}
      //! \name Constructors
      //! @{
    
    public:
    
      inline T_Primitive_labels_loader(void);

      //! @}
      //! \name Accessors
      //! @{
    
    public:

      inline const Primitive_partner_classifier& get_partner_classifier(void)const;

      inline Primitive_partner_classifier& get_partner_classifier(void);

      inline const Primitive_mediator_classifier& get_mediator_classifier(void)const;

      inline Primitive_mediator_classifier& get_mediator_classifier(void);

      inline const Primitive_extra_classifier& get_extra_classifier(void)const;

      inline Primitive_extra_classifier& get_extra_classifier(void);


      //! @}
      //! \name Requirements
      //! @{
    
    public:

      inline std::string get_name(void)const;

      inline bool check_options(std::string& message)const;

      inline bool load(bool verbose, std::ostream& out);

      inline std::string get_output_prefix(void)const;

      //! @}
      
    };//end class T_Primitive_labels_loader

    //Implementation

    template <class PartnerLabelsTraits, class MediatorLabelsTraits, class ExtraLabelsTraits>
    T_Primitive_labels_loader<PartnerLabelsTraits, MediatorLabelsTraits, ExtraLabelsTraits>::
    T_Primitive_labels_loader(void)
      : Base("System's Labels Loader")
    {
      bool b1 = this->m_partner_classifier.set_options(*Base::get_options());
      bool b2 = this->m_mediator_classifier.set_options(*Base::get_options());
      bool b3 = this->m_extra_classifier.set_options(*Base::get_options());
      if(!b1 && !b2 && !b3)
	{
	  delete  Base::get_options();
	  Base::get_options() = NULL;
	}
    }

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
    std::string
    T_Primitive_labels_loader<PartnerLabelsTraits, MediatorLabelsTraits, ExtraLabelsTraits>::
    get_name(void)const
    {
      return "SBL::Models::T_Primitive_labels_loader";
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
    std::string 
     T_Primitive_labels_loader<PartnerLabelsTraits, MediatorLabelsTraits, ExtraLabelsTraits>::
    get_output_prefix(void)const
    {
      return this->m_partner_classifier.get_output_prefix() + this->m_mediator_classifier.get_output_prefix() + this->m_extra_classifier.get_output_prefix();
    }

  }//end namespace Models

}//end namespace SBL

#endif
