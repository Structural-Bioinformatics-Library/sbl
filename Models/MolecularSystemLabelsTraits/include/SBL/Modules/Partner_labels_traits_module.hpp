#ifndef _SBL_MODULES_PARTNER_LABEL_TRAITS_MODULE_HPP_
#define _SBL_MODULES_PARTNER_LABEL_TRAITS_MODULE_HPP_

/** \file Partner_labels_traits_module.hpp
   \brief Application's module for constructing the hierarchy of system's labels.
   \author Tom Dreyfus
   \details 
   <b>Namespace</b>: None\n

   <b>Dependency level</b>: 0\n

   <b>Dependency list</b>: None\n
 
   <b>External Dependency list</b> :

   \li ESBTL
*/

#ifndef _SBL_MODULES_APPLICATION_MODULE_BASE_HPP_
#include <SBL/Modules/Application_module_base.hpp>
#endif

namespace SBL
{

  namespace Modules
  {

    //List of classes
    template <class PartnerLabelsTraitsModuleTraits>
    class T_Partner_labels_traits_module;

    /**
       \addPackageComponent{partner_label_traits, T_Partner_labels_traits_module,
       Application's module for constructing the hierarchy of system's labels.,

       \tparam PartnerLabelsTraitsModuleTraits Traits class defining types for building the system's labels hierarchy.
       }
    */
    template <class PartnerLabelsTraitsModuleTraits>
    class T_Partner_labels_traits_module : public SBL::Modules::Application_module_base
    {

      //Types

    public:
  
      typedef T_Partner_labels_traits_module<PartnerLabelsTraitsModuleTraits>   Self;

      //! @}
      //! \name Traits Requirements
      //! @{

    public:

      typedef typename PartnerLabelsTraitsModuleTraits::Partner_labels_traits  Partner_labels_traits;

      //! @}
      //! \name Other Types
      //! @{

    public:

      typedef typename Partner_labels_traits::Primitive_label_classifier       Primitive_label_classifier;

      //! \name Attributes
      //! @{

    private:

      //! Description of the command line options.
      Primitive_label_classifier m_classifier;

      //! @}
      //! \name Accessors
      //! @{
    
    public:

      //! Const access to the file loader.
      inline const Primitive_label_classifier& get_classifier(void)const;

      //! Access to the file loader.
      inline Primitive_label_classifier& get_classifier(void);

      //! @}
      //! \name Requirements
      //! @{
    
    public:

      //! Report high-level statistics on the module.
      inline void statistics(std::ostream& out);

      inline boost::program_options::options_description* get_options(void);

      inline const boost::program_options::options_description* get_options(void)const;

      inline bool check_options(std::string& message)const;

      inline std::string get_output_prefix(void)const;

      //! @}
      
    };//end class T_Partner_labels_traits_module

    //Implementation

    template <class PartnerLabelsTraitsModuleTraits>
    const typename T_Partner_labels_traits_module<PartnerLabelsTraitsModuleTraits>::Primitive_label_classifier&
    T_Partner_labels_traits_module<PartnerLabelsTraitsModuleTraits>::
    get_classifier(void)const
    {
      return this->m_classifier;
    }

    template <class PartnerLabelsTraitsModuleTraits>
    typename T_Partner_labels_traits_module<PartnerLabelsTraitsModuleTraits>::Primitive_label_classifier&
    T_Partner_labels_traits_module<PartnerLabelsTraitsModuleTraits>::
    get_classifier(void)
    {
      return this->m_classifier;
    }

    template <class PartnerLabelsTraitsModuleTraits>
    boost::program_options::options_description* 
    T_Partner_labels_traits_module<PartnerLabelsTraitsModuleTraits>::
    get_options(void)
    {
      return this->m_classifier.get_options_description();
    }

    template <class PartnerLabelsTraitsModuleTraits>
    const boost::program_options::options_description* 
    T_Partner_labels_traits_module<PartnerLabelsTraitsModuleTraits>::
    get_options(void)const
    {
      return this->m_classifier.get_options_description();
    }

    template <class PartnerLabelsTraitsModuleTraits>
    bool
    T_Partner_labels_traits_module<PartnerLabelsTraitsModuleTraits>::
    check_options(std::string& message)const
    {
      if(this->m_classifier.get_partners().size() != 2)
	{
	  std::ostringstream oss;
	  oss << "Invalid number of partners: should be 2 but is " << this->m_classifier.get_partners().size();
	  message = oss.str();
	  return false;
	}
      return true;
    }
  
    template <class PartnerLabelsTraitsModuleTraits>
    std::string 
     T_Partner_labels_traits_module<PartnerLabelsTraitsModuleTraits>::
    get_output_prefix(void)const
    {
      return this->m_classifier.get_output_prefix();
    }

    template <class PartnerLabelsTraitsModuleTraits>
    void
    T_Partner_labels_traits_module<PartnerLabelsTraitsModuleTraits>::
    statistics(std::ostream& out)
    {
      out << "Statistics on the partners' labels..."<< std::endl;

      out << "-- chains in partner A:";
      for(unsigned i = 0; i < this->m_classifier.get_partners()[0].size(); i++)
	out << " " << this->m_classifier.get_partners()[0].at(i);
      out << std::endl;
      
      out << "-- chains in partner B:";
      for(unsigned i = 0; i < this->m_classifier.get_partners()[1].size(); i++)
	out << " " << this->m_classifier.get_partners()[1].at(i);
      out << std::endl;
      //TODO
    }

  }//end namespace Modules

}//end namespace SBL

#endif
