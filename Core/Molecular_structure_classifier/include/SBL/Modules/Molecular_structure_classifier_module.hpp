#ifndef _SBL_MODULES_MOLECULAR_STRUCTURE_CLASSIFIER_MODULE_HPP_
#define _SBL_MODULES_MOLECULAR_STRUCTURE_CLASSIFIER_MODULE_HPP_

/** \file Molecular_structure_classifier_module.hpp
   \brief Application's module for classifying the particles of a molecular structure following their system's labels.
   \author Tom Dreyfus
   \details 
   <b>Namespace</b>: None\n

   <b>Dependency level</b>: 0\n

   <b>Dependency list</b>: None\n
 
   <b>External Dependency list</b> :

   \li ESBTL
*/

#ifndef _SBL_CSB_MOLECULAR_STRUCTURE_CLASSIFIER_HPP_
#include <SBL/CSB/Molecular_structure_classifier.hpp>
#endif

#ifndef _SBL_CSB_BURIED_SURFACE_AREA_HPP_
#include <SBL/CSB/Buried_surface_area.hpp>
#endif

#ifndef _SBL_MODULES_MODULE_BASE_HPP_
#include <SBL/Modules/Module_base.hpp>
#endif

namespace SBL
{

  namespace Modules
  {

    //List of classes
    template <class ModuleTraits>
    class T_Molecular_structure_classifier_module;

    /**
       \addPackageComponent{Molecular_structure_classifier, T_Molecular_structure_classifier_module,
       Application's module for classifying the particles of a molecular structure following their system's labels.,

       \details
       Step 3: Identifies the atoms at the interfaces between the two partners using the \eql{\alpha}-complex classifier.

       Classifying atoms and contacts between atoms has two aspects:

       \li the geometric models level: one wishes to find all the
       contacts in a molecular model. The
       \refPackage{Molecular_model_classifier} provides different
       geometric model classifiers. In particular\, the
       SBL::CSB::T_Molecular_model_classifier_for_alpha_complex class
       is used when the geometric model is an \eql{\alpha}-complex.

       \li the systems level: one wishes to find all the atoms
       belonging to a given partner\, or all contacts between atoms of
       two different partners. The
       \refPackage{Molecular_structure_classifier} provides the
       SBL::CSB::T_Molecular_structure_classifier<\TParam{ParticleWithSystemLabelTraits}\,
       \TParam{MolecularModelClassifier}> class to classify the atoms
       endowed with a partner's label. The second template parameter
       is a model classifier used to classify the contacts in the
       molecular model.

       \tparam ModuleTraits Traits class defining types for classyfing a molecular structure.
       }
    */
    template <class ModuleTraits>
    class T_Molecular_structure_classifier_module : public SBL::Modules::Module_base
    {

      //Types

    public:
  
      typedef T_Molecular_structure_classifier_module<ModuleTraits>  Self;
  
      typedef SBL::Modules::Module_base                                                          Base;

      //! @}
      //! \name Traits Requirements
      //! @{

    public:

      typedef typename ModuleTraits::Molecular_structure_classifier  Molecular_structure_classifier;

      //! @}
      //! \name Other Types
      //! @{

    public:

      typedef typename Molecular_structure_classifier::Molecular_model_classifier          Molecular_model_classifier;

      typedef typename Molecular_model_classifier::Molecular_model                         Molecular_model;

      typedef typename Molecular_structure_classifier::Partner_label_classifier            Partner_label_classifier;

      typedef typename Molecular_structure_classifier::Mediator_label_classifier           Mediator_label_classifier;

      typedef typename Molecular_structure_classifier::Extra_label_classifier              Extra_label_classifier;
      

      //! \name Attributes
      //! @{

    private:


      //! Inputs

      Molecular_model* m_molecular_model;

      Partner_label_classifier* m_partner_classifier;

      Mediator_label_classifier* m_mediator_classifier;

      Extra_label_classifier* m_extra_classifier;

      //! Outputs
      
      //! The model classifier itself.
      Molecular_model_classifier*       m_model_classifier;

      //! The structure classifier itself.
      Molecular_structure_classifier*   m_structure_classifier;

      //! @}
      //! \name Constructors
      //! @{
    
    public:

      //! Default Constructor
      inline T_Molecular_structure_classifier_module(void);

      inline T_Molecular_structure_classifier_module(const Self& other);

      //! Default Constructor
      inline ~T_Molecular_structure_classifier_module(void);

      inline Self* clone(void)const;

      //! @}
      //! \name Accessors
      //! @{
    
    public:

      inline Molecular_model*& get_molecular_model(void);

      inline Partner_label_classifier*& get_partner_classifier(void);

      inline Mediator_label_classifier*& get_mediator_classifier(void);

      inline Extra_label_classifier*& get_extra_classifier(void);

      //! Const access to the file loader.
      inline const Molecular_structure_classifier& get_classifier(void)const;

      //! Access to the file loader.
      inline Molecular_structure_classifier& get_classifier(void);

      //! @}
      //! \name Requirements
      //! @{
    
    public:

      inline std::string get_name(void)const;

      //! Report high-level statistics on the module.
      inline void statistics(std::ostream& out);

      //! Report the output of the module in an output file.
      inline void report(const std::string& prefix);

      inline bool is_runnable(void)const;

      //! Construct the classifier.
      inline void run(Molecular_model& model,
		      Partner_label_classifier& partner_classifier, 
		      Mediator_label_classifier& mediator_classifier,
		      Extra_label_classifier& extra_classifier);

      //! Construct the classifier.
      inline void run(bool verbose, std::ostream& out);

      inline void reset(void);

      //! @}
      
    };//end class T_Molecular_structure_classifier_module

    //Implementation

    template <class ModuleTraits>
    T_Molecular_structure_classifier_module<ModuleTraits>::
    T_Molecular_structure_classifier_module(void)
      : m_model_classifier(NULL),
	m_structure_classifier(NULL)
    {

    }

    template <class ModuleTraits>
    T_Molecular_structure_classifier_module<ModuleTraits>::
    T_Molecular_structure_classifier_module(const Self& other)
      : m_model_classifier(NULL),
	m_structure_classifier(NULL)
    {
    }

    template <class ModuleTraits>
    T_Molecular_structure_classifier_module<ModuleTraits>::
    ~T_Molecular_structure_classifier_module(void)
    {
      if(this->m_model_classifier != NULL)
	delete this->m_model_classifier;
      this->m_model_classifier = NULL;
      if(this->m_structure_classifier != NULL)
	delete this->m_structure_classifier;
      this->m_structure_classifier = NULL;
    }

    template <class ModuleTraits>
    T_Molecular_structure_classifier_module<ModuleTraits>*
    T_Molecular_structure_classifier_module<ModuleTraits>::
    clone(void)const
    {
      return new Self(*this);
    }

    template <class ModuleTraits>
    typename T_Molecular_structure_classifier_module<ModuleTraits>::Molecular_model*&
    T_Molecular_structure_classifier_module<ModuleTraits>::
    get_molecular_model(void)
    {
      return this->m_molecular_model;
    }

    template <class ModuleTraits>
    typename T_Molecular_structure_classifier_module<ModuleTraits>::Partner_label_classifier*&
    T_Molecular_structure_classifier_module<ModuleTraits>::
    get_partner_classifier(void)
    {
      return this->m_partner_classifier;
    }

    template <class ModuleTraits>
    typename T_Molecular_structure_classifier_module<ModuleTraits>::Mediator_label_classifier*&
    T_Molecular_structure_classifier_module<ModuleTraits>::
    get_mediator_classifier(void)
    {
      return this->m_mediator_classifier;
    }

    template <class ModuleTraits>
    typename T_Molecular_structure_classifier_module<ModuleTraits>::Extra_label_classifier*&
    T_Molecular_structure_classifier_module<ModuleTraits>::
    get_extra_classifier(void)
    {
      return this->m_extra_classifier;
    }

    template <class ModuleTraits>
    const typename T_Molecular_structure_classifier_module<ModuleTraits>::Molecular_structure_classifier&
    T_Molecular_structure_classifier_module<ModuleTraits>::
    get_classifier(void)const
    {
      assert(this->m_structure_classifier != NULL);
      return *this->m_structure_classifier;
    }

    template <class ModuleTraits>
    typename T_Molecular_structure_classifier_module<ModuleTraits>::Molecular_structure_classifier&
    T_Molecular_structure_classifier_module<ModuleTraits>::
    get_classifier(void)
    {
      assert(this->m_structure_classifier != NULL);
      return *this->m_structure_classifier;
    }

    template <class ModuleTraits>
    std::string
    T_Molecular_structure_classifier_module<ModuleTraits>::
    get_name(void)const
    {
      return "Molecular_structure_classifier";
    }

    template <class ModuleTraits>
    void
    T_Molecular_structure_classifier_module<ModuleTraits>::
    statistics(std::ostream& out)
    {
      if(this->m_structure_classifier == NULL)
	return;

      for(typename Molecular_structure_classifier::Partner_labels_forest::Labels_iterator
	    it = this->m_structure_classifier->get_partners_forest().labels_begin();
	  it != this->m_structure_classifier->get_partners_forest().labels_end();
	  it++)
	for(typename Molecular_structure_classifier::Partner_labels_forest::Labels_iterator
	      jt = it;
	    jt != this->m_structure_classifier->get_partners_forest().labels_end();
	    jt++)
	  if(it != jt && 
	     !this->m_structure_classifier->get_partners_forest().is_ancestor(*it, *jt) &&
	     !this->m_structure_classifier->get_partners_forest().is_ancestor(*jt, *it))
	    for(typename Molecular_structure_classifier::Mediator_labels_forest::Labels_iterator
		  kt = this->m_structure_classifier->get_mediators_forest().labels_begin();
		kt != this->m_structure_classifier->get_mediators_forest().labels_end();
		kt++)
	      {
		unsigned nb_contacts_without_mediator = 
		  this->m_structure_classifier->get_number_of_contacts_at_interface(*it, *jt);
		unsigned nb_contacts_with_mediator = 
		  this->m_structure_classifier->get_number_of_contacts_at_interface(*it, *jt, *kt)
		  + this->m_structure_classifier->get_number_of_contacts_at_interface(*jt, *it, *kt);
		std::set<typename Molecular_structure_classifier::Particle_handle_with_order> partner_1_interface;
		this->m_structure_classifier->get_particles_at_interface(*it, *jt, std::inserter(partner_1_interface, partner_1_interface.begin()));
		this->m_structure_classifier->get_particles_at_interface(*it, *jt, *kt, std::inserter(partner_1_interface, partner_1_interface.begin()));
		std::set<typename Molecular_structure_classifier::Particle_handle_with_order> partner_2_interface;
		this->m_structure_classifier->get_particles_at_interface(*jt, *it, std::inserter(partner_2_interface, partner_2_interface.begin()));
		this->m_structure_classifier->get_particles_at_interface(*jt, *it, *kt, std::inserter(partner_2_interface, partner_2_interface.begin()));
		unsigned nb_mediators = 
		  this->m_structure_classifier->get_number_of_particles_at_interface(*kt, *it, *jt);

		out << "interface "
		    << Molecular_structure_classifier::Partner_labels_traits::to_string(*it)
		    << Molecular_structure_classifier::Partner_labels_traits::to_string(*jt)
		    << Molecular_structure_classifier::Mediator_labels_traits::to_string(*kt) << " : " << std::endl;
		out << "-- contacts (bicolor + mediated): "
		    << (nb_contacts_without_mediator + nb_contacts_with_mediator) << " = " 
		    << nb_contacts_without_mediator << " + " << nb_contacts_with_mediator << std::endl;
		out << "-- particles: (" <<  Molecular_structure_classifier::Partner_labels_traits::to_string(*it) << ") " << partner_1_interface.size() << " / " << this->m_structure_classifier->get_number_of_particles(*it)
		    << "              (" <<  Molecular_structure_classifier::Partner_labels_traits::to_string(*jt) << ") " << partner_2_interface.size() << " / " << this->m_structure_classifier->get_number_of_particles(*jt)
		    << "              (" <<  Molecular_structure_classifier::Mediator_labels_traits::to_string(*kt) << ") "<< nb_mediators << " / " << this->m_structure_classifier->get_number_of_particles(*kt) << std::endl; 
	      }
      
    }

    template <class ModuleTraits>
    void
    T_Molecular_structure_classifier_module<ModuleTraits>::
    report(const std::string& prefix)
    {
      //TODO
      assert(false);
    }

    template <class ModuleTraits>
    bool
    T_Molecular_structure_classifier_module<ModuleTraits>::
    is_runnable(void)const
    {
      return
	this->m_molecular_model != NULL &&
	this->m_partner_classifier != NULL &&
	this->m_mediator_classifier != NULL &&
	this->m_extra_classifier != NULL;
    }

    template <class ModuleTraits>
    void
    T_Molecular_structure_classifier_module<ModuleTraits>::
    run(Molecular_model& model, Partner_label_classifier& partner_classifier, Mediator_label_classifier& mediator_classifier,
	Extra_label_classifier& extra_classifier)
    {
      if(this->m_model_classifier != NULL)
	delete this->m_model_classifier;
      this->m_model_classifier = new Molecular_model_classifier(model);

      if(this->m_structure_classifier != NULL)
	delete this->m_structure_classifier;
      this->m_structure_classifier = new Molecular_structure_classifier(*this->m_model_classifier, 
									partner_classifier, mediator_classifier, extra_classifier);
    }

    template <class ModuleTraits>
    void
    T_Molecular_structure_classifier_module<ModuleTraits>::
    run(bool verbose, std::ostream& out)
    {
      this->run(*this->get_molecular_model(), *this->get_partner_classifier(), *this->get_mediator_classifier(), *this->get_extra_classifier());
    }

    template <class ModuleTraits>
    void
    T_Molecular_structure_classifier_module<ModuleTraits>::
    reset(void)
    {
      this->get_molecular_model() = NULL;
      this->get_partner_classifier() = NULL;
      this->get_mediator_classifier() = NULL;
      this->get_extra_classifier() = NULL;
    }

  }//end namespace Modules

}//end namespace SBL

#endif
