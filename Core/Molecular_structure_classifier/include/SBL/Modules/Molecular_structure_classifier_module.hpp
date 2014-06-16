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

#ifndef _SBL_MODULES_APPLICATION_MODULE_BASE_HPP_
#include <SBL/Modules/Application_module_base.hpp>
#endif

namespace SBL
{

  namespace Modules
  {

    //List of classes
    template <class MolecularStructureClassifierModuleTraits>
    class T_Molecular_structure_classifier_module;

    /**
       \addPackageComponent{Molecular_structure_classifier, T_Molecular_structure_classifier_module,
       Application's module for classifying the particles of a molecular structure following their system's labels.,

       Step 3: Identifies the atoms at the interfaces between the two partners using the \eql{\alpha}-complex classifier.

       Classifying atoms and contacts between atoms has two aspects:

       \li the geometric models level: one wishes to find all the
       contacts in a molecular model. The
       \refPackage{Molecular_model_classifier} provides different
       geometric model classifiers. In particular, the
       SBL::CSB::T_Molecular_model_classifier_for_alpha_complex class
       is used when the geometric model is an \eql{\alpha}-complex.

       \li the systems level: one wishes to find all the atoms
       belonging to a given partner, or all contacts between atoms of
       two different partners. The
       \refPackage{Molecular_structure_classifier} provides the
       SBL::CSB::T_Molecular_structure_classifier<\TParam{ParticleWithSystemLabelTraits},
       \TParam{MolecularModelClassifier}> class to classify the atoms
       endowed with a partner's label. The second template parameter
       is a model classifier used to classify the contacts in the
       molecular model.

       \tparam MolecularStructureClassifierModuleTraits Traits class defining types for classyfing a molecular structure.
       }
    */
    template <class MolecularStructureClassifierModuleTraits>
    class T_Molecular_structure_classifier_module : public SBL::Modules::Application_module_base
    {

      //Types

    public:
  
      typedef T_Molecular_structure_classifier_module<MolecularStructureClassifierModuleTraits>              Self;
  
      typedef SBL::Modules::Application_module_base                                                          Base;

      struct Module_input_base;

      //! @}
      //! \name Traits Requirements
      //! @{

    public:

      typedef typename MolecularStructureClassifierModuleTraits::Molecular_structure_classifier  Molecular_structure_classifier;

      typedef typename MolecularStructureClassifierModuleTraits:: template
      Molecular_structure_classifier_module_input<Module_input_base>                             Module_input;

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

      //! Default Constructor
      inline ~T_Molecular_structure_classifier_module(void);

      //! @}
      //! \name Accessors
      //! @{
    
    public:

      //! Const access to the file loader.
      inline const Molecular_structure_classifier& get_classifier(void)const;

      //! Access to the file loader.
      inline Molecular_structure_classifier& get_classifier(void);

      //! @}
      //! \name Requirements
      //! @{
    
    public:

      //! Report high-level statistics on the module.
      inline void statistics(std::ostream& out);

      //! Report the output of the module in an output file.
      inline void report(const std::string& prefix);

      //! Construct the classifier.
      inline void run(Molecular_model& model, Partner_label_classifier* partner_classifier, Mediator_label_classifier* mediator_classifier,
		      Extra_label_classifier* extra_classifier);

      //! Construct the classifier.
      inline void run(typename Base::Module_input* input, bool verbose, std::ostream& out);

      //! @}
      
    };//end class T_Molecular_structure_classifier_module

    //Implementation

    template <class MolecularStructureClassifierModuleTraits>
    struct T_Molecular_structure_classifier_module<MolecularStructureClassifierModuleTraits>::
      Module_input_base : public T_Molecular_structure_classifier_module<MolecularStructureClassifierModuleTraits>::Base::Module_input
    {

      Molecular_model* model;

      Partner_label_classifier* partner_classifier;

      Mediator_label_classifier* mediator_classifier;

      Extra_label_classifier* extra_classifier;

      inline Module_input_base(void)
	: model(NULL),
	  partner_classifier(NULL),
	  mediator_classifier(NULL),
	  extra_classifier(NULL)
      {
      }

    };//end class Module_input_base

    template <class MolecularStructureClassifierModuleTraits>
    T_Molecular_structure_classifier_module<MolecularStructureClassifierModuleTraits>::
    T_Molecular_structure_classifier_module(void)
      : m_model_classifier(NULL),
	m_structure_classifier(NULL)
    {

    }

    template <class MolecularStructureClassifierModuleTraits>
    T_Molecular_structure_classifier_module<MolecularStructureClassifierModuleTraits>::
    ~T_Molecular_structure_classifier_module(void)
    {
      if(this->m_model_classifier != NULL)
	delete this->m_model_classifier;
      this->m_model_classifier = NULL;
      if(this->m_structure_classifier != NULL)
	delete this->m_structure_classifier;
      this->m_structure_classifier = NULL;
    }

    template <class MolecularStructureClassifierModuleTraits>
    const typename T_Molecular_structure_classifier_module<MolecularStructureClassifierModuleTraits>::Molecular_structure_classifier&
    T_Molecular_structure_classifier_module<MolecularStructureClassifierModuleTraits>::
    get_classifier(void)const
    {
      assert(this->m_structure_classifier != NULL);
      return *this->m_structure_classifier;
    }

    template <class MolecularStructureClassifierModuleTraits>
    typename T_Molecular_structure_classifier_module<MolecularStructureClassifierModuleTraits>::Molecular_structure_classifier&
    T_Molecular_structure_classifier_module<MolecularStructureClassifierModuleTraits>::
    get_classifier(void)
    {
      assert(this->m_structure_classifier != NULL);
      return *this->m_structure_classifier;
    }

    template <class MolecularStructureClassifierModuleTraits>
    void
    T_Molecular_structure_classifier_module<MolecularStructureClassifierModuleTraits>::
    statistics(std::ostream& out)
    {
      if(this->m_structure_classifier == NULL)
	return;
      out << "Statistics on the molecular structure classifier..."<< std::endl;

      for(typename Molecular_structure_classifier::Partner_labels_forest::Labels_iterator
	    it = this->m_structure_classifier->get_partners_forest().labels_begin();
	  it != this->m_structure_classifier->get_partners_forest().labels_end();
	  it++)
	for(typename Molecular_structure_classifier::Partner_labels_forest::Labels_iterator
	      jt = it;
	    jt != this->m_structure_classifier->get_partners_forest().labels_end();
	    jt++)
	  if(it != jt)
	    for(typename Molecular_structure_classifier::Mediator_labels_forest::Labels_iterator
		  kt = this->m_structure_classifier->get_mediators_forest().labels_begin();
		kt != this->m_structure_classifier->get_mediators_forest().labels_end();
		kt++)
	      {
		unsigned nb_contacts = 
		  this->m_structure_classifier->get_number_of_contacts_at_interface(*it, *jt) + 
		  this->m_structure_classifier->get_number_of_contacts_at_interface(*it, *jt, *kt);
		unsigned nb_partner_1 = 
		  this->m_structure_classifier->get_number_of_particles_at_interface(*it, *jt, *kt) + 
		  this->m_structure_classifier->get_number_of_particles_at_interface(*it, *jt);
		unsigned nb_partner_2 = 
		  this->m_structure_classifier->get_number_of_particles_at_interface(*jt, *it, *kt) + 
		  this->m_structure_classifier->get_number_of_particles_at_interface(*jt, *it);
		unsigned nb_mediators = 
		  this->m_structure_classifier->get_number_of_particles_at_interface(*kt, *it, *jt);

		out << "-- " << nb_contacts << " contacts between the particles at the interface "
		    << Molecular_structure_classifier::Partner_labels_traits::to_string(*it)
		    << Molecular_structure_classifier::Partner_labels_traits::to_string(*jt)
		    << Molecular_structure_classifier::Mediator_labels_traits::to_string(*kt) << " (";
		out << nb_partner_1 << " / " << this->m_structure_classifier->get_number_of_particles(*it) << ", "
		    << nb_partner_2 << " / " << this->m_structure_classifier->get_number_of_particles(*jt) << ", " 
		    << nb_mediators << " / " << this->m_structure_classifier->get_number_of_particles(*kt) << ")" << std::endl; 
	      }
      
    }

    template <class MolecularStructureClassifierModuleTraits>
    void
    T_Molecular_structure_classifier_module<MolecularStructureClassifierModuleTraits>::
    report(const std::string& prefix)
    {
      //TODO
      assert(false);
    }

    template <class MolecularStructureClassifierModuleTraits>
    void
    T_Molecular_structure_classifier_module<MolecularStructureClassifierModuleTraits>::
    run(Molecular_model& model, Partner_label_classifier* partner_classifier, Mediator_label_classifier* mediator_classifier,
	Extra_label_classifier* extra_classifier)
    {
      if(this->m_model_classifier != NULL)
	delete this->m_model_classifier;
      this->m_model_classifier = NULL;
      this->m_model_classifier = new Molecular_model_classifier(model);
      if(this->m_structure_classifier != NULL)
	delete this->m_structure_classifier;
      this->m_structure_classifier = NULL;

      bool new_p = (partner_classifier == NULL);
      if(new_p)
	partner_classifier = new Partner_label_classifier();
      bool new_m = (mediator_classifier == NULL);
      if(new_m)
	mediator_classifier = new Mediator_label_classifier();
      bool new_e = (extra_classifier == NULL);
      if(new_e)
	extra_classifier = new Extra_label_classifier();
      this->m_structure_classifier = new Molecular_structure_classifier(*this->m_model_classifier, 
									*partner_classifier, *mediator_classifier, *extra_classifier);

      if(new_p)
	delete partner_classifier;
      if(new_m)
	delete mediator_classifier;
      if(new_e)
	delete extra_classifier;
    }

    template <class MolecularStructureClassifierModuleTraits>
    void
    T_Molecular_structure_classifier_module<MolecularStructureClassifierModuleTraits>::
    run(typename Base::Module_input* input, bool verbose, std::ostream& out)
    {
      assert(input != NULL);

      Module_input* input_spe = (Module_input*)input;

      assert(input_spe->model != NULL);
      this->run(*input_spe->model, input_spe->partner_classifier, input_spe->mediator_classifier, input_spe->extra_classifier);
    }

  }//end namespace Modules

}//end namespace SBL

#endif
