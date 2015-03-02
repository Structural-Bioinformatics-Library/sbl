<<<<<<< HEAD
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
#ifndef _SBL_MODULES_MOLECULAR_STRUCTURE_CLASSIFIER_MODULE_HPP_
#define _SBL_MODULES_MOLECULAR_STRUCTURE_CLASSIFIER_MODULE_HPP_

/** \file Molecular_structure_classifier_module.hpp
   \brief Module classifying the particles of a molecular structure following their system's labels.
   \author Frederic Cazals and Tom Dreyfus
   \details 
   <b>Namespace</b>: Modules\n

   <b>Dependency level</b>: 0\n

   <b>Dependency list</b>: None\n
 
   <b>External Dependency list</b> :

*/

#ifndef _SBL_MODULES_MODULE_BASE_HPP_
#include <SBL/Modules/Module_base.hpp>
#endif

#ifndef _BOOST_ARCHIVE_XML_OARCHIVE_HPP_
#include <boost/archive/xml_oarchive.hpp>
#endif
#ifndef _BOOST_SERIALIZATION_MAP_HPP_
#include <boost/serialization/map.hpp>
#endif

#ifndef _BOOST_SERIALIZATION_VECTOR_HPP_
#include <boost/serialization/vector.hpp>
#endif


namespace SBL
{

  namespace Modules
  {

    //List of classes
    template <class ModuleTraits>
    class T_Molecular_structure_classifier_module;

    /**
       \addModule{Molecular_structure_classifier, T_Molecular_structure_classifier_module,
       Module classifying the particles of a molecular structure following their system's labels.,

       \details Classifying atoms and contacts between atoms has two aspects:       

       \li the geometric models level: one wishes to find all the
       contacts in a molecular model. The
       \refPackage{Molecular_model_classifier} provides different
       geometric model classifiers. In particular\, the
       SBL::CSB::T_Molecular_model_classifier_for_alpha_complex class
       is used when the geometric model is an \eql{\alpha}-complex.

       \li the systems level: one wishes to find all the particles
       belonging to a given partner\, or all contacts between particles of
       two different partners. The
       \refPackage{Molecular_structure_classifier} provides the
       SBL::CSB::T_Molecular_structure_classifier<\TParam{ParticleWithSystemLabelTraits}\,
       \TParam{MolecularModelClassifier}> class to classify the particles
       endowed with a partner's label. The second template parameter
       is a model classifier used to classify the contacts in the
       molecular model.

       The input molecular model can be set using the method
       T_Molecular_structure_classifier_module::get_molecular_model\,
       that returns a reference over a pointer on the input geometric
       moel. 

       The system's label of a particle is determined by a system's
       label classifier. There is one classifier for each category of
       system's label\, that are partners\, mediators and extras. These
       can be set using the methods
       T_Molecular_structure_classifier_module::get_partner_classifier\,
       T_Molecular_structure_classifier_module::get_mediator_classifier
       and
       T_Molecular_structure_classifier_module::get_extra_classifier
       . For moredetails on these primitive labels classifier\, see
       \refPackage{MolecularSystemLabelsTraits}.


       \tparam ModuleTraits Traits class defining the type
       T_Molecular_structure_classifier_module::Molecular_structure_classifier.
       }
    */
    template <class ModuleTraits>
    class T_Molecular_structure_classifier_module : public SBL::Modules::Module_base
    {

      //Types

    public:
  
      typedef T_Molecular_structure_classifier_module<ModuleTraits>  Self;
  
      typedef SBL::Modules::Module_base                              Base;

      //! \name Traits Requirements
      //! @{

    public:

      //! \copydoc SBL::CSB::T_Molecular_structure_classifier
      typedef typename ModuleTraits::Molecular_structure_classifier  Molecular_structure_classifier;

      //! @}
      //! \name Other Types
      //! @{

    public:

      //! \copydoc SBL::CSB::T_Molecular_structure_classifier::Molecular_model_classifier
      typedef typename Molecular_structure_classifier::Molecular_model_classifier          Molecular_model_classifier;

      //! \copydoc SBL::CSB::T_Molecular_structure_classifier::Molecular_model
      typedef typename Molecular_model_classifier::Molecular_model                         Molecular_model;

      //! \copydoc SBL::CSB::T_Molecular_structure_classifier::Partner_label_classifier
      typedef typename Molecular_structure_classifier::Partner_label_classifier            Partner_label_classifier;

      //! \copydoc SBL::CSB::T_Molecular_structure_classifier::Mediator_label_classifier
      typedef typename Molecular_structure_classifier::Mediator_label_classifier           Mediator_label_classifier;

      //! \copydoc SBL::CSB::T_Molecular_structure_classifier::Extra_label_classifier
      typedef typename Molecular_structure_classifier::Extra_label_classifier              Extra_label_classifier;
      
      //! @}
      //! \name Attributes
      //! @{

    private:

      //! Input molecular model.
      Molecular_model*                m_molecular_model;

      //! Input partner's label classifier.
      Partner_label_classifier*       m_partner_classifier;

      //! Input mediator's label classifier.
      Mediator_label_classifier*      m_mediator_classifier;

      //! Input extra's label classifier.
      Extra_label_classifier*         m_extra_classifier;

      //! Output model classifier.
      Molecular_model_classifier*     m_model_classifier;

      //! Output structure classifier.
      Molecular_structure_classifier* m_structure_classifier;

      //! \cond INTERNAL_PUBLIC_METHODS

      //! @}
      //! \name Constructors / Destructors
      //! @{
    
    public:

      //! Constructs the module with default parameters, and no input / output..
      inline T_Molecular_structure_classifier_module(void);

      //! Constructs the module by cloning the parameters but not the input / output.
      inline T_Molecular_structure_classifier_module(const Self& other);

      //! Deletes the model and structure classifiers.
      inline ~T_Molecular_structure_classifier_module(void);

      //! \endcond

      //! @}
      //! \name Input Accessors
      //! @{
    
    public:

      //! Reference to a pointer over the input molecular model.
      inline Molecular_model*& get_molecular_model(void);

      //! Reference to a pointer over the input partner's labels classifier.
      inline Partner_label_classifier*& get_partner_classifier(void);

      //! Reference to a pointer over the input mediator's labels classifier.
      inline Mediator_label_classifier*& get_mediator_classifier(void);

      //! Reference to a pointer over the input extra's labels classifier.
      inline Extra_label_classifier*& get_extra_classifier(void);

      //! @}
      //! \name Output Accessors
      //! @{
    
    public:

      //! Const reference to the output structure classifier.
      inline const Molecular_structure_classifier& get_classifier(void)const;

      //! Reference to the output structure classifier.
      inline Molecular_structure_classifier& get_classifier(void);

      //! @}
      //! \name Mandatory Requirements
      //! @{
    
    public:

      //! \copydoc SBL::Modules::Module_base::run
      inline void run(bool verbose, std::ostream& out);

      //! \copydoc SBL::Modules::Module_base::is_runnable
      inline bool is_runnable(void)const;

      //! \copydoc SBL::Modules::Module_base::statistics
      inline void statistics(std::ostream& out);

      //! \copydoc SBL::Modules::Module_base::clone
      inline Self* clone(void)const;

      //! \copydoc SBL::Modules::Module_base::get_name
      inline std::string get_name(void)const;

      //! @}
      //! \name Optional Requirements
      //! @{
    
    public:

      //! \copydoc SBL::Modules::Module_base::check_options
      inline bool check_options(std::string& message)const;

      //! \copydoc SBL::Modules::Module_base::get_output_prefix
      inline std::string get_output_prefix(void)const;

      //! \copydoc SBL::Modules::Module_base::report
      inline void report(const std::string& prefix);

      //! @}
      //! \name Internal Methods
      //! @{

    private:

      //! Construct the classifier.
      inline void run(Molecular_model& model,
		      Partner_label_classifier& partner_classifier, 
		      Mediator_label_classifier& mediator_classifier,
		      Extra_label_classifier& extra_classifier);

      //! @}
      
    };//end class T_Molecular_structure_classifier_module

    //Implementation

    //! \cond INTERNAL_PUBLIC_METHODS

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

    //! \endcond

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
    void
    T_Molecular_structure_classifier_module<ModuleTraits>::
    run(bool verbose, std::ostream& out)
    {
      this->run(*this->get_molecular_model(), *this->get_partner_classifier(), *this->get_mediator_classifier(), *this->get_extra_classifier());
    }

    template <class ModuleTraits>
    bool
    T_Molecular_structure_classifier_module<ModuleTraits>::
    is_runnable(void)const
    {
      return true;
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
    T_Molecular_structure_classifier_module<ModuleTraits>*
    T_Molecular_structure_classifier_module<ModuleTraits>::
    clone(void)const
    {
      return new Self(*this);
    }

    template <class ModuleTraits>
    std::string
    T_Molecular_structure_classifier_module<ModuleTraits>::
    get_name(void)const
    {
      return "SBL::Modules::T_Molecular_structure_classifier_module";
    }

    template <class ModuleTraits>
    bool
    T_Molecular_structure_classifier_module<ModuleTraits>::
    check_options(std::string& message)const
    {
      return Base::check_options(message);
    }

    template <class ModuleTraits>
    std::string
    T_Molecular_structure_classifier_module<ModuleTraits>::
    get_output_prefix(void)const
    {
      return Base::get_output_prefix();
    }

    template <class ModuleTraits>
=======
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
#ifndef _SBL_MODULES_MOLECULAR_STRUCTURE_CLASSIFIER_MODULE_HPP_
#define _SBL_MODULES_MOLECULAR_STRUCTURE_CLASSIFIER_MODULE_HPP_

/** \file Molecular_structure_classifier_module.hpp
   \brief Module classifying the particles of a molecular structure following their system's labels.
   \author Frederic Cazals and Tom Dreyfus
   \details 
   <b>Namespace</b>: Modules\n

   <b>Dependency level</b>: 0\n

   <b>Dependency list</b>: None\n
 
   <b>External Dependency list</b> :

*/

#ifndef _SBL_MODULES_MODULE_BASE_HPP_
#include <SBL/Modules/Module_base.hpp>
#endif

#ifndef _BOOST_ARCHIVE_XML_OARCHIVE_HPP_
#include <boost/archive/xml_oarchive.hpp>
#endif
#ifndef _BOOST_SERIALIZATION_MAP_HPP_
#include <boost/serialization/map.hpp>
#endif

#ifndef _BOOST_SERIALIZATION_VECTOR_HPP_
#include <boost/serialization/vector.hpp>
#endif

#ifndef _BOOST_SERIALIZATION_LIST_HPP_
#include <boost/serialization/list.hpp>
#endif

#ifndef _BOOST_SERIALIZATION_UTILITY_HPP_
#include <boost/serialization/utility.hpp>
#endif

namespace SBL
{

  namespace Modules
  {

    //List of classes
    template <class ModuleTraits>
    class T_Molecular_structure_classifier_module;

    /**
       \sbl_add_module{Molecular_structure_classifier, T_Molecular_structure_classifier_module,
       Module classifying the particles of a molecular structure following their system's labels.,

       \details Classifying atoms and contacts between atoms has two aspects:       

       \li the geometric models level: one wishes to find all the
       contacts in a molecular model. The
       \sbl_ref_package{Molecular_model_classifier} provides different
       geometric model classifiers. In particular\, the
       SBL::CSB::T_Molecular_model_classifier_for_alpha_complex class
       is used when the geometric model is an \sbl_eql{\alpha}-complex.

       \li the systems level: one wishes to find all the particles
       belonging to a given partner\, or all contacts between particles of
       two different partners. The
       \sbl_ref_package{Molecular_structure_classifier} provides the
       SBL::CSB::T_Molecular_structure_classifier<\sbl_tparam{ParticleWithSystemLabelTraits}\,
       \sbl_tparam{MolecularModelClassifier}> class to classify the particles
       endowed with a partner's label. The second template parameter
       is a model classifier used to classify the contacts in the
       molecular model.

       The input molecular model can be set using the method
       T_Molecular_structure_classifier_module::get_molecular_model\,
       that returns a reference over a pointer on the input geometric
       moel. 

       The system's label of a particle is determined by a system's
       label classifier. There is one classifier for each category of
       system's label\, that are partners\, mediators and extras. These
       can be set using the methods
       T_Molecular_structure_classifier_module::get_partner_classifier\,
       T_Molecular_structure_classifier_module::get_mediator_classifier
       and
       T_Molecular_structure_classifier_module::get_extra_classifier
       . For moredetails on these primitive labels classifier\, see
       \sbl_ref_package{MolecularSystemLabelsTraits}.


       \tparam ModuleTraits Traits class defining the type
       T_Molecular_structure_classifier_module::Molecular_structure_classifier.
       }
    */
    template <class ModuleTraits>
    class T_Molecular_structure_classifier_module : public SBL::Modules::Module_base
    {

      //Types

    public:
  
      typedef T_Molecular_structure_classifier_module<ModuleTraits>  Self;
  
      typedef SBL::Modules::Module_base                              Base;

      //! \name Traits Requirements
      //! @{

    public:

      //! \copydoc SBL::CSB::T_Molecular_structure_classifier
      typedef typename ModuleTraits::Molecular_structure_classifier  Molecular_structure_classifier;

      //! @}
      //! \name Other Types
      //! @{

    public:

      //! \copydoc SBL::CSB::T_Molecular_structure_classifier::Molecular_model_classifier
      typedef typename Molecular_structure_classifier::Molecular_model_classifier          Molecular_model_classifier;

      //! \copydoc SBL::CSB::T_Molecular_structure_classifier::Molecular_model
      typedef typename Molecular_model_classifier::Molecular_model                         Molecular_model;

      //! \copydoc SBL::CSB::T_Molecular_structure_classifier::Partner_label_classifier
      typedef typename Molecular_structure_classifier::Partner_label_classifier            Partner_label_classifier;

      //! \copydoc SBL::CSB::T_Molecular_structure_classifier::Mediator_label_classifier
      typedef typename Molecular_structure_classifier::Mediator_label_classifier           Mediator_label_classifier;

      //! \copydoc SBL::CSB::T_Molecular_structure_classifier::Extra_label_classifier
      typedef typename Molecular_structure_classifier::Extra_label_classifier              Extra_label_classifier;
      
      //! @}
      //! \name Attributes
      //! @{

    private:

      //! Input molecular model.
      Molecular_model*                m_molecular_model;

      //! Input partner's label classifier.
      Partner_label_classifier*       m_partner_classifier;

      //! Input mediator's label classifier.
      Mediator_label_classifier*      m_mediator_classifier;

      //! Input extra's label classifier.
      Extra_label_classifier*         m_extra_classifier;

      //! Output model classifier.
      Molecular_model_classifier*     m_model_classifier;

      //! Output structure classifier.
      Molecular_structure_classifier* m_structure_classifier;

      //! \cond INTERNAL_PUBLIC_METHODS

      //! @}
      //! \name Constructors / Destructors
      //! @{
    
    public:

      //! Constructs the module with default parameters, and no input / output..
      inline T_Molecular_structure_classifier_module(void);

      //! Constructs the module by cloning the parameters but not the input / output.
      inline T_Molecular_structure_classifier_module(const Self& other);

      //! Deletes the model and structure classifiers.
      inline ~T_Molecular_structure_classifier_module(void);

      //! \endcond

      //! @}
      //! \name Input Accessors
      //! @{
    
    public:

      //! Reference to a pointer over the input molecular model.
      inline Molecular_model*& get_molecular_model(void);

      //! Reference to a pointer over the input partner's labels classifier.
      inline Partner_label_classifier*& get_partner_classifier(void);

      //! Reference to a pointer over the input mediator's labels classifier.
      inline Mediator_label_classifier*& get_mediator_classifier(void);

      //! Reference to a pointer over the input extra's labels classifier.
      inline Extra_label_classifier*& get_extra_classifier(void);

      //! @}
      //! \name Output Accessors
      //! @{
    
    public:

      //! Const reference to the output structure classifier.
      inline const Molecular_structure_classifier& get_classifier(void)const;

      //! Reference to the output structure classifier.
      inline Molecular_structure_classifier& get_classifier(void);

      //! @}
      //! \name Mandatory Requirements
      //! @{
    
    public:

      //! \copydoc SBL::Modules::Module_base::run
      inline void run(bool verbose, std::ostream& out);

      //! \copydoc SBL::Modules::Module_base::is_runnable
      inline bool is_runnable(void)const;

      //! \copydoc SBL::Modules::Module_base::statistics
      inline void statistics(std::ostream& out);

      //! \copydoc SBL::Modules::Module_base::clone
      inline Self* clone(void)const;

      //! \copydoc SBL::Modules::Module_base::get_name
      inline std::string get_name(void)const;

      //! @}
      //! \name Optional Requirements
      //! @{
    
    public:

      //! \copydoc SBL::Modules::Module_base::check_options
      inline bool check_options(std::string& message)const;

      //! \copydoc SBL::Modules::Module_base::get_output_prefix
      inline std::string get_output_prefix(void)const;

      //! \copydoc SBL::Modules::Module_base::report
      inline void report(const std::string& prefix);

      //! @}
      //! \name Internal Methods
      //! @{

    private:

      //! Construct the classifier.
      inline void run(Molecular_model& model,
		      Partner_label_classifier& partner_classifier, 
		      Mediator_label_classifier& mediator_classifier,
		      Extra_label_classifier& extra_classifier);

      //! @}
      
    };//end class T_Molecular_structure_classifier_module

    //Implementation

    //! \cond INTERNAL_PUBLIC_METHODS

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

    //! \endcond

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
>>>>>>> origin/develop
    void
    T_Molecular_structure_classifier_module<ModuleTraits>::
    report(const std::string& prefix)
    {

      std::list<std::pair<std::string, std::list<typename Molecular_structure_classifier::Particle> > > particles_by_label;

      for (typename Molecular_structure_classifier::Partner_labels_forest::Primitive_labels_iterator 
	     it = this->m_structure_classifier->get_partners_forest().primitive_labels_begin();
	   it !=  this->m_structure_classifier->get_partners_forest().primitive_labels_end();
	   ++it)
	{
	  particles_by_label.push_back(std::pair<std::string, std::list<typename Molecular_structure_classifier::Particle> >());
	  typename Molecular_structure_classifier::Partner_labels_traits::Label label = *it;
	  particles_by_label.back().first = Molecular_structure_classifier::Partner_labels_traits::to_string(label);
	  std::vector<typename Molecular_structure_classifier::Particle_handle> particles;
	  this->m_structure_classifier->get_particles(label, std::back_inserter(particles));
	  for(unsigned i = 0; i < particles.size(); i++)
	    particles_by_label.back().second.push_back(*particles[i]);
	    
	}

      // output
      std::stringstream fss;
      fss << prefix << "_molecular_structure_classifier_report.xml";
      std::ofstream ofs(fss.str().c_str());
      assert(ofs.good());
      // scope to close the archive before the file handle
      {
	boost::archive::xml_oarchive oa(ofs);
	oa << boost::serialization::make_nvp("particles_by_label", particles_by_label);
      }
      ofs.close();
    }

    // template <class ModuleTraits>
    // void
    // T_Molecular_structure_classifier_module<ModuleTraits>::
    // report(const std::string& prefix)
    // {
    //   // Base::report(prefix);
    //   std::map<std::string, unsigned> number_of_particles_by_label;      
    //   for (typename Molecular_structure_classifier::Partner_labels_forest::Primitive_labels_iterator 
    // 	     it = this->m_structure_classifier->get_partners_forest().primitive_labels_begin();
    // 	   it !=  this->m_structure_classifier->get_partners_forest().primitive_labels_end();
    // 	   ++it)
    // 	{
    // 	  typename Molecular_structure_classifier::Partner_labels_traits::Label label = *it;
    // 	  std::string label_str = Molecular_structure_classifier::Partner_labels_traits::to_string(label);
    // 	  number_of_particles_by_label[label_str] = this->m_structure_classifier->get_number_of_particles(label);
    // 	}

    //   // output
    //   std::stringstream fss_count;
    //   fss_count << prefix << "_molecular_structure_classifier_report.xml";
    //   std::ofstream ofs_count(fss_count.str().c_str());
    //   assert(ofs_count.good());
    //   // scope to close the archive before the file handle
    //   {
    // 	boost::archive::xml_oarchive oa(ofs_count);
    // 	oa << boost::serialization::make_nvp("number_of_particles_by_label", number_of_particles_by_label);
    //   }
    //   ofs_count.close();
    // }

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

  }//end namespace Modules

}//end namespace SBL

#endif
