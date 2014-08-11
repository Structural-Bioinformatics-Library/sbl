#ifndef _SPACE_FILLING_MODEL_INTERFACE_MANAGER_EXTRA_STATS_HPP_
#define _SPACE_FILLING_MODEL_INTERFACE_MANAGER_EXTRA_STATS_HPP_

/**
   \file Space_filling_model_interface_manager_extra_stats.hpp

   \brief Generic manager for reading arguments of the program and running the calculations.
   \author Tom Dreyfus

*/

#define VERSION "0.1047-3.6-Ic-107"

#ifndef _SPACE_FILLING_MODEL_INTERFACE_TRAITS_HPP_
#include "Space_filling_model_interface_traits.hpp"
#endif

#ifndef _SBL_MODULES_MODULE_MANAGER_BASE_HPP_
#include <SBL/Modules/Module_manager_base.hpp>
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


//List of classes
template <class Traits> 
class T_Space_filling_model_interface_manager;


/**
   \addPackageComponent{Space_filling_model_interface, T_Space_filling_model_interface_manager
   , 
   Generic manager for Space_filling_model_interface.,  

   \tparam Traits Traits class defining
   the types used in Space_filling_model_interface (see
   T_Space_filling_model_interface_traits). 
   } 
*/
template <class Traits>
class T_Space_filling_model_interface_manager : public SBL::Modules::Module_manager_base
{

public:

  //All managers should inherit from this base.
  typedef SBL::Modules::Module_manager_base  Base;

private:

  typename Traits::File_loader               file_loader;
  typename Traits::Labels_loader             labels_loader;

  typedef typename SBL::Modules::T_Molecular_structure_classifier_module<T_Structure_classifier_input<Traits>, Traits>::Molecular_structure_classifier  molecular_structure_classifier;

  SBL::Modules::T_Alpha_complex_of_molecular_model_module<T_Alpha_complex_input<Traits>, Traits>             alpha_complex_module;
  SBL::Modules::T_Molecular_structure_classifier_module<T_Structure_classifier_input<Traits>, Traits>      structure_classifier_module;
  SBL::Modules::T_Buried_surface_area_with_labels_module<T_BSA_input<Traits>, Traits>                       bsa_module;
  SBL::Modules::T_Molecular_interface_builder_module<T_Interface_builder_input<Traits>, Traits>         interface_builder_module;

public:

  //Initializes the manager by adding the file loader and the  module
  inline T_Space_filling_model_interface_manager(const std::string& application_name, const std::string& specific_help): 
    Base(application_name)
  {
    Base::add_helper("Space_filling_model_interface is an application to model interfaces within a macro-molecular assembly,\nat atomic or coarse grain resolution. The interface particles are reported,\ntogether with a number of geometric, topological and bio-physical statistics describing the interfaces.\n" + specific_help);
    Base::register_loader(file_loader);
    Base::register_loader(labels_loader);
    Base::register_module(alpha_complex_module, T_Alpha_complex_input<Traits>(file_loader), "Building the alpha-complex", false);
    Base::register_module(structure_classifier_module, T_Structure_classifier_input<Traits>(std::make_pair(&labels_loader, &alpha_complex_module)), "Classifying the molecular structure", false);
    Base::register_module(bsa_module, T_BSA_input<Traits>(alpha_complex_module), "Computing the BSA of partners", true);
    Base::register_module(interface_builder_module, T_Interface_builder_input<Traits>(structure_classifier_module), "Constructing all the interfaces", true);
  }

  // print (# atoms at interface with label L) / (# nb atoms with label L) for all primitive labels
  void ratio_of_atoms_at_interface_by_label(void);
};

template <class Traits>
void T_Space_filling_model_interface_manager<Traits>::ratio_of_atoms_at_interface_by_label(void)
{
  typename T_Space_filling_model_interface_manager<Traits>::molecular_structure_classifier structure_classifier = this->structure_classifier_module.get_classifier();
  typename T_Space_filling_model_interface_manager<Traits>::molecular_structure_classifier::Partner_labels_forest partners_forest =  structure_classifier.get_partners_forest();
  //typename T_Space_filling_model_interface_manager<Traits>::molecular_structure_classifier::Partner_labels_forest::Primitive_labels_iterator labels_end = 
  //  partners_forest.primitive_labels_end();
  typename T_Space_filling_model_interface_manager<Traits>::molecular_structure_classifier::Partner_labels_forest::Labels_iterator labels_end = 
    partners_forest.labels_end();
  //typename T_Space_filling_model_interface_manager<Traits>::molecular_structure_classifier::Partner_labels_forest::Primitive_labels_iterator it = 
  //  partners_forest.primitive_labels_begin();
  typename T_Space_filling_model_interface_manager<Traits>::molecular_structure_classifier::Partner_labels_forest::Labels_iterator it = 
    partners_forest.labels_begin();

  // DEBUG
  // std::map<std::string, unsigned int> nb_atoms_at_interface;
  // std::map<std::string, unsigned int> nb_atoms_total;
  std::map<std::string, double> atoms_at_interface_ratio;
  typename T_Space_filling_model_interface_manager<Traits>::molecular_structure_classifier::Partner_labels_traits::Label label_ag = T_Space_filling_model_interface_manager<Traits>::molecular_structure_classifier::Partner_labels_traits::AG_LABEL;

  // Atoms by label
  // for (it = labels_begin; it != labels_end; ++it)
  for (; it != labels_end; ++it)
    {
      std::set<typename T_Space_filling_model_interface_manager<Traits>::molecular_structure_classifier::Particle_handle_with_order> interface_atoms;
      std::set<typename T_Space_filling_model_interface_manager<Traits>::molecular_structure_classifier::Particle_handle_with_order> atoms_total;
      typename T_Space_filling_model_interface_manager<Traits>::molecular_structure_classifier::Partner_labels_traits::Label label = *it;
      std::string label_str = T_Space_filling_model_interface_manager<Traits>::molecular_structure_classifier::Partner_labels_traits::to_string(label);
      typename T_Space_filling_model_interface_manager<Traits>::molecular_structure_classifier::Partner_labels_traits::Label label_other;
      double ratio = 0;
      // we look at the Ag, the parner is the whole IG. Otherwise it is the whole Ag.
      if (label == label_ag)
	label_other = T_Space_filling_model_interface_manager<Traits>::molecular_structure_classifier::Partner_labels_traits::IG_LABEL;
      else
	label_other = label_ag;
      // Interface atoms
      structure_classifier.get_particles_at_interface(label, label_other,
						      std::inserter(interface_atoms, interface_atoms.begin()));
      for(unsigned i = 1; i < T_Space_filling_model_interface_manager<Traits>::molecular_structure_classifier::Mediator_labels_traits::get_number_of_primitive_labels(); i++)
	structure_classifier.get_particles_at_interface(label, label_other, typename T_Space_filling_model_interface_manager<Traits>::molecular_structure_classifier::Mediator_labels_traits::Label(i),
					      std::inserter(interface_atoms, interface_atoms.begin()));

      // All atoms
      structure_classifier.get_particles(label, std::inserter(atoms_total, atoms_total.begin()));     
      // DEBUG
      // nb_atoms_at_interface[label_str] = interface_atoms.size();
      // nb_atoms_total[label_str] = atoms_total.size();
      
      //ratio = 0 if there is no particles
      if(atoms_total.size())
	ratio = static_cast<double>(interface_atoms.size()) / atoms_total.size();
      atoms_at_interface_ratio[label_str] = ratio;
    }

  // output
  std::stringstream fss_count;
  fss_count << Base::get_output_prefix() << "_atoms_at_interface_ratio.xml";
  std::ofstream ofs_count(fss_count.str().c_str());
  assert(ofs_count.good());
  // scope to close the archive before the file handle
  {
    boost::archive::xml_oarchive oa(ofs_count);
    oa << boost::serialization::make_nvp("atoms_at_interface_ratio", atoms_at_interface_ratio);
  }
  ofs_count.close();
  /*
  // DEBUG
  for (std::map<std::string, unsigned int>::iterator mit = nb_atoms_at_interface.begin();
       mit != nb_atoms_at_interface.end(); ++mit)
    std::cout << mit->first << ": " << mit->second << std::endl;
  std::cout << std::endl;
  for (std::map<std::string, unsigned int>::iterator mit = nb_atoms_total.begin();
       mit != nb_atoms_total.end(); ++mit)
    std::cout << mit->first << ": " << mit->second << std::endl;
  */
}

#endif
