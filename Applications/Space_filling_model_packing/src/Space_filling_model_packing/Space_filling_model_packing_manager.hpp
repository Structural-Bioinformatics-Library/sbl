#ifndef _SPACE_FILLING_MODEL_PACKING_MANAGER_HPP_
#define _SPACE_FILLING_MODEL_PACKING_MANAGER_HPP_

/**
   \file Space_filling_model_packing_manager.hpp

   \brief Generic manager for reading arguments of the program and running the calculations.
   \author Tom Dreyfus

 */

#define VERSION "0.1047-3.6-Ic-107"


#ifndef _SBL_MODULES_APPLICATION_MANAGER_BASE_HPP_
#include <SBL/Modules/Application_manager_base.hpp>
#endif

#ifndef _SBL_MODULES_FILE_LOADER_MODULE_HPP_
#include <SBL/Modules/File_loader_module.hpp>
#endif

#ifndef _SBL_MODULES_PARTNER_LABELS_TRAITS_MODULE_HPP_
#include <SBL/Modules/Partner_labels_traits_module.hpp>
#endif

#ifndef _SBL_MODULES_ALPHA_COMPLEX_OF_MOLECULAR_MODEL_MODULE_HPP_
#include <SBL/Modules/Alpha_complex_of_molecular_model_module.hpp>
#endif

#ifndef _SBL_MODULES_MOLECULAR_STRUCTURE_CLASSIFIER_MODULE_HPP_
#include <SBL/Modules/Molecular_structure_classifier_module.hpp>
#endif

#ifndef _SBL_MODULES_UNION_OF_BALLS_BOUNDARY_3_MODULE_HPP_
#include <SBL/Modules/Union_of_balls_boundary_3_module.hpp>
#endif

#ifndef _SBL_MODULES_UNION_OF_BALLS_SURFACE_VOLUME_3_MODULE_HPP_
#include <SBL/Modules/Union_of_balls_surface_volume_3_module.hpp>
#endif

#ifndef _SBL_MODULES_UNION_OF_BALLS_BOUNDARY_PATCH_SHELLING_3_MODULE_HPP_
#include <SBL/Modules/Union_of_balls_boundary_patch_shelling_3_module.hpp>
#endif

#ifndef _BOOST_ITERATOR_INDIRECT_ITERATOR_HPP_
#define _BOOST_ITERATOR_INDIRECT_ITERATOR_HPP_
#include <boost/iterator/indirect_iterator.hpp>
#endif

//List of classes
template <class SpaceFillingModelPackingTraits> 
class T_Space_filling_model_packing_manager;


/**
   \addPackageComponent{Space_filling_model_packing, T_Space_filling_model_packing_manager
   , 
   Generic manager for Space_filling_model_packing.,  

   \tparam SpaceFillingModelPackingTraits Traits class defining
   the types used in Space_filling_model_packing (see
   T_Space_filling_model_packing_traits). 
   } 
*/
template <class SpaceFillingModelPackingTraits>
class T_Space_filling_model_packing_manager : public SBL::Modules::Application_manager_base
{

  //Types

public:

  typedef T_Space_filling_model_packing_manager<SpaceFillingModelPackingTraits> Self;

  typedef SBL::Modules::Application_manager_base                                Base;

  //! \name Attributes
  //! @{

private:

  SBL::Modules::T_Partner_labels_traits_module<SpaceFillingModelPackingTraits>*                    m_partner_labels_module;

  SBL::Modules::T_File_loader_module<SpaceFillingModelPackingTraits>*                              m_file_loader_module;

  SBL::Modules::T_Alpha_complex_of_molecular_model_module<SpaceFillingModelPackingTraits>*         m_alpha_complex_module;

  SBL::Modules::T_Molecular_structure_classifier_module<SpaceFillingModelPackingTraits>*           m_structure_classifier_module;

  SBL::Modules::T_Union_of_balls_surface_volume_3_module<SpaceFillingModelPackingTraits, 
							 typename SpaceFillingModelPackingTraits::Spherical_kernel>* m_surface_volume_module;

  SBL::Modules::T_Union_of_balls_boundary_3_module<SpaceFillingModelPackingTraits>*   m_boundary_module;

  SBL::Modules::T_Union_of_balls_boundary_patch_shelling_3_module<SpaceFillingModelPackingTraits>* m_patch_sheller_module;
    
public:
  
  //! Construct the manager by initializing the name of the application, and the specific helper to use.
  inline T_Space_filling_model_packing_manager(const std::string& application_name, const std::string& specific_help);

public:

  //! Destruct the labels' hierarchy, the alpha-complex, the classifiers, the itnerface builder, and the bsa builder..
  inline ~T_Space_filling_model_packing_manager(void);

  inline void run_application(void); 
  
};//end class T_Space_filling_model_packing_manager
  
//Implementation
  
template <class SpaceFillingModelPackingTraits>
T_Space_filling_model_packing_manager<SpaceFillingModelPackingTraits>::
T_Space_filling_model_packing_manager(const std::string& application_name, const std::string& specific_help)
  : Base(application_name),
    m_partner_labels_module(new SBL::Modules::T_Partner_labels_traits_module<SpaceFillingModelPackingTraits>()),
    m_file_loader_module(new SBL::Modules::T_File_loader_module<SpaceFillingModelPackingTraits>()),
    m_alpha_complex_module(new SBL::Modules::T_Alpha_complex_of_molecular_model_module<SpaceFillingModelPackingTraits>()),
    m_structure_classifier_module(new SBL::Modules::T_Molecular_structure_classifier_module<SpaceFillingModelPackingTraits>()),
  m_surface_volume_module(new SBL::Modules::T_Union_of_balls_surface_volume_3_module<SpaceFillingModelPackingTraits, 
			  typename SpaceFillingModelPackingTraits::Spherical_kernel>()),
    m_boundary_module(new SBL::Modules::T_Union_of_balls_boundary_3_module<SpaceFillingModelPackingTraits>()),
  m_patch_sheller_module(new SBL::Modules::T_Union_of_balls_boundary_patch_shelling_3_module<SpaceFillingModelPackingTraits>())
{
    Base::add_module(this->m_partner_labels_module);
    Base::add_module(this->m_file_loader_module);
    Base::add_module(this->m_alpha_complex_module);
    Base::add_module(this->m_structure_classifier_module);
    Base::add_module(this->m_surface_volume_module);
    Base::add_module(this->m_boundary_module);
    Base::add_module(this->m_patch_sheller_module);
}
  
template <class SpaceFillingModelPackingTraits>
T_Space_filling_model_packing_manager<SpaceFillingModelPackingTraits>::
~T_Space_filling_model_packing_manager(void)
{
    delete this->m_partner_labels_module;
    delete this->m_file_loader_module;
    delete this->m_alpha_complex_module;
    delete this->m_structure_classifier_module;
    delete this->m_surface_volume_module;
    delete this->m_boundary_module;
    delete this->m_patch_sheller_module;
}


// template <class SpaceFillingModelPackingTraits>
// void T_Space_filling_model_packing_manager<SpaceFillingModelPackingTraits>::
// write_XML_file(const typename SpaceFillingModelPackingTraits::Tricolor_interface& interface,
// 	       const typename SpaceFillingModelPackingTraits::Shelling_forest& shelling_forest,
// 	       typename SpaceFillingModelPackingTraits::Output_archive* xml)
// {
//   std::list<typename SpaceFillingModelPackingTraits::Serialized_output> particles_A;
//   for(typename SpaceFillingModelPackingTraits::Tricolor_interface::Particles_of_label_iterator
// 	it = interface.particles_begin(interface.get_first_partner());
//       it != interface.particles_end(interface.get_first_partner()); it++)
//     particles_A.push_back(typename SpaceFillingModelPackingTraits::Serialized_output(*it, 1, this->m_volume->volume(*it)));
//   std::string partner_A_name = 	"interface_atoms_" + SpaceFillingModelPackingTraits::Partner_labels_traits::to_string(interface.get_first_partner());


//   std::list<typename SpaceFillingModelPackingTraits::Serialized_output> particles_B;
//   for(typename SpaceFillingModelPackingTraits::Tricolor_interface::Particles_of_label_iterator
// 	it = interface.particles_begin(interface.get_second_partner());
//       it != interface.particles_end(interface.get_second_partner()); it++)
//     particles_B.push_back(typename SpaceFillingModelPackingTraits::Serialized_output(*it, 1, this->m_volume->volume(*it)));
//   std::string partner_B_name = 	"interface_atoms_" + SpaceFillingModelPackingTraits::Partner_labels_traits::to_string(interface.get_second_partner());
  
//   *xml << boost::serialization::make_nvp(partner_A_name.c_str(), particles_A);
//   *xml << boost::serialization::make_nvp(partner_B_name.c_str(), particles_B);
// }

// template <class SpaceFillingModelPackingTraits>
// void T_Space_filling_model_packing_manager<SpaceFillingModelPackingTraits>::
// write_XML_file(void)
// {

//   for(unsigned i = 0; i < this->m_interfaces.size(); i++)
//     {

//       std::string f_name = this->m_dapp.get_output_prefix() + "_" +
// 	SpaceFillingModelPackingTraits::Partner_labels_traits::to_string(this->m_interfaces[i].get_first_partner()) + 
// 	SpaceFillingModelPackingTraits::Partner_labels_traits::to_string(this->m_interfaces[i].get_second_partner()) + 
// 	SpaceFillingModelPackingTraits::Mediator_labels_traits::to_string(this->m_interfaces[i].get_mediator()) +
// 	".xml";
//       std::ofstream xml_out(f_name.c_str());
//       typename SpaceFillingModelPackingTraits::Output_archive* xml = new typename SpaceFillingModelPackingTraits::Output_archive(xml_out);
//       this->write_XML_file(this->m_interfaces[i], this->m_shelling_forests[i], xml);
// 	delete xml;
//       xml_out.close();
//     }
  
  
// }

template <class SpaceFillingModelPackingTraits>
void T_Space_filling_model_packing_manager<SpaceFillingModelPackingTraits>::run_application(void)
{
    Base::step_begin("Loading Partners");
    Base::step_end();

    Base::step_begin("Loading File");
    this->m_file_loader_module->run();
    Base::step_end();

    Base::step_begin("Building Alpha-complex");
    this->m_alpha_complex_module->run(this->m_file_loader_module->get_input_data().begin(),
				      this->m_file_loader_module->get_input_data().end(),
				      this->m_partner_labels_module->get_classifier(),
				      this->m_file_loader_module->get_file_loader().get_radius_of_water_probe());
    Base::step_end();

    Base::step_begin("Classifying the Molecular Structure");
    this->m_structure_classifier_module->run(this->m_alpha_complex_module->get_alpha_complex());
    Base::step_end();

    Base::step_begin("Computing Volumes");
    this->m_surface_volume_module->run(this->m_alpha_complex_module->get_alpha_complex());
    Base::step_end();

    Base::step_begin("Building the boundaries of all labels");

    std::map<typename SpaceFillingModelPackingTraits::Partner_labels_traits::Label, 
	     SBL::Modules::T_Alpha_complex_of_molecular_model_module<SpaceFillingModelPackingTraits> >
      alpha_complex_partner_modules;
    std::map<typename SpaceFillingModelPackingTraits::Partner_labels_traits::Label, 
	     SBL::Modules::T_Union_of_balls_boundary_3_module<SpaceFillingModelPackingTraits> >
      boundary_modules;
    for(typename SpaceFillingModelPackingTraits::Molecular_structure_classifier::Partner_labels_forest::Labels_iterator
	  it =  this->m_structure_classifier_module->get_classifier().get_partners_forest().labels_begin();
	it != this->m_structure_classifier_module->get_classifier().get_partners_forest().labels_end(); it++)
	  {
	    if(Base::verbose())
	      Base::log() << "-- building boundary of " << SpaceFillingModelPackingTraits::Partner_labels_traits::to_string(*it) << "..." << std::endl;
	    std::vector<typename SpaceFillingModelPackingTraits::Alpha_complex::Vertex_handle> vertices_A;
	    this->m_structure_classifier_module->get_classifier().get_particles(*it, std::back_inserter(vertices_A));

	    SBL::Modules::T_Alpha_complex_of_molecular_model_module<SpaceFillingModelPackingTraits>&
	      alpha_complex_partner_module = 
	      alpha_complex_partner_modules.insert(std::make_pair(*it, SBL::Modules::T_Alpha_complex_of_molecular_model_module<SpaceFillingModelPackingTraits>(*this->m_alpha_complex_module))).first->second;

	    alpha_complex_partner_module.run(boost::make_indirect_iterator(vertices_A.begin()),
					     boost::make_indirect_iterator(vertices_A.end()),
					     this->m_partner_labels_module->get_classifier(),
					     this->m_file_loader_module->get_file_loader().get_radius_of_water_probe());
	    
	    boundary_modules.insert(std::make_pair(*it, SBL::Modules::T_Union_of_balls_boundary_3_module<SpaceFillingModelPackingTraits>(*this->m_boundary_module))).first->second.
	      run(alpha_complex_partner_module.get_alpha_complex());
	  }
    Base::step_end();

    Base::step_begin("Building the shelling of binding patches of all interfaces");
    std::vector<SBL::Modules::T_Union_of_balls_boundary_patch_shelling_3_module<SpaceFillingModelPackingTraits> >
      patch_sheller_modules;
    for(typename SpaceFillingModelPackingTraits::Molecular_structure_classifier::Partner_labels_forest::Labels_iterator
	  it =  this->m_structure_classifier_module->get_classifier().get_partners_forest().labels_begin();
	it != this->m_structure_classifier_module->get_classifier().get_partners_forest().labels_end(); it++)
      for(typename SpaceFillingModelPackingTraits::Molecular_structure_classifier::Partner_labels_forest::Labels_iterator
	    jt = it; jt != this->m_structure_classifier_module->get_classifier().get_partners_forest().labels_end(); jt++)
	if(it != jt)
	  {
	    if(Base::verbose())
	      Base::log() << "-- building shelling patches of "
			  << SpaceFillingModelPackingTraits::Partner_labels_traits::to_string(*it) << " and " 
			  << SpaceFillingModelPackingTraits::Partner_labels_traits::to_string(*jt) << " ..." << std::endl;
	    patch_sheller_modules.push_back(SBL::Modules::T_Union_of_balls_boundary_patch_shelling_3_module<SpaceFillingModelPackingTraits>(*this->m_patch_sheller_module));
	    patch_sheller_modules.back().run(boundary_modules[*it].get_boundary(), 
					     typename SpaceFillingModelPackingTraits::Is_in_patch
					     (&this->m_structure_classifier_module->get_classifier(), *it, *jt));
	    patch_sheller_modules.push_back(SBL::Modules::T_Union_of_balls_boundary_patch_shelling_3_module<SpaceFillingModelPackingTraits>(*this->m_patch_sheller_module));
	    patch_sheller_modules.back().run(boundary_modules[*jt].get_boundary(), 
					     typename SpaceFillingModelPackingTraits::Is_in_patch
					     (&this->m_structure_classifier_module->get_classifier(), *jt, *it));
	  }
    Base::step_end();

    // if(Base::verbose())
    //   Base::log() << "Reporting the shelling forests..." << std::endl;
    // this->m_patch_sheller_A_module->template report<boost::archive::xml_oarchive>(Base::get_output_prefix() + "_partner_A_");
    // this->m_patch_sheller_B_module->template report<boost::archive::xml_oarchive>(Base::get_output_prefix() + "_partner_B_");

    if(Base::verbose())
      Base::log() << "Doing the statistics..." << std::endl;
    Base::statistics();
}

#endif
