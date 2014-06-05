#ifndef _SPACE_FILLING_MODEL_SHELLING_DIAGRAM_SURFACE_ENCODING_MANAGER_HPP_
#define _SPACE_FILLING_MODEL_SHELLING_DIAGRAM_SURFACE_ENCODING_MANAGER_HPP_

/**
   \file Space_filling_model_shelling_diagram_surface_encoding_manager.hpp

   \brief Manager for running the construction of the atom shelling trees of the binding patches of two partners forming a complex.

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
template <class SpaceFillingModelShellingDiagramSurfaceEncodingTraits> 
class T_Space_filling_model_shelling_diagram_surface_encoding_manager;


/**
   \addPackageComponent{Space_filling_model_shelling_diagram_surface_encoding, T_Space_filling_model_shelling_diagram_surface_encoding_manager,
   Manager for running the construction of the atom shelling trees of the binding patches of two input partners,

    \details The class is designed such that all the defined
   operations are independent from the particle model (atom or
   pseudo-atom)\, allowing to construct the binding patches of two
   partners in a molecular structure made of atoms or pseudo-atoms.

   \tparam SpaceFillingModelShellingDiagramSurfaceEncodingTraits
   Traits class defining the main data structures and algorithms used
   in the application (see
   T_Space_filling_model_shelling_diagram_surface_encoding_traits).
   } 
*/
template <class SpaceFillingModelShellingDiagramSurfaceEncodingTraits>
class T_Space_filling_model_shelling_diagram_surface_encoding_manager : public SBL::Modules::Application_manager_base
{

  //Types

public:

  typedef T_Space_filling_model_shelling_diagram_surface_encoding_manager<SpaceFillingModelShellingDiagramSurfaceEncodingTraits> Self;

  typedef SBL::Modules::Application_manager_base                                Base;

  //! \name Attributes
  //! @{

private:

  SBL::Modules::T_Partner_labels_traits_module<SpaceFillingModelShellingDiagramSurfaceEncodingTraits>*                    m_partner_labels_module;

  SBL::Modules::T_File_loader_module<SpaceFillingModelShellingDiagramSurfaceEncodingTraits>*                              m_file_loader_module;

  SBL::Modules::T_Alpha_complex_of_molecular_model_module<SpaceFillingModelShellingDiagramSurfaceEncodingTraits>*         m_alpha_complex_module;

  SBL::Modules::T_Molecular_structure_classifier_module<SpaceFillingModelShellingDiagramSurfaceEncodingTraits>*           m_structure_classifier_module;

  SBL::Modules::T_Union_of_balls_boundary_3_module<SpaceFillingModelShellingDiagramSurfaceEncodingTraits>*                m_boundary_module;

  SBL::Modules::T_Union_of_balls_boundary_patch_shelling_3_module<SpaceFillingModelShellingDiagramSurfaceEncodingTraits>* m_patch_sheller_module;
    
public:
  
  //! Construct the manager by initializing the name of the application, and the specific helper to use.
  inline T_Space_filling_model_shelling_diagram_surface_encoding_manager(const std::string& application_name, const std::string& specific_help);

public:

  //! Destruct the labels' hierarchy, the alpha-complex, the classifiers, the itnerface builder, and the bsa builder..
  inline ~T_Space_filling_model_shelling_diagram_surface_encoding_manager(void);

  inline void run_application(void); 
  
};//end class T_Space_filling_model_shelling_diagram_surface_encoding_manager
  
//Implementation
  
template <class SpaceFillingModelShellingDiagramSurfaceEncodingTraits>
T_Space_filling_model_shelling_diagram_surface_encoding_manager<SpaceFillingModelShellingDiagramSurfaceEncodingTraits>::
T_Space_filling_model_shelling_diagram_surface_encoding_manager(const std::string& application_name, const std::string& specific_help)
  : Base(application_name),
    m_partner_labels_module(new SBL::Modules::T_Partner_labels_traits_module<SpaceFillingModelShellingDiagramSurfaceEncodingTraits>()),
    m_file_loader_module(new SBL::Modules::T_File_loader_module<SpaceFillingModelShellingDiagramSurfaceEncodingTraits>()),
    m_alpha_complex_module(new SBL::Modules::T_Alpha_complex_of_molecular_model_module<SpaceFillingModelShellingDiagramSurfaceEncodingTraits>()),
    m_structure_classifier_module(new SBL::Modules::T_Molecular_structure_classifier_module<SpaceFillingModelShellingDiagramSurfaceEncodingTraits>()),
  m_boundary_module(new SBL::Modules::T_Union_of_balls_boundary_3_module<SpaceFillingModelShellingDiagramSurfaceEncodingTraits>()),
  m_patch_sheller_module(new SBL::Modules::T_Union_of_balls_boundary_patch_shelling_3_module<SpaceFillingModelShellingDiagramSurfaceEncodingTraits>())
{
  Base::add_module(this->m_partner_labels_module);
  Base::add_module(this->m_file_loader_module);
  Base::add_module(this->m_alpha_complex_module);
  Base::add_module(this->m_structure_classifier_module);
  Base::add_module(this->m_boundary_module);
  Base::add_module(this->m_patch_sheller_module);
}
  
template <class SpaceFillingModelShellingDiagramSurfaceEncodingTraits>
T_Space_filling_model_shelling_diagram_surface_encoding_manager<SpaceFillingModelShellingDiagramSurfaceEncodingTraits>::
~T_Space_filling_model_shelling_diagram_surface_encoding_manager(void)
{
  delete this->m_partner_labels_module;
  delete this->m_file_loader_module;
  delete this->m_alpha_complex_module;
  delete this->m_structure_classifier_module;
  delete this->m_boundary_module;
  delete this->m_patch_sheller_module;
}

template <class SpaceFillingModelShellingDiagramSurfaceEncodingTraits>
void T_Space_filling_model_shelling_diagram_surface_encoding_manager<SpaceFillingModelShellingDiagramSurfaceEncodingTraits>::run_application(void)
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

    Base::step_begin("Building the boundaries of all labels");

    std::map<typename SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Partner_labels_traits::Label, 
	     SBL::Modules::T_Alpha_complex_of_molecular_model_module<SpaceFillingModelShellingDiagramSurfaceEncodingTraits> >
      alpha_complex_partner_modules;
    std::map<typename SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Partner_labels_traits::Label, 
	     SBL::Modules::T_Union_of_balls_boundary_3_module<SpaceFillingModelShellingDiagramSurfaceEncodingTraits> >
      boundary_modules;
    for(typename SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Molecular_structure_classifier::Partner_labels_forest::Labels_iterator
	  it =  this->m_structure_classifier_module->get_classifier().get_partners_forest().labels_begin();
	it != this->m_structure_classifier_module->get_classifier().get_partners_forest().labels_end(); it++)
	  {
	    if(Base::verbose())
	      Base::log() << "-- building boundary of " << SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Partner_labels_traits::to_string(*it) << "..." << std::endl;
	    std::vector<typename SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Alpha_complex::Vertex_handle> vertices_A;
	    this->m_structure_classifier_module->get_classifier().get_particles(*it, std::back_inserter(vertices_A));

	    SBL::Modules::T_Alpha_complex_of_molecular_model_module<SpaceFillingModelShellingDiagramSurfaceEncodingTraits>&
	      alpha_complex_partner_module = 
	      alpha_complex_partner_modules.insert(std::make_pair(*it, SBL::Modules::T_Alpha_complex_of_molecular_model_module<SpaceFillingModelShellingDiagramSurfaceEncodingTraits>(*this->m_alpha_complex_module))).first->second;

	    alpha_complex_partner_module.run(boost::make_indirect_iterator(vertices_A.begin()),
					     boost::make_indirect_iterator(vertices_A.end()),
					     this->m_partner_labels_module->get_classifier(),
					     this->m_file_loader_module->get_file_loader().get_radius_of_water_probe());
	    
	    boundary_modules.insert(std::make_pair(*it, SBL::Modules::T_Union_of_balls_boundary_3_module<SpaceFillingModelShellingDiagramSurfaceEncodingTraits>(*this->m_boundary_module))).first->second.
	      run(alpha_complex_partner_module.get_alpha_complex());
	  }
    Base::step_end();

    Base::step_begin("Building the shelling of binding patches of all interfaces");
    std::vector<SBL::Modules::T_Union_of_balls_boundary_patch_shelling_3_module<SpaceFillingModelShellingDiagramSurfaceEncodingTraits> >
      patch_sheller_modules;
    for(typename SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Molecular_structure_classifier::Partner_labels_forest::Labels_iterator
	  it =  this->m_structure_classifier_module->get_classifier().get_partners_forest().labels_begin();
	it != this->m_structure_classifier_module->get_classifier().get_partners_forest().labels_end(); it++)
      for(typename SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Molecular_structure_classifier::Partner_labels_forest::Labels_iterator
	    jt = it; jt != this->m_structure_classifier_module->get_classifier().get_partners_forest().labels_end(); jt++)
	if(it != jt)
	  {
	    if(Base::verbose())
	      Base::log() << "-- building shelling patches of "
			  << SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Partner_labels_traits::to_string(*it) << " and " 
			  << SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Partner_labels_traits::to_string(*jt) << " ..." << std::endl;
	    patch_sheller_modules.push_back(SBL::Modules::T_Union_of_balls_boundary_patch_shelling_3_module<SpaceFillingModelShellingDiagramSurfaceEncodingTraits>(*this->m_patch_sheller_module));
	    patch_sheller_modules.back().run(boundary_modules[*it].get_boundary(), 
					     typename SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Is_in_patch
					     (&this->m_structure_classifier_module->get_classifier(), *it, *jt));
	    patch_sheller_modules.push_back(SBL::Modules::T_Union_of_balls_boundary_patch_shelling_3_module<SpaceFillingModelShellingDiagramSurfaceEncodingTraits>(*this->m_patch_sheller_module));
	    patch_sheller_modules.back().run(boundary_modules[*jt].get_boundary(), 
					     typename SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Is_in_patch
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


  // //! Write in a VMD visualization state file the info for visualizing the partners.
  // inline void write_VMD_partners(std::ostream& out);
  
  // //! Write in a VMD visualization state file the info for visualizing the input atom shelling forest.
  // inline void write_VMD_atom_shelling_tree(const std::string& file_name,
  // 					   typename SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Atom_shelling_forest& atom_shelling,
  // 					   typename SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Alpha_complex&  alpha_complex,
  // 					   typename SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Particle_traits::Partner_labels_traits::Label label,
  // 					   std::ostream& out);

  // //! Write in a Pymol script file the info for visualizing the partners.
  // inline void write_pymol_partners(std::ostream& out);

  // //! Write in a Pymol script file the info for visualizing the input atom shelling forest.
  // inline void write_pymol_atom_shelling_tree(typename SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Atom_shelling_forest& atom_shelling,
  // 					     typename SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Alpha_complex&  alpha_complex,
  // 					     typename SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Particle_traits::Partner_labels_traits::Label label,
  // 					     std::ostream& out);
  // //! \endcond
  
// template <class SpaceFillingModelShellingDiagramSurfaceEncodingTraits>
// void T_Space_filling_model_shelling_diagram_surface_encoding_manager<SpaceFillingModelShellingDiagramSurfaceEncodingTraits>::
// write_VMD_partners
// (std::ostream& out)
// { 
//   std::string file_name = this->m_file_loader.get_input_file_name();
//   int i = file_name.find_last_of('/');
//   if(i == std::string::npos) i = 0;
//   else i+=1;
//   int j = file_name.find_last_of('.');
//   if(j == std::string::npos)  j = file_name.size();
//   std::string sub_file_name = file_name.substr(i, j - i);

//   SpaceFillingModelShellingDiagramSurfaceEncodingTraits::VMD_writer::print_new_molecule_from_pdb(this->m_file_loader.get_input_file_name(), out);
//   SpaceFillingModelShellingDiagramSurfaceEncodingTraits::VMD_writer::print_name_of_molecule(sub_file_name + ": Complex + Interfacial water", out);
//   SpaceFillingModelShellingDiagramSurfaceEncodingTraits::VMD_writer::print_new_cartoon_representation(out);
//   SpaceFillingModelShellingDiagramSurfaceEncodingTraits::VMD_writer::print_representation_color("blue", out);
//   SpaceFillingModelShellingDiagramSurfaceEncodingTraits::VMD_writer::print_chains_selection(this->m_partners[0], this->m_file_loader.is_loaded_hydrogen(), out);
//   SpaceFillingModelShellingDiagramSurfaceEncodingTraits::VMD_writer::add_new_representation(out);

//   SpaceFillingModelShellingDiagramSurfaceEncodingTraits::VMD_writer::print_new_cartoon_representation(out);
//   SpaceFillingModelShellingDiagramSurfaceEncodingTraits::VMD_writer::print_representation_color("red", out);
//   SpaceFillingModelShellingDiagramSurfaceEncodingTraits::VMD_writer::print_chains_selection(this->m_partners[1], this->m_file_loader.is_loaded_hydrogen(), out);
//   SpaceFillingModelShellingDiagramSurfaceEncodingTraits::VMD_writer::add_new_representation(out);



//   std::list<typename SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Structure_classifier::Particle_handle> particles;
//   this->m_structure_classifier->get_particles_at_interface(SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Particle_traits::Mediator_labels_traits::W_LABEL, 
// 							   SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Particle_traits::Partner_labels_traits::A_LABEL, 
// 							   SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Particle_traits::Partner_labels_traits::B_LABEL,
// 							   std::back_inserter(particles));
//   if(!particles.empty())
//     { 
//       SpaceFillingModelShellingDiagramSurfaceEncodingTraits::VMD_writer::print_new_VDW_representation(out);
//       SpaceFillingModelShellingDiagramSurfaceEncodingTraits::VMD_writer::print_representation_color("gray", out);
//       SpaceFillingModelShellingDiagramSurfaceEncodingTraits::VMD_writer::print_atom_selection(particles.begin(), particles.end(), out);
//       SpaceFillingModelShellingDiagramSurfaceEncodingTraits::VMD_writer::add_new_representation(out);
//     }

//   std::list<typename SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Structure_classifier::Particle_handle> alpha_complex_particles;
//   for(typename SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Alpha_complex::Finite_vertices_iterator 
// 	it = this->m_alpha_complex->finite_vertices_begin(); it != this->m_alpha_complex->finite_vertices_end(); it++)
//     alpha_complex_particles.push_back(it);
//   SpaceFillingModelShellingDiagramSurfaceEncodingTraits::VMD_writer::print_new_radii_of_atoms(alpha_complex_particles.begin(),
// 						       alpha_complex_particles.end(),
// 						       this->m_file_loader.get_radius_of_water_probe(), out);
// }

// template <class SpaceFillingModelShellingDiagramSurfaceEncodingTraits>
// void T_Space_filling_model_shelling_diagram_surface_encoding_manager<SpaceFillingModelShellingDiagramSurfaceEncodingTraits>::
// write_VMD_atom_shelling_tree
// (const std::string& file_name,
//  typename SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Atom_shelling_forest& atom_shelling,
//  typename SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Alpha_complex&  alpha_complex,
//  typename SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Particle_traits::Partner_labels_traits::Label label,
//  std::ostream& out)
// { 
//   int i = this->m_file_loader.get_input_file_name().find_last_of('/');
//   if(i == std::string::npos) i = 0;
//   else i+=1;
//   int j = this->m_file_loader.get_input_file_name().find_last_of('.');
//   if(j == std::string::npos)  j = this->m_file_loader.get_input_file_name().size();
//   std::string sub_file_name = this->m_file_loader.get_input_file_name().substr(i, j - i);
//   std::string mol_name = sub_file_name + ": Binding Patches " + SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Particle_traits::Partner_labels_traits::to_string(label);

//   SpaceFillingModelShellingDiagramSurfaceEncodingTraits::VMD_writer::print_new_molecule_from_pdb(file_name, out);
//   SpaceFillingModelShellingDiagramSurfaceEncodingTraits::VMD_writer::print_name_of_molecule(mol_name, out);

//   std::list<typename SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Structure_classifier::Particle_handle> all_particles;
//   for(typename SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Atom_shelling_forest::Shells_iterator 
// 	it = atom_shelling.shells_begin(); it != atom_shelling.shells_end(); it++)
//     {
//       typename SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Atom_shelling_forest::Shell s = *it;
//       std::list<typename SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Structure_classifier::Particle_handle> particles;
//       for(typename SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Atom_shelling_forest::Cells_of_shell_iterator
//        	    jt = atom_shelling.cells_begin(s); jt != atom_shelling.cells_end(s); jt++)
// 	{
// 	  particles.push_back(jt->particle);
// 	  all_particles.push_back(jt->particle);
// 	}

//       SpaceFillingModelShellingDiagramSurfaceEncodingTraits::VMD_writer::print_new_VDW_representation(out);
//       SpaceFillingModelShellingDiagramSurfaceEncodingTraits::VMD_writer::print_representation_color(atom_shelling.get_color_of_shell(s), out);
//       SpaceFillingModelShellingDiagramSurfaceEncodingTraits::VMD_writer::print_atom_selection(particles.begin(), particles.end(), out);
//       SpaceFillingModelShellingDiagramSurfaceEncodingTraits::VMD_writer::add_new_representation(out);
//     }
  
//   SpaceFillingModelShellingDiagramSurfaceEncodingTraits::VMD_writer::print_new_radii_of_atoms(all_particles.begin(),
// 						       all_particles.end(),
// 						       this->m_file_loader.get_radius_of_water_probe(), out);
// }

// template <class SpaceFillingModelShellingDiagramSurfaceEncodingTraits>
// void T_Space_filling_model_shelling_diagram_surface_encoding_manager<SpaceFillingModelShellingDiagramSurfaceEncodingTraits>::
// write_pymol_partners(std::ostream& out)
// { 
//   std::string file_name = this->m_file_loader.get_input_file_name();
//   int i = file_name.find_last_of('/');
//   if(i == std::string::npos) i = 0;
//   else i+=1;
//   int j = file_name.find_last_of('.');
//   if(j == std::string::npos)  j = file_name.size();
//   std::string sub_file_name = file_name.substr(i, j - i);

//   SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Pymol_writer::print_new_molecule_from_pdb(this->m_file_loader.get_input_file_name(), out);


//   SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Pymol_writer::print_chains_selection("partnerA", this->m_partners[0], this->m_file_loader.is_loaded_hydrogen(), out);
//   SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Pymol_writer::print_representation_color("partnerA", "blue", out);
//   SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Pymol_writer::print_new_cartoon_representation("partnerA", out);

//   SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Pymol_writer::print_chains_selection("partnerB", this->m_partners[1], this->m_file_loader.is_loaded_hydrogen(), out);
//   SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Pymol_writer::print_representation_color("partnerB", "red", out);
//   SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Pymol_writer::print_new_cartoon_representation("partnerB", out);


//   std::list<typename SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Structure_classifier::Particle_handle> particles;
//   this->m_structure_classifier->get_particles_at_interface(SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Particle_traits::Mediator_labels_traits::W_LABEL, 
// 							   SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Particle_traits::Partner_labels_traits::A_LABEL, 
// 							   SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Particle_traits::Partner_labels_traits::B_LABEL,
// 							   std::back_inserter(particles));
//   if(!particles.empty())
//     { 
//       SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Pymol_writer::print_atom_selection("InterfacialWater", particles.begin(), particles.end(), out);
//       SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Pymol_writer::print_representation_color("InterfacialWater", "gray", out);
//       SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Pymol_writer::print_new_VDW_representation("InterfacialWater", out);
//     }
// }

// template <class SpaceFillingModelShellingDiagramSurfaceEncodingTraits>
// void T_Space_filling_model_shelling_diagram_surface_encoding_manager<SpaceFillingModelShellingDiagramSurfaceEncodingTraits>::
// write_pymol_atom_shelling_tree(typename SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Atom_shelling_forest& atom_shelling,
// 			       typename SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Alpha_complex&  alpha_complex,
// 			       typename SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Particle_traits::Partner_labels_traits::Label label,
// 			       std::ostream& out)
// { 
//   unsigned index = 0;
//   std::list<typename SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Structure_classifier::Particle_handle> all_particles;
//   for(typename SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Atom_shelling_forest::Shells_iterator 
//   	it = atom_shelling.shells_begin(); it != atom_shelling.shells_end(); it++, index++)
//     {
//       typename SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Atom_shelling_forest::Shell s = *it;
//       std::list<typename SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Structure_classifier::Particle_handle> particles;
//       for(typename SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Atom_shelling_forest::Cells_of_shell_iterator
//        	    jt = atom_shelling.cells_begin(s); jt != atom_shelling.cells_end(s); jt++)
//   	{
//   	  particles.push_back(jt->particle);
//   	  all_particles.push_back(jt->particle);
//   	}

//       std::ostringstream oss;
//       oss << "Shell" << SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Particle_traits::Partner_labels_traits::to_string(label) << index;
//       SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Pymol_writer::print_atom_selection(oss.str(), particles.begin(), particles.end(), out);
//       SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Pymol_writer::print_new_VDW_representation(oss.str(), out);
//       SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Pymol_writer::print_representation_color(oss.str(), atom_shelling.get_color_of_shell(s), out);
//     }
// }
// //! \endcond


#endif
