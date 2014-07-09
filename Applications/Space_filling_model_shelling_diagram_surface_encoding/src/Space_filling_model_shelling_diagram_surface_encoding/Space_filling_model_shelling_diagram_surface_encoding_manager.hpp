#ifndef _SPACE_FILLING_MODEL_SHELLING_DIAGRAM_SURFACE_ENCODING_MANAGER_HPP_
#define _SPACE_FILLING_MODEL_SHELLING_DIAGRAM_SURFACE_ENCODING_MANAGER_HPP_

/**
   \file Space_filling_model_shelling_diagram_surface_encoding_manager.hpp

   \brief Manager for running the construction of the atom shelling trees of the binding patches of two partners forming a complex.

   \author Tom Dreyfus

*/


#define VERSION "0.1047-3.6-Ic-107"

#ifndef _SBL_MODULES_MODULE_AUTOMATON_HPP_
#include <SBL/Modules/Module_automaton.hpp>
#endif
//Modules

#ifndef _SBL_MODULES_ALPHA_COMPLEX_OF_MOLECULAR_MODEL_MODULE_HPP_
#include <SBL/Modules/Alpha_complex_of_molecular_model_module.hpp>
#endif

#ifndef _SBL_MODULES_MOLECULAR_STRUCTURE_CLASSIFIER_MODULE_HPP_
#include <SBL/Modules/Molecular_structure_classifier_module.hpp>
#endif

#ifndef _SBL_MODULES_UNION_OF_BALLS_BOUNDARY_3_MODULE_HPP_
#include <SBL/Modules/Union_of_balls_boundary_3_module.hpp>
#endif

#ifndef _SBL_MODULES_UNION_OF_BALLS_BOUNDARY_PATCH_SHELLING_3_MODULE_HPP_
#include <SBL/Modules/Union_of_balls_boundary_patch_shelling_3_module.hpp>
#endif


//List of classes
template <class Traits> 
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
template <class Traits>
class T_Space_filling_model_shelling_diagram_surface_encoding_manager : public SBL::Modules::Module_automaton
{
public:

  //All managers should inherit from this base.
  typedef typename SBL::Modules::Module_automaton Base;

  typedef SBL::Modules::T_Alpha_complex_of_molecular_model_module<Traits>         Alpha_complex_module;

  typedef SBL::Modules::T_Molecular_structure_classifier_module<Traits>           Structure_classifier_module;

  typedef SBL::Modules::T_Union_of_balls_boundary_3_module<Traits>                Boundary_module;

  typedef SBL::Modules::T_Union_of_balls_boundary_patch_shelling_3_module<Traits> Shelling_module;
  
public:

  static void load_particles(SBL::Modules::Loader_base& loader, SBL::Modules::Module_base& module)
  {
    std::copy(((typename Traits::File_loader&)loader).get_data().get_model(((typename Traits::File_loader&)loader).get_model_number()).atoms_begin(),
	      ((typename Traits::File_loader&)loader).get_data().get_model(((typename Traits::File_loader&)loader).get_model_number()).atoms_end(),
	      std::back_inserter(((Alpha_complex_module&)module).get_particles()));  
  }
  static void load_radius(SBL::Modules::Loader_base& loader, SBL::Modules::Module_base& module)
  {
    ((Alpha_complex_module&)module).get_triangulation().set_added_radius(((typename Traits::File_loader&)loader).get_radius_of_water_probe());
  }

  static void load_model(SBL::Modules::Module_base& module_in, SBL::Modules::Module_base& module_out)
  {
    ((Structure_classifier_module&)module_out).get_molecular_model() = &((Alpha_complex_module&)module_in).get_alpha_complex();
  }

  static void load_label_classifiers(SBL::Modules::Loader_base& loader, SBL::Modules::Module_base& module)
  {
    ((Structure_classifier_module&)module).get_partner_classifier() = &((typename Traits::Labels_loader&)loader).get_partner_classifier();
    ((Structure_classifier_module&)module).get_mediator_classifier() = &((typename Traits::Labels_loader&)loader).get_mediator_classifier();
    ((Structure_classifier_module&)module).get_extra_classifier() = &((typename Traits::Labels_loader&)loader).get_extra_classifier();
  }

  static void set_acomplex_of_boundary(SBL::Modules::Module_base& module_in, SBL::Modules::Module_base& module_out)
  {
    ((Boundary_module&)module_out).get_alpha_complex() = &((Alpha_complex_module&)module_in).get_alpha_complex();
  }

  static void set_boundary_of_shelling(SBL::Modules::Module_base& module_in, SBL::Modules::Module_base& module_out)
  {
    ((Shelling_module&)module_out).get_boundary() = &((Boundary_module&)module_in).get_boundary();
  }

  struct Get_particles_of_partner
  {
    Structure_classifier_module& m_sclassifier;
    typename Traits::Molecular_structure_classifier::Partner_labels_forest::Root_labels_iterator m_label;
    bool m_is_initialized;
    inline Get_particles_of_partner(typename SBL::Modules::Module_base& sclassifier)
      : m_sclassifier((Structure_classifier_module&)sclassifier),
	m_is_initialized(false),
	m_label()
    {
    }

    inline bool operator()(SBL::Modules::Module_base&)const
    {
      return this->m_label != this->m_sclassifier.get_classifier().get_partners_forest().root_labels_end();
    }

    inline std::string operator()(void)const
    {
      return Traits::Partner_labels_traits::to_string(*this->m_label);
    }

    inline void operator()(SBL::Modules::Module_base& module_in, SBL::Modules::Module_base& module_out)
    {
      if(!this->m_is_initialized)
	{
	  this->m_label = this->m_sclassifier.get_classifier().get_partners_forest().root_labels_begin();
	  this->m_is_initialized = true;
	}
      else
	this->m_label++;

      if(this->m_label == this->m_sclassifier.get_classifier().get_partners_forest().root_labels_end())
	{
	  this->m_is_initialized = false;
	  return;
	}
      
      ((Alpha_complex_module&)module_out).get_triangulation().set_added_radius(this->m_sclassifier.get_classifier().get_model_classifier().get_geometric_model().get_added_radius());

      std::list<typename Traits::Molecular_structure_classifier::Particle_handle> particles;
      this->m_sclassifier.get_classifier().get_particles(*this->m_label, std::back_inserter(particles));
      for(typename std::list<typename Traits::Molecular_structure_classifier::Particle_handle>::iterator it = particles.begin(); it != particles.end(); it++)
	{
	  typename Traits::Alpha_complex::Vertex_handle v = ((Alpha_complex_module&)module_out).get_triangulation().insert(**it);
	  v->set_partner_label((*it)->get_partner_label());
	}

    }
  
  };//end struct Get_particles_of_partner


  struct Get_is_in_patch
  {
    Structure_classifier_module& m_sclassifier;
    Alpha_complex_module& m_acomplex;
    typename Traits::Partner_labels_traits::Label m_label_1;
    typename Traits::Molecular_structure_classifier::Partner_labels_forest::Root_labels_iterator m_label_2;
    bool m_is_initialized;
    inline Get_is_in_patch(typename SBL::Modules::Module_base& sclassifier, typename SBL::Modules::Module_base& acomplex)
      : m_sclassifier((Structure_classifier_module&)sclassifier),
	m_acomplex((Alpha_complex_module&)acomplex),
	m_is_initialized(false),
	m_label_1(),
	m_label_2()
    {
    }

    inline bool operator()(SBL::Modules::Module_base&)const
    {
      return this->m_label_2 != this->m_sclassifier.get_classifier().get_partners_forest().root_labels_end();
    }

    inline std::string operator()(void)const
    {
      return 
	Traits::Partner_labels_traits::to_string(this->m_label_1) + Traits::Partner_labels_traits::to_string(*this->m_label_2)
	+ " (partner " + Traits::Partner_labels_traits::to_string(this->m_label_1) + ")";
    }
    
    inline void operator()(SBL::Modules::Module_base& module_in, SBL::Modules::Module_base& module_out)
    {
      if(!this->m_is_initialized)
	{
	  this->m_label_1 = this->m_acomplex.get_alpha_complex().finite_vertices_begin()->get_partner_label();
	  while(Traits::Partner_labels_traits::get_parent_of(this->m_label_1) != this->m_label_1)
	    this->m_label_1 = Traits::Partner_labels_traits::get_parent_of(this->m_label_1);

	  this->m_label_2 = this->m_sclassifier.get_classifier().get_partners_forest().root_labels_begin();
	  if(*this->m_label_2 == this->m_label_1)
	    this->m_label_2++;

	  this->m_is_initialized = true;
	}
      else
	{
	  if(this->m_label_2 != this->m_sclassifier.get_classifier().get_partners_forest().root_labels_end())
	    this->m_label_2++;
	  if(this->m_label_2 != this->m_sclassifier.get_classifier().get_partners_forest().root_labels_end() &&
	     *this->m_label_2 == this->m_label_1)
	    this->m_label_2++;
	}

      if(this->m_label_2 == this->m_sclassifier.get_classifier().get_partners_forest().root_labels_end())
	{
	  this->m_is_initialized = false;
	  return;
	}

      ((Shelling_module&)module_out).get_is_in_patch() = new typename Traits::Is_in_patch(&this->m_sclassifier.get_classifier(), 
											  this->m_label_1, *this->m_label_2);

    }
    
  };//end Get_is_in_patch
  
  //Initializes the manager by adding the file loader and the  module
  inline T_Space_filling_model_shelling_diagram_surface_encoding_manager(const std::string& application_name, const std::string& helper): 
    Base(application_name)
  {
    Base::add_helper(helper);
  }

  inline void init(void)
  {
    typename Base::Vertex pdb_loader = Base::register_loader<typename Traits::File_loader>();
    Base::set_step_name(pdb_loader, "PDB File Loader");
    typename Base::Vertex labels_loader = Base::register_loader<typename Traits::Labels_loader>();
    Base::set_step_name(labels_loader, "Labels Loader");

    typename Base::Vertex acomplex = Base::register_module<Alpha_complex_module>();
    Base::set_step_name(acomplex, "Alpha Complex");
    typename Base::Edge e = Base::join_loader_to_module(pdb_loader, acomplex, &load_particles);
    Base::set_edge_name(e, "particles");
    e = Base::join_loader_to_module(pdb_loader, acomplex, &load_radius);
    Base::set_edge_name(e, "water probe radius");

    typename Base::Vertex sclassifier = Base::register_module<Structure_classifier_module>();
    Base::set_step_name(sclassifier, "Structure Classifier");
    e = Base::join_loader_to_module(labels_loader, sclassifier, &load_label_classifiers);
    Base::set_edge_name(e, "labels classifier");
    e = Base::join_modules(acomplex, sclassifier, &load_model);
    Base::set_edge_name(e, "molecular model");

    typename Base::Vertex acomplexp = Base::copy_module(acomplex);
    Base::set_step_name(acomplexp, "Alpha Complex of Partner");

    typename Base::Vertex boundaryp = Base::register_module<Boundary_module>();
    Base::set_step_name(boundaryp, "Boundary of Partner");
    e = Base::join_modules(acomplexp, boundaryp, &set_acomplex_of_boundary);
    Base::set_edge_name(e, "alpha-complex of partner");

    typename Base::Vertex shellingp = Base::register_module<Shelling_module>();
    Base::set_step_name(shellingp, "Shelling of Patch at Interface ");
    e = Base::join_modules(boundaryp, shellingp, &set_boundary_of_shelling);
    Base::set_edge_name(e, "boundary of partner");

    Base::set_end_module(shellingp);

    //order of loops is important, it has an incidence is the order of execution in the code...
    Base::make_loop_edge(sclassifier, acomplexp, boundaryp, Get_particles_of_partner(Base::get_module(sclassifier)),
			 "root partners");
    Base::make_loop_edge(boundaryp, shellingp, shellingp, Get_is_in_patch(Base::get_module(sclassifier), Base::get_module(acomplexp)),
			 "interfaces");

  }

};//end struct Manager

//TODO INCORPORATE VISU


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
