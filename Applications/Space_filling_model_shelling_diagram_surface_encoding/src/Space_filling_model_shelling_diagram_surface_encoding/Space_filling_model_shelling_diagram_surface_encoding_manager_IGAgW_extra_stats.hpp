#ifndef _SPACE_FILLING_MODEL_SHELLING_DIAGRAM_SURFACE_ENCODING_MANAGER_IGAGW_EXTRA_STATS_HPP_
#define _SPACE_FILLING_MODEL_SHELLING_DIAGRAM_SURFACE_ENCODING_MANAGER_IGAGW_EXTRA_STATS_HPP_

/**
   \file Space_filling_model_shelling_diagram_surface_encoding_manager_IGAgW_extra_stats.hpp

   \brief Manager for running the construction of the atom shelling trees of the binding patches of two partners forming a complex.

   \author Tom Dreyfus

*/


#define VERSION "0.1047-3.6-Ic-107"


#ifndef _SPACE_FILLING_MODEL_SHELLING_DIAGRAM_SURFACE_ENCODING_TRAITS_IGAGW_EXTRA_STATS_HPP_
#include "Space_filling_model_shelling_diagram_surface_encoding_traits_IGAgW_extra_stats.hpp"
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

#ifdef _SBL_GT_SPHERICAL_KERNEL_EXTENSION_3_HPP_
#include <SBL/GT/Spherical_kernel_extension_3.hpp>
#endif

//List of classes
template <class Traits> 
class T_Space_filling_model_shelling_diagram_surface_encoding_manager_IGAgW;


/**
   \addPackageComponent{Space_filling_model_shelling_diagram_surface_encoding, T_Space_filling_model_shelling_diagram_surface_encoding_manager_IGAgW,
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
class T_Space_filling_model_shelling_diagram_surface_encoding_manager_IGAgW : public SBL::Modules::Module_manager_base
{
public:

  //All managers should inherit from this base.
  typedef typename SBL::Modules::Module_manager_base Base;

  typedef SBL::Modules::T_Partner_sheller_module_IGAgW<T_Partner_sheller_input<Traits>, Traits> Partner_sheller_module;

  typedef SBL::Modules::T_Module_multiple_base<T_Partner_sheller_input<Traits>, Partner_sheller_module> Partner_sheller_modules;

  typedef typename Partner_sheller_module::Sheller_module Sheller_module;

  typedef typename Sheller_module::Ball_shelling_forest   Ball_shelling_forest;

  
private:

  typename Traits::File_loader                       file_loader;
  typename Traits::Labels_loader                     labels_loader;

  SBL::Modules::T_Alpha_complex_of_molecular_model_module<T_Alpha_complex_input<Traits>, Traits>       alpha_complex_module;
  SBL::Modules::T_Molecular_structure_classifier_module<T_Structure_classifier_input<Traits>, Traits>  structure_classifier_module;
  //warning here: alpha value is not set with this method... I have to think another stuff to do that properly
  Partner_sheller_modules                           partner_sheller_modules;

public:

  //Initializes the manager by adding the file loader and the  module
  inline T_Space_filling_model_shelling_diagram_surface_encoding_manager_IGAgW(const std::string& application_name, const std::string& helper): 
    Base(application_name)
  {
    Base::add_helper(helper);
    Base::register_loader(file_loader);
    Base::register_loader(labels_loader);
    Base::register_module(alpha_complex_module, T_Alpha_complex_input<Traits>(file_loader), "Building the alpha-complex", false);
    Base::register_module(structure_classifier_module, T_Structure_classifier_input<Traits>(std::make_pair(&labels_loader, &alpha_complex_module)), "Classifying the molecular structure", false);
    Base::register_module(partner_sheller_modules, T_Partner_sheller_input<Traits>(std::make_pair(&file_loader, &structure_classifier_module)), "Shelling boundary patches at interfaces", true);
  }

  void boundaries_between_cdrs(void);
  void shelling_order_by_cdr(void);
};//end struct Manager


// implementation

template <class Traits>
void T_Space_filling_model_shelling_diagram_surface_encoding_manager_IGAgW<Traits>::boundaries_between_cdrs(void)
{
  // Module 1 is on the IG side. Not safe because it may change
  typename T_Space_filling_model_shelling_diagram_surface_encoding_manager_IGAgW::Partner_sheller_module& partner_sheller_module = this->partner_sheller_modules.get_ith_module(1);
  typename T_Space_filling_model_shelling_diagram_surface_encoding_manager_IGAgW::Partner_sheller_module::Boundary_module& boundary_module = partner_sheller_module.get_boundary_module();
  typename T_Space_filling_model_shelling_diagram_surface_encoding_manager_IGAgW::Partner_sheller_module::Boundary& boundary = boundary_module.get_boundary();
  typename T_Space_filling_model_shelling_diagram_surface_encoding_manager_IGAgW::Partner_sheller_module::Boundary::Halfedge_iterator start = boundary.halfedges_begin();
  typename T_Space_filling_model_shelling_diagram_surface_encoding_manager_IGAgW::Partner_sheller_module::Boundary::Halfedge_iterator end = boundary.halfedges_end();
  typename T_Space_filling_model_shelling_diagram_surface_encoding_manager_IGAgW::Partner_sheller_module::Boundary::Halfedge_iterator it;
  typedef  CGAL::Exact_spherical_kernel_3                                SK;
  // Inexact computations fail because it triggers assertion for exact computations
  // typedef CGAL::Simple_cartesian<double>                          K;
  // typedef CGAL::Algebraic_kernel_for_spheres_2_3<K::FT>           AK;
  // typedef CGAL::Spherical_kernel_3<K, AK>                         SK;
  // Necessary to compute the circular arc length with the right orientation (not provided by CGAL)
  typedef SBL::GT::T_Spherical_kernel_extension_3<SK> Spherical_kernel_extension_3;
  typedef typename Spherical_kernel_extension_3::T_Construct_circular_arc_squared_length_3<> Construct_circular_arc_squared_length_3;
  // In case something goes awry: there is a shallow copy of a pointer
  // to Boundary (member of struct Sheller_input) in function
  // T_Partner_sheller_module_IGAgW<ModuleInput, ModuleTraits>::run() 
  // (file Partner_sheller_modules_IGAgW.hpp)
  typename T_Space_filling_model_shelling_diagram_surface_encoding_manager_IGAgW::Partner_sheller_module::Is_in_patch& iip = partner_sheller_module.get_sheller_input().get_is_in_patch();  
  // number of edges between a pair of labels
  std::map<std::pair<std::string, std::string>, unsigned int> frontiers_between_cdr_counts;
  // culumative length of edges between a pair of labels
  std::map<std::pair<std::string, std::string>, double> frontiers_between_cdr_lengths;
  Construct_circular_arc_squared_length_3 construct_squared_length;

  for(it = start; it != end; ++it)
    { 
      // get opposite halfedge (and therefore the opposite particle)
      typename T_Space_filling_model_shelling_diagram_surface_encoding_manager_IGAgW::Partner_sheller_module::Boundary::Halfedge_iterator opposite = (*it).opposite();
      if (iip((*it).face()) && iip((*opposite).face()))
	{
       	  std::string label1 = Traits::Partner_labels_traits::to_string((*it).face()->get_dual_simplex()->get_partner_label());
	  std::string label2 = Traits::Partner_labels_traits::to_string((*opposite).face()->get_dual_simplex()->get_partner_label());
	  int labels_cmp_value = label1.compare(label2);

	  if(labels_cmp_value > 0){
	    std::string temp_str = label1;
	    label1 = label2;
	    label2 = temp_str;
	  }
	  CGAL::internal::Circular_arc_3<SK> circular_arc = boundary.template get_circular_arc<SK>(it);
	  if (labels_cmp_value != 0)
	    {
	      // DEBUG
	      // std::cout << (*it).face()->get_dual_simplex()->atom_serial_number() << " (" << label1 << ") + ";
	      // std::cout << (*opposite).face()->get_dual_simplex()->atom_serial_number() << " (" << label2 << "): "
	      // 	<< CGAL::sqrt(construct_squared_length(circular_arc))
	      //        << std::endl;	      
	      frontiers_between_cdr_counts[std::make_pair(label1, label2)] += 1;
	      frontiers_between_cdr_lengths[std::make_pair(label1, label2)] += CGAL::sqrt(construct_squared_length(circular_arc));
	    }
	}
    }
  for (std::map<std::pair<std::string, std::string>, unsigned int>::iterator it = frontiers_between_cdr_counts.begin(); it != frontiers_between_cdr_counts.end(); ++it)
    {
      // we divide by 2 because we iterate over halfedges and
      // therefore count halfedges instead of edges
      (*it).second /=  2;
    }
  for (std::map<std::pair<std::string, std::string>, double>::iterator it = frontiers_between_cdr_lengths.begin(); it != frontiers_between_cdr_lengths.end(); ++it)
    {
      // we divide by 2 because we iterate over halfedges and
      // therefore count halfedges instead of edges
      (*it).second /=  2;
    }

  // output
  std::stringstream fss_count;
  fss_count << Base::get_output_prefix() << "_frontiers_between_cdr_counts.xml";
  std::ofstream ofs_count(fss_count.str().c_str());
  assert(ofs_count.good());
  // scope to close the archive before the file handle
  {
    boost::archive::xml_oarchive oa(ofs_count);
    oa << boost::serialization::make_nvp("frontiers_between_cdr_counts", frontiers_between_cdr_counts);
  }
  ofs_count.close();

  std::stringstream fss_length;
  fss_length << Base::get_output_prefix() << "_frontiers_between_cdr_lengths.xml";
  std::ofstream ofs_length(fss_length.str().c_str());
  assert(ofs_length.good());
  // scope to close the archive before the file handle
  {
    boost::archive::xml_oarchive oa(ofs_length);
    oa << boost::serialization::make_nvp("frontiers_between_cdr_lengths", frontiers_between_cdr_lengths);
  }
  ofs_length.close();
}

template <class Traits>
void T_Space_filling_model_shelling_diagram_surface_encoding_manager_IGAgW<Traits>::shelling_order_by_cdr(void)
{
  std::cerr << "In there" << std::endl;
  // The module which has the Ig first
  T_Space_filling_model_shelling_diagram_surface_encoding_manager_IGAgW::Partner_sheller_module& partner_sheller_module = this->partner_sheller_modules.get_ith_module(1);
  T_Space_filling_model_shelling_diagram_surface_encoding_manager_IGAgW::Sheller_module& sheller_module = partner_sheller_module.get_sheller_module();
  T_Space_filling_model_shelling_diagram_surface_encoding_manager_IGAgW::Ball_shelling_forest& shelling_forest= sheller_module.get_ball_shelling_forest();

  // Counts of the number of particles having a given shelling order for each label.
  // Indexed by label
  std::map<std::string, std::vector<unsigned int> > shelling_order_by_cdr;
  
  // for all shells
  for (typename T_Space_filling_model_shelling_diagram_surface_encoding_manager_IGAgW::Ball_shelling_forest::Shells_iterator it = shelling_forest.shells_begin(); 
       it != shelling_forest.shells_end(); ++it)
    {
      std::cerr << "In outer loop" << std::endl;
      // for all cells (here balls i.e. particles) in the current shell
      for (typename T_Space_filling_model_shelling_diagram_surface_encoding_manager_IGAgW::Ball_shelling_forest::Cells_of_shell_iterator jt = shelling_forest.cells_begin(*it); 
	   jt != shelling_forest.cells_end(*it); ++jt)
	if ((*(*jt))->is_partner())
	  {
	    std::cerr << "In inner loop" << std::endl;;
	    std::string str_label = Traits::Partner_labels_traits::to_string((*(*jt))->get_partner_label());
	    unsigned int shelling_order = shelling_forest.get_shelling_order_of_cell(*jt);
	    while (shelling_order_by_cdr[str_label].size() <= shelling_order){
	      shelling_order_by_cdr[str_label].push_back(0);
	    }
	    shelling_order_by_cdr[str_label][shelling_order] += 1;
	  }
    }

  for (std::map<std::string, std::vector<unsigned int> >::iterator it = shelling_order_by_cdr.begin(); 
       it != shelling_order_by_cdr.end(); ++it)
    {
      for (unsigned int i = 0; i < it->second.size(); i++)
	std::cerr << it->second[i] << " " ;
      std::cerr << std::endl;
    }

  // output
  std::stringstream fss;
  fss << Base::get_output_prefix() << "_shelling_order_by_cdr.xml";
  std::ofstream ofs(fss.str().c_str());
  assert(ofs.good());
  // scope to close the archive before the file handle
  {
    boost::archive::xml_oarchive oa(ofs);
    oa << boost::serialization::make_nvp("shelling_order_by_cdr", shelling_order_by_cdr);
  }
  ofs.close();

  std::cerr << fss.str() << std::endl;
}
  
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
