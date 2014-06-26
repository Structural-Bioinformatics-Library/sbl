#ifndef _SPACE_FILLING_MODEL_SHELLING_DIAGRAM_SURFACE_ENCODING_MANAGER_HPP_
#define _SPACE_FILLING_MODEL_SHELLING_DIAGRAM_SURFACE_ENCODING_MANAGER_HPP_

/**
   \file Space_filling_model_shelling_diagram_surface_encoding_manager.hpp

   \brief Manager for running the construction of the atom shelling trees of the binding patches defined by the particles' labels

   \author Tom Dreyfus

*/


#define VERSION "0.1047-3.6-Ic-107"


#ifndef _SPACE_FILLING_MODEL_SHELLING_DIAGRAM_SURFACE_ENCODING_TRAITS_HPP_
#include "Space_filling_model_shelling_diagram_surface_encoding_traits_by_label.hpp"
#endif

#ifndef _SBL_MODULES_MODULE_MANAGER_BASE_HPP_
#include <SBL/Modules/Module_manager_base.hpp>
#endif

#ifndef _SBL_MODULES_MODULE_MULTIPLE_BASE_HPP_
#include <SBL/Modules/Module_multiple_base.hpp>
#endif


//List of classes
template <class Traits> 
class T_Space_filling_model_shelling_diagram_surface_encoding_manager;


/**
   \addPackageComponent{Space_filling_model_shelling_diagram_surface_encoding, T_Space_filling_model_shelling_diagram_surface_encoding_manager_by_label,
   Manager for running the construction of the atom shelling trees of the binding patches defined by particles' labels,

   \details The class is designed such that all the defined
   operations are independent from the particle model (atom or
   pseudo-atom)\, allowing to construct the binding patches
   in a molecular structure made of atoms or pseudo-atoms.

   \tparam SpaceFillingModelShellingDiagramSurfaceEncodingTraits
   Traits class defining the main data structures and algorithms used
   in the application (see
   T_Space_filling_model_shelling_diagram_surface_encoding_traits).
   } 
*/
template <class Traits>
class T_Space_filling_model_shelling_diagram_surface_encoding_manager : public SBL::Modules::Module_manager_base
{
public:

  //All managers should inherit from this base.
  typedef typename SBL::Modules::Module_manager_base Base;

private:

  typename Traits::File_loader                       file_loader;
  typename Traits::Labels_loader                     labels_loader;

  T_Alpha_complex_module<Traits>                     alpha_complex_module;
  T_Structure_classifier_module<Traits>              structure_classifier_module;
  //warning here: alpha value is not set with this method... I have to think another stuff to do that properly
  T_One_label_alpha_complex_module<Traits>           one_label_alpha_complex_module;
  T_Boundary_module<Traits>                          boundary_module;
  T_Patch_sheller_module<Traits>                     partner_sheller_module;

  SBL::Modules::T_Module_multiple_base<T_Patch_sheller_module<Traits> >  partner_shellers;

  typename T_Boundary_module<Traits>::Union_of_balls_boundary_3 boundary;

public:

  //Initializes the manager by adding the file loader and the  module
  inline T_Space_filling_model_shelling_diagram_surface_encoding_manager(const std::string& application_name, const std::string& helper): 
    Base(application_name)
  {
    Base::add_helper(helper);
    Base::register_loader(file_loader);
    Base::register_loader(labels_loader);
    Base::register_module(alpha_complex_module, file_loader, "Building the alpha-complex");
    Base::register_module(structure_classifier_module, std::make_pair(&labels_loader, &alpha_complex_module), "Classifying the molecular structure");

    Base::register_module(one_label_alpha_complex_module, typename T_One_label_alpha_complex_module<Traits>::Module_input(std::make_pair(&file_loader, &structure_classifier_module)), "Building the single label alpha-complex");

    Base::register_module(boundary_module, typename T_Boundary_module<Traits>::Module_input(one_label_alpha_complex_module), "Building the patch boundary");
    Base::register_module(partner_shellers, typename T_Patch_sheller_module<Traits>::Module_input(Traits::Partner_labels_traits::IG_LABEL, &structure_classifier_module, &boundary_module), 
			  "Shelling boundary patch of a given label", true);
    // Base::register_module(partner_sheller_module, typename T_Patch_sheller_module<Traits>::Module_input(Traits::Partner_labels_traits::IG_LABEL, &structure_classifier_module, &boundary_module), "Shelling boundary patch of a given label");
  }

  /*
  void get_boundary_patch_between_cdr(boundary b){
    
    
    // to iterate over the patch (defined by labels here) 
    typename T_Patch_sheller_module<Traits>::Union_of_balls_boundary_patch_shelling_3::Face_complex_traits face_complex_traits(is_in_patch);
    typename T_Patch_sheller_module<Traits>::Union_of_balls_boundary_patch_shelling_3::Face_complex_traits::Cells_iterator face_complex_traits.cells_begin(b);
    face_complex_traits.cells_end(b);
    typename T_Patch_sheller_module<Traits>::Union_of_balls_boundary_patch_shelling_3::Face_complex_traits::Cell_boundaries_iterator face_complex_traits.cell_boundaries_begin(b);
    face_complex_traits.cell_boundaries_end(b);
    
    
    // to iterate over the whole boundary 
    boundary::Faces_iterator fit = b.faces_begin();
    boundary::Halfedges_iterator hit = b.halfedges_begin();

    // get the handle from the iterator
    boundary::Union_of_balls_boundary_3::Face_handle fh = *fit;
    boundary::Union_of_balls_boundary_3::Halfedge_handle heh = fh->halfedge();
    //iterate
    heh->next();
    // opposite halfedge (other face)
    heh->opposite();
    // face bordered by this halfedge
    h->face();
    // get the corrresponding vertex of the alpha-complex (a particle here)
    face->get_dual_simplex();

    for
    
    
  }
  */

};//end struct Manager


#endif
