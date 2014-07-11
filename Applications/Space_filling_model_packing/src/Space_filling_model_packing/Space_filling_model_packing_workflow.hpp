#ifndef _SPACE_FILLING_MODEL_PACKING_WORKFLOW_HPP_
#define _SPACE_FILLING_MODEL_PACKING_WORKFLOW_HPP_

/**
   \file Space_filling_model_packing_workflow.hpp

   \brief Generic workflow for reading arguments of the program and running the calculations.
   \author Tom Dreyfus

 */

#define VERSION "0.1047-3.6-Ic-107"


#ifndef _SPACE_FILLING_MODEL_PACKING_TRAITS_HPP_
#include "Space_filling_model_packing_traits.hpp"
#endif

#ifndef _SBL_MODULES_MODULE_BASED_WORKFLOW_HPP_
#include <SBL/Modules/Module_based_workflow.hpp>
#endif

#ifndef _SBL_MODULES_ALPHA_COMPLEX_OF_MOLECULAR_MODEL_MODULE_HPP_
#include <SBL/Modules/Alpha_complex_of_molecular_model_module.hpp>
#endif

#ifndef _SBL_MODULES_UNION_OF_BALLS_SURFACE_VOLUME_3_MODULE_HPP_
#include <SBL/Modules/Union_of_balls_surface_volume_3_module.hpp>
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

#ifndef _PACKING_MODULE_HPP_
#include "Packing_module.hpp"
#endif


//List of classes
template <class Traits> 
class T_Space_filling_model_packing_workflow;


/**
   \addPackageComponent{Space_filling_model_packing, T_Space_filling_model_packing_workflow
   , 
   Generic workflow for Space_filling_model_packing.,  

   \tparam SpaceFillingModelPackingTraits Traits class defining
   the types used in Space_filling_model_packing (see
   T_Space_filling_model_packing_traits). 
   } 
*/
template <class Traits>
class T_Space_filling_model_packing_workflow : public SBL::Modules::Module_based_workflow
{
public:

  //All workflows should inherit from this base.
  typedef typename SBL::Modules::Module_based_workflow                            Base;

  typedef SBL::Modules::T_Alpha_complex_of_molecular_model_module<Traits>         Alpha_complex_module;

  typedef SBL::Modules::T_Union_of_balls_surface_volume_3_module<Traits>          Volume_module;

  typedef SBL::Modules::T_Molecular_structure_classifier_module<Traits>           Structure_classifier_module;

  typedef SBL::Modules::T_Union_of_balls_boundary_3_module<Traits>                Boundary_module;

  typedef SBL::Modules::T_Union_of_balls_boundary_patch_shelling_3_module<Traits> Shelling_module;

  typedef SBL::Modules::T_Packing_module<Traits, typename Shelling_module::Ball_shelling_forest,
					 typename Volume_module::Union_of_balls_surface_volume_3> Packing_module;
  
public:

  static void set_particles_for_acomplex(SBL::Modules::Loader_base& loader, SBL::Modules::Module_base& module)
  {
    std::copy(((typename Traits::File_loader&)loader).get_data().get_model(((typename Traits::File_loader&)loader).get_model_number()).atoms_begin(),
	      ((typename Traits::File_loader&)loader).get_data().get_model(((typename Traits::File_loader&)loader).get_model_number()).atoms_end(),
	      std::back_inserter(((Alpha_complex_module&)module).get_particles()));  
  }
  static void set_radius_for_acomplex(SBL::Modules::Loader_base& loader, SBL::Modules::Module_base& module)
  {
    ((Alpha_complex_module&)module).get_triangulation().set_added_radius(((typename Traits::File_loader&)loader).get_radius_of_water_probe());
  }

  static void set_geometric_model_for_structure_classifier(SBL::Modules::Module_base& module_in, SBL::Modules::Module_base& module_out)
  {
    ((Structure_classifier_module&)module_out).get_molecular_model() = &((Alpha_complex_module&)module_in).get_alpha_complex();
  }

  static void set_label_classifiers_for_structure_classifier(SBL::Modules::Loader_base& loader, SBL::Modules::Module_base& module)
  {
    ((Structure_classifier_module&)module).get_partner_classifier() = &((typename Traits::Labels_loader&)loader).get_partner_classifier();
    ((Structure_classifier_module&)module).get_mediator_classifier() = &((typename Traits::Labels_loader&)loader).get_mediator_classifier();
    ((Structure_classifier_module&)module).get_extra_classifier() = &((typename Traits::Labels_loader&)loader).get_extra_classifier();
  }

  static void set_acomplex_for_boundary(SBL::Modules::Module_base& module_in, SBL::Modules::Module_base& module_out)
  {
    ((Boundary_module&)module_out).get_alpha_complex() = &((Alpha_complex_module&)module_in).get_alpha_complex();
  }

  static void set_boundary_for_shelling(SBL::Modules::Module_base& module_in, SBL::Modules::Module_base& module_out)
  {
    ((Shelling_module&)module_out).get_boundary() = &((Boundary_module&)module_in).get_boundary();
  }

  struct Set_particles_for_acomplex_of_partner;

  struct Set_is_in_patch_for_shelling_of_partner;

  static void set_alpha_complex_for_volume(SBL::Modules::Module_base& module_in, SBL::Modules::Module_base& module_out)
  {
    ((Volume_module&)module_out).get_alpha_complex() = &((Alpha_complex_module&)module_in).get_alpha_complex();
  }

  static void set_volume_for_packing(SBL::Modules::Module_base& module_in, SBL::Modules::Module_base& module_out)
  {
    ((Packing_module&)module_out).get_volume() = &((Volume_module&)module_in).get_surface_volume();
  }

  static void set_shelling_forest_for_packing(SBL::Modules::Module_base& module_in, SBL::Modules::Module_base& module_out)
  {
    ((Packing_module&)module_out).get_ball_shelling_forest() = &((Shelling_module&)module_in).get_ball_shelling_forest();
  }

  struct Set_particles_for_acomplex_of_partner;

  struct Set_is_in_patch_for_shelling_of_partner;

public:

  //Initializes the workflow by adding the file loader and the  module
  inline T_Space_filling_model_packing_workflow(const std::string& application_name, const std::string& helper): 
    Base(application_name)
  {
    Base::add_helper(helper);
  }

  inline void init(void)
  {
    typename Base::Vertex pdb_loader = Base::register_loader<typename Traits::File_loader>("PDB File Loader");
    typename Base::Vertex labels_loader = Base::register_loader<typename Traits::Labels_loader>("Labels Loader");

    typename Base::Vertex acomplex = Base::register_module<Alpha_complex_module>("Alpha Complex");
    Base::make_loader_flow(pdb_loader, acomplex, &set_radius_for_acomplex, "water probe radius");
    Base::make_loader_flow(pdb_loader, acomplex, &set_particles_for_acomplex, "particles");

    typename Base::Vertex sclassifier = Base::register_module<Structure_classifier_module>("Structure Classifier");
    Base::make_loader_flow(labels_loader, sclassifier, &set_label_classifiers_for_structure_classifier, "labels classifier");
    Base::make_module_flow(acomplex, sclassifier, &set_geometric_model_for_structure_classifier, "molecular model");

    //Note that if the volume is computed after the structure
    //classifier, the packing at the end will be computed only once
    //because the flow will pass throught the volume rather than the
    //shelling module. Since the modules are executed from a stack, we
    //create the volume module after the classifier.
    typename Base::Vertex volume = Base::register_module<Volume_module>("Volume");
    Base::make_module_flow(acomplex, volume, &set_alpha_complex_for_volume, "alpha-complex");

    typename Base::Vertex acomplexp = Base::copy_module(acomplex, "Alpha Complex of Partner");
    Base::make_module_loop_flow(sclassifier, acomplexp, Set_particles_for_acomplex_of_partner(), "root partners");

    typename Base::Vertex boundaryp = Base::register_module<Boundary_module>("Boundary of Partner");
    Base::make_module_flow(acomplexp, boundaryp, &set_acomplex_for_boundary, "alpha-complex of partner");
    
    typename Base::Vertex shellingp = Base::register_module<Shelling_module>("Shelling of Patch at Interface");
    Base::make_module_flow(boundaryp, shellingp, &set_boundary_for_shelling, "boundary of partner");
    Base::make_module_loop_flow(sclassifier, shellingp, Set_is_in_patch_for_shelling_of_partner(), "interfaces");

    typename Base::Vertex packingp = Base::register_module<Packing_module>("Packing of Patch at Interface");
    Base::make_module_flow(shellingp, packingp, &set_shelling_forest_for_packing, "ball shelling forest of partner");
    Base::make_module_flow(volume, packingp, &set_volume_for_packing, "volume of molecule");

    //reporting volumes and packing properties
    Base::set_end_module(volume);
    Base::set_end_module(packingp);  

  }

};//end struct Workflow

//Implementation

template <class Traits>
struct T_Space_filling_model_packing_workflow<Traits>::
  Set_particles_for_acomplex_of_partner : SBL::Modules::Module_based_workflow::Module_loop_specifier
{

  //Attributes

private:

  typename Traits::Partner_labels_traits::Label m_label;
  typename Traits::Molecular_structure_classifier::Partner_labels_forest::Root_labels_iterator m_label_it;

  //Constructor

public:

  inline Set_particles_for_acomplex_of_partner(void)
    : m_label(), m_label_it() {}

  //Internal methods

private:

  //Name associated to this step of the loop
  inline std::string name(void)const
  {
    return Traits::Partner_labels_traits::to_string(this->m_label);
  }

  //Condition for starting and staying in the loop
  inline bool is_continuing(SBL::Modules::Module_base& module)const
  {
    return this->m_label_it != ((Structure_classifier_module&)module).get_classifier().get_partners_forest().root_labels_end();
  }
  inline void initialize(SBL::Modules::Module_base& module)
  {
    this->m_label_it = ((Structure_classifier_module&)module).get_classifier().get_partners_forest().root_labels_begin();
  }

  inline void update(SBL::Modules::Module_base& module_in, SBL::Modules::Module_base& module_out)
  {

    this->m_label = *this->m_label_it;

    ((Alpha_complex_module&)module_out).get_triangulation().set_added_radius
      (((Structure_classifier_module&)module_in).get_classifier().get_model_classifier().get_geometric_model().get_added_radius());

    std::list<typename Traits::Molecular_structure_classifier::Particle_handle> particles;
    ((Structure_classifier_module&)module_in).get_classifier().get_particles(this->m_label, std::back_inserter(particles));
    for(typename std::list<typename Traits::Molecular_structure_classifier::Particle_handle>::iterator 
	  it = particles.begin(); it != particles.end(); it++)
      {
	typename Traits::Alpha_complex::Vertex_handle v = ((Alpha_complex_module&)module_out).get_triangulation().insert(**it);
	v->set_partner_label((*it)->get_partner_label());
      }
    
  }

  inline void increment(SBL::Modules::Module_base& module)
  {  
    this->m_label_it++;
  }
  
};//end struct Set_particles_for_acomplex_of_partner

template <class Traits>
struct T_Space_filling_model_packing_workflow<Traits>::
  Set_is_in_patch_for_shelling_of_partner : SBL::Modules::Module_based_workflow::Module_loop_specifier
{

  //Attributes

private:

  typename Traits::Partner_labels_traits::Label m_label_1;
  typename Traits::Partner_labels_traits::Label m_label_2;
  typename Traits::Molecular_structure_classifier::Partner_labels_forest::Root_labels_iterator m_label_it;
  typename Traits::Molecular_structure_classifier::Partner_labels_forest::Root_labels_iterator m_label_jt;

  //Constructor

public:

  inline Set_is_in_patch_for_shelling_of_partner(void)
    :  m_label_1(), m_label_2(), m_label_it(), m_label_jt() {}

  //Requirements

public:

  inline std::string name(void)const
  {
    return Traits::Partner_labels_traits::to_string(this->m_label_1) + Traits::Partner_labels_traits::to_string(this->m_label_2);
  }

  inline bool is_continuing(SBL::Modules::Module_base& module)const
  {
    return this->m_label_it != ((Structure_classifier_module&)module).get_classifier().get_partners_forest().root_labels_end();
  }


  inline void initialize(SBL::Modules::Module_base& module)
  {
    this->m_label_it = ((Structure_classifier_module&)module).get_classifier().get_partners_forest().root_labels_begin();
    this->m_label_jt = ((Structure_classifier_module&)module).get_classifier().get_partners_forest().root_labels_begin();
    this->m_label_jt++;
  }
  
  inline void update(SBL::Modules::Module_base& module_in, SBL::Modules::Module_base& module_out)
  {
    this->m_label_1 = *this->m_label_it;
    this->m_label_2 = *this->m_label_jt;
    
    ((Shelling_module&)module_out).get_is_in_patch() = new typename Traits::Is_in_patch(&((Structure_classifier_module&)module_in).get_classifier(), 
											this->m_label_1, this->m_label_2);    
  }

  inline void increment(SBL::Modules::Module_base& module_in)
  {  
    if(this->m_label_jt != ((Structure_classifier_module&)module_in).get_classifier().get_partners_forest().root_labels_end())
      this->m_label_jt++;
    if(this->m_label_jt != ((Structure_classifier_module&)module_in).get_classifier().get_partners_forest().root_labels_end() && this->m_label_it == this->m_label_jt)
      this->m_label_jt++;

    if(this->m_label_jt == ((Structure_classifier_module&)module_in).get_classifier().get_partners_forest().root_labels_end())
      {
	this->m_label_it++;
	this->m_label_jt = ((Structure_classifier_module&)module_in).get_classifier().get_partners_forest().root_labels_begin();
      }
  }
    
};//end Set_is_in_patch_for_shelling_of_partner


#endif
