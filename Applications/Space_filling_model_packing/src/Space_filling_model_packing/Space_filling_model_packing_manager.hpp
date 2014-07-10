#ifndef _SPACE_FILLING_MODEL_PACKING_MANAGER_HPP_
#define _SPACE_FILLING_MODEL_PACKING_MANAGER_HPP_

/**
   \file Space_filling_model_packing_manager.hpp

   \brief Generic manager for reading arguments of the program and running the calculations.
   \author Tom Dreyfus

 */

#define VERSION "0.1047-3.6-Ic-107"


#ifndef _SPACE_FILLING_MODEL_PACKING_TRAITS_HPP_
#include "Space_filling_model_packing_traits.hpp"
#endif

#ifndef _SBL_MODULES_MODULE_AUTOMATON_HPP_
#include <SBL/Modules/Module_automaton.hpp>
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
template <class Traits>
class T_Space_filling_model_packing_manager : public SBL::Modules::Module_automaton
{
public:

  //All managers should inherit from this base.
  typedef typename SBL::Modules::Module_automaton                                 Base;

  typedef SBL::Modules::T_Alpha_complex_of_molecular_model_module<Traits>         Alpha_complex_module;

  typedef SBL::Modules::T_Union_of_balls_surface_volume_3_module<Traits>          Volume_module;

  typedef SBL::Modules::T_Molecular_structure_classifier_module<Traits>           Structure_classifier_module;

  typedef SBL::Modules::T_Union_of_balls_boundary_3_module<Traits>                Boundary_module;

  typedef SBL::Modules::T_Union_of_balls_boundary_patch_shelling_3_module<Traits> Shelling_module;

  typedef SBL::Modules::T_Packing_module<Traits, typename Shelling_module::Ball_shelling_forest,
					 typename Volume_module::Union_of_balls_surface_volume_3> Packing_module;
  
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

  static void set_alpha_complex(SBL::Modules::Module_base& module_in, SBL::Modules::Module_base& module_out)
  {
    ((Volume_module&)module_out).get_alpha_complex() = &((Alpha_complex_module&)module_in).get_alpha_complex();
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
    typename Traits::Partner_labels_traits::Label m_label;
    typename Traits::Molecular_structure_classifier::Partner_labels_forest::Root_labels_iterator m_label_it;
    bool m_is_initialized;
    inline Get_particles_of_partner(typename SBL::Modules::Module_base& sclassifier)
      : m_sclassifier((Structure_classifier_module&)sclassifier),
	m_is_initialized(false),
	m_label(),
	m_label_it()
    {
    }

  private:

    inline void init(void)
    {

      if(!this->m_is_initialized)
	{
	  this->m_label_it = this->m_sclassifier.get_classifier().get_partners_forest().root_labels_begin();
	  this->m_is_initialized = true;
	}

    }

    inline void increment(void)
    {

      if(this->m_label_it != this->m_sclassifier.get_classifier().get_partners_forest().root_labels_end())
	this->m_label_it++;
      if(this->m_label_it == this->m_sclassifier.get_classifier().get_partners_forest().root_labels_end())
      	this->m_is_initialized = false;

    }

  public:

    //Predicate checking that we enter in the loop, or we are in the loop
    inline bool operator()(SBL::Modules::Module_base&)const
    {
      return this->m_label_it != this->m_sclassifier.get_classifier().get_partners_forest().root_labels_end();
    }

    inline std::string operator()(void)const
    {
      return Traits::Partner_labels_traits::to_string(this->m_label);
    }

    inline void operator()(SBL::Modules::Module_base& module_in, SBL::Modules::Module_base& module_out)
    {
      if(!this->m_is_initialized)
	this->init();

      this->m_label = *this->m_label_it;
      
      ((Alpha_complex_module&)module_out).get_triangulation().set_added_radius(this->m_sclassifier.get_classifier().get_model_classifier().get_geometric_model().get_added_radius());

      std::list<typename Traits::Molecular_structure_classifier::Particle_handle> particles;
      this->m_sclassifier.get_classifier().get_particles(this->m_label, std::back_inserter(particles));
      for(typename std::list<typename Traits::Molecular_structure_classifier::Particle_handle>::iterator it = particles.begin(); it != particles.end(); it++)
	{
	  typename Traits::Alpha_complex::Vertex_handle v = ((Alpha_complex_module&)module_out).get_triangulation().insert(**it);
	  v->set_partner_label((*it)->get_partner_label());
	}

      this->increment();

    }
  
  };//end struct Get_particles_of_partner


  struct Get_is_in_patch
  {
    typename Traits::Partner_labels_traits::Label m_label_1;
    typename Traits::Partner_labels_traits::Label m_label_2;
    typename Traits::Molecular_structure_classifier::Partner_labels_forest::Root_labels_iterator m_label_it;
    typename Traits::Molecular_structure_classifier::Partner_labels_forest::Root_labels_iterator m_label_jt;
    typename Traits::Molecular_structure_classifier::Partner_labels_forest::Root_labels_iterator m_label_end;
    typename Traits::Molecular_structure_classifier::Partner_labels_forest::Root_labels_iterator m_label_begin;
    bool m_is_initialized;
    inline Get_is_in_patch(void)
      : m_is_initialized(false),
	m_label_1(),
	m_label_2(),
	m_label_it(),
	m_label_jt(),
	m_label_begin(),
	m_label_end()
    {
    }
  private:

    inline void init(Structure_classifier_module& module)
    {

      if(!this->m_is_initialized)
	{
	  this->m_label_begin = module.get_classifier().get_partners_forest().root_labels_begin();
	  this->m_label_end = module.get_classifier().get_partners_forest().root_labels_end();

	  this->m_label_it = this->m_label_begin;
	  this->m_label_jt = this->m_label_begin;
	  this->m_label_jt++;
	  this->m_is_initialized = true;
	}

    }

    inline void increment(void)
    {

      if(this->m_label_jt != this->m_label_end)
	this->m_label_jt++;
      if(this->m_label_jt != this->m_label_end && this->m_label_it == this->m_label_jt)
	this->m_label_jt++;

      if(this->m_label_jt == this->m_label_end)
	{
	  this->m_label_it++;
	  this->m_label_jt = this->m_label_begin;
	}

      if(this->m_label_it == this->m_label_end)
	this->m_is_initialized = false;

    }

  public:

    //Predicate checking that we enter in the loop, or we are in the loop
    inline bool operator()(SBL::Modules::Module_base&)const
    {
      return this->m_label_it != this->m_label_end;
    }

    //Accessor to a short name representing this step of the loop
    inline std::string operator()(void)const
    {
      return Traits::Partner_labels_traits::to_string(this->m_label_1) + Traits::Partner_labels_traits::to_string(this->m_label_2);
    }
    
    //Updater of the module at this step of the loop.
    inline void operator()(SBL::Modules::Module_base& module_in, SBL::Modules::Module_base& module_out)
    {
      if(!this->m_is_initialized)
	this->init(((Structure_classifier_module&)module_in));

      this->m_label_1 = *this->m_label_it;
      this->m_label_2 = *this->m_label_jt;
      ((Shelling_module&)module_out).get_is_in_patch() = new typename Traits::Is_in_patch(&((Structure_classifier_module&)module_in).get_classifier(), 
											  this->m_label_1, this->m_label_2);

      this->increment();
    }
    
  };//end Get_is_in_patch
  

  static void set_volume_of_packing(SBL::Modules::Module_base& module_in, SBL::Modules::Module_base& module_out)
  {
    ((Packing_module&)module_out).get_volume() = &((Volume_module&)module_in).get_surface_volume();
  }

  static void set_shelling_forest_of_packing(SBL::Modules::Module_base& module_in, SBL::Modules::Module_base& module_out)
  {
    ((Packing_module&)module_out).get_ball_shelling_forest() = &((Shelling_module&)module_in).get_ball_shelling_forest();
  }

public:

  //Initializes the manager by adding the file loader and the  module
  inline T_Space_filling_model_packing_manager(const std::string& application_name, const std::string& helper): 
    Base(application_name)
  {
    Base::add_helper(helper);
  }

  inline void init(void)
  {
    typename Base::Vertex pdb_loader = Base::register_loader<typename Traits::File_loader>("PDB File Loader");
    typename Base::Vertex labels_loader = Base::register_loader<typename Traits::Labels_loader>("Labels Loader");

    typename Base::Vertex acomplex = Base::register_module<Alpha_complex_module>("Alpha Complex");
    //load first the radius since it is not mandatory: otherwise, the
    //module will be pushed twice in the stack. more precisely, when
    //loading the particles, all the necessqry input of the
    //alpha-complex will be ready: this means that the alpha-complex
    //will be pushed immediately after. If we load the radius after,
    //the alpha-complex will be pushed again. A better way is just to
    //merge the optional input with mandatory input.
    Base::join_loader_to_module(pdb_loader, acomplex, &load_radius, "water probe radius");
    Base::join_loader_to_module(pdb_loader, acomplex, &load_particles, "particles");

    typename Base::Vertex sclassifier = Base::register_module<Structure_classifier_module>("Structure Classifier");
    Base::join_loader_to_module(labels_loader, sclassifier, &load_label_classifiers, "labels classifier");
    Base::join_modules(acomplex, sclassifier, &load_model, "molecular model");

    //Note that if the volume is computed after the structure
    //classifier, the packing at the end will be computed only once
    //because the flow will pass throught the volume rather than the
    //shelling module. Since the modules are executed from a stack, we
    //create the volume module after the classifier.
    typename Base::Vertex volume = Base::register_module<Volume_module>("Volume");
    Base::join_modules(acomplex, volume, &set_alpha_complex, "alpha-complex");

    typename Base::Vertex acomplexp = Base::copy_module(acomplex, "Alpha Complex of Partner");
    Base::make_loop(sclassifier, acomplexp, Get_particles_of_partner(Base::get_module(sclassifier)), "Loop over root partners");

    typename Base::Vertex boundaryp = Base::register_module<Boundary_module>("Boundary of Partner");
    Base::join_modules(acomplexp, boundaryp, &set_acomplex_of_boundary, "alpha-complex of partner");

    typename Base::Vertex shellingp = Base::register_module<Shelling_module>("Shelling of Patch at Interface ");
    Base::join_modules(boundaryp, shellingp, &set_boundary_of_shelling, "boundary of partner");
    Base::make_loop(sclassifier, shellingp, Get_is_in_patch(), "Loop over interfaces");

    typename Base::Vertex packingp = Base::register_module<Packing_module>("Packing of Patch at Interface");
    Base::join_modules(shellingp, packingp, &set_shelling_forest_of_packing, "ball shelling forest of partner");
    Base::join_modules(volume, packingp, &set_volume_of_packing, "volume of molecule");

    //reporting volumes and packing properties
    Base::set_end_module(volume);
    Base::set_end_module(packingp);


    

  }

};//end struct Manager

#endif
