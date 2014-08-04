#ifndef _SPACE_FILLING_MODEL_SHELLING_DIAGRAM_SURFACE_ENCODING_TRAITS_IGAGW_EXTRA_STATS_HPP_
#define _SPACE_FILLING_MODEL_SHELLING_DIAGRAM_SURFACE_ENCODING_TRAITS_IGAGW_EXTRA_STATS_HPP_

/**
   \file Space_filling_model_shelling_diagram_surface_encoding_traits_extra_stats.hpp

   \brief Traits class defining the types for encoding the shelling diagram of the binding patches at the interface between an IG and an Ag with hierarchical decomposition of the Ig.

   \author Tom Dreyfus

*/

//Biological models

#ifndef _SBL_MODELS_EXTRA_LABEL_TRAITS_HPP_
#include <SBL/Models/Extra_label_traits.hpp>
#endif

#ifndef _SBL_MODELS_PARTICLE_WITH_SYSTEM_LABEL_TRAITS_HPP_
#include <SBL/Models/Particle_with_system_label_traits.hpp>
#endif

#ifndef _SBL_MODELS_PDB_FILE_LOADER_HPP_
#include <SBL/Models/PDB_file_loader.hpp>
#endif

#ifndef _SBL_MODELS_PRIMITIVE_LABELS_LOADER_HPP_
#include <SBL/Models/Primitive_labels_loader.hpp>
#endif

//Requirements for modules

#ifndef _SBL_CSB_ALPHA_COMPLEX8OF_MOLECULAR_MODEL_HPP_
#include <SBL/CSB/Alpha_complex_of_molecular_model.hpp>
#endif

#ifndef _SBL_CSB_MOLECULAR_MODEL_CLASSIFIER_FOR_ALPHA_COMPLEX_HPP_
#include <SBL/CSB/Molecular_model_classifier_for_alpha_complex.hpp>
#endif

#ifndef _SBL_CSB_MOLECULAR_STRUCTURE_CLASSIFIER_HPP_
#include <SBL/CSB/Molecular_structure_classifier.hpp>
#endif

#ifndef _BOOST_ITERATOR_INDIRECT_ITERATOR_HPP_
#define _BOOST_ITERATOR_INDIRECT_ITERATOR_HPP_
#include <boost/iterator/indirect_iterator.hpp>
#endif

//Modules

#ifndef _SBL_MODULES_ALPHA_COMPLEX_OF_MOLECULAR_MODEL_MODULE_HPP_
#include <SBL/Modules/Alpha_complex_of_molecular_model_module.hpp>
#endif

#ifndef _SBL_MODULES_MOLECULAR_STRUCTURE_CLASSIFIER_MODULE_HPP_
#include <SBL/Modules/Molecular_structure_classifier_module.hpp>
#endif

#ifndef _PARTNER_SHELLER_MODULE_IGAGW_HPP_
#include "Partner_sheller_module_IGAgW.hpp"
#endif

#ifndef _SBL_MODULES_MODULE_MULTIPLE_BASE_HPP_
#include <SBL/Modules/Module_multiple_base.hpp>
#endif

//Output

#ifndef _SBL_IO_HIERARCHICAL_SERIALIZATION_XML_ARCHIVE_HPP_
#include <SBL/IO/Hierarchical_serialization_xml_archive.hpp>
#endif

#ifndef _STL_IOSTREAM_
#define _STL_IOSTREAM_
#include <iostream>
#endif

#ifndef _STL_FSTREAM_
#define _STL_FSTREAM_
#include <fstream>
#endif

//List of classes
template <class ParticleTraitsBase, class PartnerLabelsTraits, class MediatorLabelsTraits, class ParticlesBuilder>
struct T_Space_filling_model_shelling_diagram_surface_encoding_traits_IGAgW;

template <class Traits> struct T_Alpha_complex_input;
template <class Traits> struct T_Structure_classifier_input;
template <class Traits> struct T_Partner_sheller_input;


/**
   \addPackageComponent{Space_filling_model_shelling_diagram_surface_encoding, T_Space_filling_model_shelling_diagram_surface_encoding_traits
   ,
   Traits class defining the types used in the package,

   \tparam ParticleTraitsBase Traits class defining a particle (see \refPackage{ParticleTraits}).

   \tparam PartnerLabelsTraits Traits class defining the partners' labels (see \refPackage{MolecularSystemLabelsTraits}).
   }
*/
template <class ParticleTraitsBase, class PartnerLabelsTraits, class MediatorLabelsTraits, class ParticlesBuilder>
struct T_Space_filling_model_shelling_diagram_surface_encoding_traits_IGAgW
{
     
  //File loader for PDB files.
  typedef SBL::Models::T_PDB_file_loader
  <typename ParticleTraitsBase::Molecular_system>                                 File_loader;

  //Loader for primitive labels.
  typedef SBL::Models::T_Primitive_labels_loader
  <PartnerLabelsTraits, MediatorLabelsTraits>                                     Labels_loader;

  typedef ParticlesBuilder                                                        Particles_builder;

  typedef PartnerLabelsTraits                                                     Partner_labels_traits;

  //Output of Partner_label_traits_module
  typedef SBL::Models::T_Particle_with_system_label_traits
  <ParticleTraitsBase, PartnerLabelsTraits, MediatorLabelsTraits>                 Particle_traits;

  //Requirements of Alpha_complex_of_molecular_model module
  typedef typename Particle_traits::Atom                                          Alpha_complex_point;

  //Requirements of Alpha_complex_of_molecular_model module
  typedef SBL::CSB::T_Alpha_complex_of_molecular_model<Particle_traits>           Alpha_complex;

  //Requirements of Molecular_structure_classifier module
  typedef SBL::CSB::T_Molecular_model_classifier_for_alpha_complex<Alpha_complex> Molecular_model_classifier;

  //Requirements of Molecular_structure_classifier module
  typedef SBL::CSB::T_Molecular_structure_classifier<Particle_traits,
						     Molecular_model_classifier>  Molecular_structure_classifier;

  //Requirements for Partner_boundaries_module
  typedef SBL::GT::T_Union_of_balls_boundary_3_data_structure<Alpha_complex>     Union_of_balls_boundary_3;

  //Requirements of Partner_shellers_module
  struct Is_in_patch;

  //! @}
  
};//end struct T_Space_filling_model_shelling_diagram_surface_encoding_traits_IGAgW


template <class ParticleTraitsBase, class PartnerLabelsTraits, class MediatorLabelsTraits, class ParticlesBuilder>
struct T_Space_filling_model_shelling_diagram_surface_encoding_traits_IGAgW<ParticleTraitsBase, PartnerLabelsTraits, MediatorLabelsTraits, ParticlesBuilder>::
  Is_in_patch
{
private:
  
  typename PartnerLabelsTraits::Label    m_label;
  
  typename PartnerLabelsTraits::Label    m_label_other;
  
  std::set<typename Molecular_structure_classifier::Particle_handle_with_order> m_interface;

public:

  inline Is_in_patch(Molecular_structure_classifier* classifier = NULL,
		     typename PartnerLabelsTraits::Label label = typename PartnerLabelsTraits::Label(), 
		     typename PartnerLabelsTraits::Label label_other = typename PartnerLabelsTraits::Label())
    : m_label(label),
      m_label_other(label_other)
  {
    if(classifier != NULL)
      this->build(*classifier, label, label_other);
  }

  inline void build(Molecular_structure_classifier& classifier,
		    typename PartnerLabelsTraits::Label label,
		    typename PartnerLabelsTraits::Label label_other)
  {
    // xsm: for all particles, we may use get_particles(Partner_label partner, OutputIterator out)const
    // instead of get_particles_at_interface(...)
    classifier.get_particles_at_interface(label, label_other,
					  std::inserter(this->m_interface, this->m_interface.begin()));
    for(unsigned i = 1; i < MediatorLabelsTraits::get_number_of_primitive_labels(); i++)
      classifier.get_particles_at_interface(label, label_other, typename MediatorLabelsTraits::Label(i),
					    std::inserter(this->m_interface, this->m_interface.begin()));
  }
  
  inline bool operator()(typename Union_of_balls_boundary_3::Face_handle face)const
  {
    return this->m_interface.find(face->get_dual_simplex()) != this->m_interface.end();
  }
  
};//end struct Is_in_patch



///////////////////////////////////////////////////////////////////////////////////////////////////:::
//Input of Alpha_complex_of_molecular_model module
template <class Traits>
struct T_Alpha_complex_input : public SBL::Modules::Module_input
{ 
  typename Traits::File_loader*                             file_loader_ptr;    
  typename Traits::Alpha_complex::Triangulation             triangulation;
  std::list<typename Traits::Particle_traits::Atom>         particles;

  inline T_Alpha_complex_input(typename Traits::File_loader& file_loader)
    : file_loader_ptr(&file_loader)
  {
  }

  inline typename std::list<typename Traits::Particle_traits::Atom>::const_iterator particles_begin(void)const{return this->particles.begin();}

  inline typename std::list<typename Traits::Particle_traits::Atom>::const_iterator particles_end(void)const{return this->particles.end();}

  inline typename Traits::Alpha_complex::Triangulation& get_triangulation(void){return this->triangulation;}
  
  //Before running the module, the input is constructed: at this step, the file loader is assumed to be full of atoms.
  inline void build(void)
  {
    assert(file_loader_ptr != NULL);
    assert(this->file_loader_ptr->get_data().has_model(this->file_loader_ptr->get_model_number()));
    this->triangulation.set_added_radius(this->file_loader_ptr->get_radius_of_water_probe());
    typename Traits::Particles_builder()(this->file_loader_ptr->get_data().get_model(this->file_loader_ptr->get_model_number()),
					 std::back_inserter(this->particles));
  }
};//end struct Module_input

///////////////////////////////////////////////////////////////////////////////////////////////////:::
//Input of  Molecular_structure_classifier module
template <class Traits>
struct T_Structure_classifier_input : public SBL::Modules::Module_input
{
  SBL::Modules::T_Alpha_complex_of_molecular_model_module<T_Alpha_complex_input<Traits>, Traits>* alpha_complex_module_ptr;
  typename Traits::Labels_loader*        labels_loader_ptr;
  inline T_Structure_classifier_input(std::pair<typename Traits::Labels_loader*, SBL::Modules::T_Alpha_complex_of_molecular_model_module<T_Alpha_complex_input<Traits>, Traits>*> entry)
    : alpha_complex_module_ptr(entry.second),
      labels_loader_ptr(entry.first)
  {
    assert(entry.first != NULL && entry.second != NULL);
  }

  inline typename Traits::Alpha_complex& get_model(void) {return this->alpha_complex_module_ptr->get_alpha_complex();}

  inline typename Traits::Labels_loader::Primitive_partner_classifier& get_partner_classifier(void) {return this->labels_loader_ptr->get_partner_classifier();}

  inline typename Traits::Labels_loader::Primitive_mediator_classifier& get_mediator_classifier(void) {return this->labels_loader_ptr->get_mediator_classifier();}

  inline typename Traits::Labels_loader::Primitive_extra_classifier& get_extra_classifier(void) {return this->labels_loader_ptr->get_extra_classifier();}

};//end struct Module_input

///////////////////////////////////////////////////////////////////////////////////////////////////
//Input of Alpha_complex_of_molecular_model module for each partner
template <class Traits>
struct T_Partner_sheller_input : public SBL::Modules::Module_input
{ 
 
  typename Traits::File_loader*                   file_loader_ptr;    
  SBL::Modules::T_Molecular_structure_classifier_module<T_Structure_classifier_input<Traits>, Traits>*          structure_classifier_module_ptr;

  typename Traits::Molecular_structure_classifier::Partner_labels_forest::Root_labels_iterator label_it;
  typename Traits::Molecular_structure_classifier::Partner_labels_forest::Root_labels_iterator label_jt;

  typename Traits::Alpha_complex::Triangulation             triangulation;
  std::list<typename Traits::Particle_traits::Atom>         particles;

  bool is_init;
    
  inline T_Partner_sheller_input(std::pair<typename Traits::File_loader*, SBL::Modules::T_Molecular_structure_classifier_module<T_Structure_classifier_input<Traits>, Traits>*> entry)
    : file_loader_ptr(entry.first),
      structure_classifier_module_ptr(entry.second),
      label_it(),
      label_jt(),
      is_init(false)
  {
  }

  inline typename Traits::Molecular_structure_classifier::Partner_labels_traits::Label get_first_partner_label(void){return *label_it;}

  inline typename Traits::Molecular_structure_classifier::Partner_labels_traits::Label get_second_partner_label(void){return *label_jt;}

  inline typename std::list<typename Traits::Particle_traits::Atom>::const_iterator particles_begin(void){return this->particles.begin();}

  inline typename std::list<typename Traits::Particle_traits::Atom>::const_iterator particles_end(void){return this->particles.end();}

  inline typename Traits::Alpha_complex::Triangulation& get_triangulation(void){return this->triangulation;}

  inline typename Traits::Molecular_structure_classifier& get_structure_classifier(void){return this->structure_classifier_module_ptr->get_classifier();}

  inline unsigned get_number_of_inputs(void)const{
    unsigned n = this->structure_classifier_module_ptr->get_classifier().get_partners_forest().get_number_of_roots();
    return n*(n-1);
  }

  inline std::string get_name(void)const
  {
    return Traits::Molecular_structure_classifier::Partner_labels_traits::to_string(*label_it) + 
      Traits::Molecular_structure_classifier::Partner_labels_traits::to_string(*label_jt);
  }
   

  inline void build(void)
  {
    if(!is_init)
      {
	label_it = this->structure_classifier_module_ptr->get_classifier().get_partners_forest().root_labels_begin();
	label_jt = label_it;
	label_jt++;
	is_init = true;
      }
    else
      {
	label_jt++;
	if(label_jt == this->structure_classifier_module_ptr->get_classifier().get_partners_forest().root_labels_end())
	  {
	    label_jt = this->structure_classifier_module_ptr->get_classifier().get_partners_forest().root_labels_begin();
	    label_it++;
	  }
	else if(label_jt == label_it)
	  label_jt++;
      }
    
    //this->triangulation.clear();
    this->triangulation.set_added_radius(this->file_loader_ptr->get_radius_of_water_probe());
    
    std::vector<typename Traits::Molecular_structure_classifier::Particle_handle> vertices;
    this->structure_classifier_module_ptr->get_classifier().get_particles(*label_it, std::back_inserter(vertices));
    for(unsigned i = 0; i < vertices.size(); i++)
      {
	typename Traits::Alpha_complex::Vertex_handle v = this->triangulation.insert(*vertices[i]);
	if(this->triangulation.is_vertex(v))
	  v->set_partner_label((*vertices[i]).get_partner_label());
	  // v->set_partner_label(*label_it);
      }
  }
  
};//end struct Module_input


#endif
