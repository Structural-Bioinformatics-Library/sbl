#ifndef _SPACE_FILLING_MODEL_PACKING_TRAITS_HPP_
#define _SPACE_FILLING_MODEL_PACKING_TRAITS_HPP_

/**
\file Space_filling_model_packing_traits.hpp

   \brief Instantiations of the types in Core with types in Models for using Space_filling_model_packing.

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

#ifndef _SBL_MODULES_UNION_OF_BALLS_SURFACE_VOLUME_3_MODULE_HPP_
#include <SBL/Modules/Union_of_balls_surface_volume_3_module.hpp>
#endif

#ifndef _SBL_MODULES_MOLECULAR_STRUCTURE_CLASSIFIER_MODULE_HPP_
#include <SBL/Modules/Molecular_structure_classifier_module.hpp>
#endif

#ifndef _PARTNER_SHELLER_MODULE_HPP_
#include "Partner_sheller_module.hpp"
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
struct T_Space_filling_model_packing_traits;


template <class Traits> struct T_Alpha_complex_input;
template <class Traits> struct T_Volume_input;
template <class Traits> struct T_Structure_classifier_input;
template <class Traits> struct T_Partner_sheller_input;

template <class Traits> struct T_Packing_particle_oserialization;
template <class Traits> struct T_Packing_oserialization;

/**
   \addPackageComponent{Space_filling_model_packing, T_Space_filling_model_packing_traits
   ,
   Traits class defining the types used in the package,

   \tparam PartnerLabelsTraits Traits class defining the partners' labels (see \refPackage{MolecularSystemLabelsTraits}).
 }
*/
template <class ParticleTraitsBase, class PartnerLabelsTraits, class MediatorLabelsTraits, class ParticlesBuilder>
struct T_Space_filling_model_packing_traits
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
    
};//end struct T_Space_filling_model_packing_traits

//Implementation

template <class ParticleTraitsBase, class PartnerLabelsTraits, class MediatorLabelsTraits, class ParticlesBuilder>
struct T_Space_filling_model_packing_traits<ParticleTraitsBase, PartnerLabelsTraits, MediatorLabelsTraits, ParticlesBuilder>::
  Is_in_patch
{
private:

  //compare the particles rather than the handles
  struct Is_less_vertex
  {
    inline bool operator()(typename Alpha_complex::Vertex_handle u, typename Alpha_complex::Vertex_handle v)const
    {
      return *u < *v;
    }
  };
  
  typename PartnerLabelsTraits::Label    m_label;
  
  typename PartnerLabelsTraits::Label    m_label_other;
  
  std::set<typename Alpha_complex::Vertex_handle, Is_less_vertex> m_interface;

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
//Input of  Volume module
template <class Traits>
struct T_Volume_input : public SBL::Modules::Module_input
{
  SBL::Modules::T_Alpha_complex_of_molecular_model_module<T_Alpha_complex_input<Traits>, Traits>* alpha_complex_module_ptr;
  inline T_Volume_input( SBL::Modules::T_Alpha_complex_of_molecular_model_module<T_Alpha_complex_input<Traits>, Traits>& alpha_complex_module)
    : alpha_complex_module_ptr(&alpha_complex_module)
  {
  }
  inline typename Traits::Alpha_complex& get_volume_input(void){return alpha_complex_module_ptr->get_alpha_complex();}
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
    
  inline T_Partner_sheller_input(std::pair<typename Traits::File_loader*, SBL::Modules::T_Molecular_structure_classifier_module<T_Structure_classifier_input<Traits>, Traits>*> entry)
    : file_loader_ptr(entry.first),
      structure_classifier_module_ptr(entry.second),
      label_it(),
      label_jt()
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
    return n*(n-1)/2;
  }

  inline std::string get_name(void)const
  {
    return Traits::Molecular_structure_classifier::Partner_labels_traits::to_string(*label_it) + Traits::Molecular_structure_classifier::Partner_labels_traits::to_string(*label_jt);
  }
   

  inline void build(void)
  {
    if(label_it == typename Traits::Molecular_structure_classifier::Partner_labels_forest::Root_labels_iterator())
      label_it = this->structure_classifier_module_ptr->get_classifier().get_partners_forest().root_labels_begin();

    if(label_jt == typename Traits::Molecular_structure_classifier::Partner_labels_forest::Root_labels_iterator())
      label_jt = label_it;

    label_jt++;
    if(label_jt == this->structure_classifier_module_ptr->get_classifier().get_partners_forest().root_labels_end())
      {
	label_it++;
	label_jt = label_it;
	label_jt++;
      }
      
    this->triangulation.clear();
    this->triangulation.set_added_radius(this->file_loader_ptr->get_radius_of_water_probe());
      
    std::vector<typename Traits::Molecular_structure_classifier::Particle_handle> vertices;
    this->structure_classifier_module_ptr->get_classifier().get_particles(*label_it, std::back_inserter(vertices));
    for(unsigned i = 0; i < vertices.size(); i++)
      {
	typename Traits::Alpha_complex::Vertex_handle v = this->triangulation.insert(*vertices[i]);
	if(this->triangulation.is_vertex(v))
	  v->set_partner_label(*label_it);
      }
  }
    
};//end struct Module_input




///////////////////////////////////////////////////////////////////////////////////////////////////
//Serialization Output
template <class Traits>
class T_Packing_particle_oserialization
{
  typename Traits::Alpha_complex::Vertex_handle m_vertex;
  double                                        m_volume; 
  double                                        m_radius;
  unsigned                                      m_shelling;

public:

  inline T_Packing_particle_oserialization(typename Traits::Alpha_complex::Vertex_handle vertex, double volume, unsigned shelling)
    : m_vertex(vertex),
      m_volume(volume),
      m_shelling(shelling),
      m_radius(CGAL::sqrt(CGAL::to_double(vertex->point().weight())))
  {
  }

  friend class boost::serialization::access;

  template <class Archive>
  void save(Archive& ar, const unsigned BOOST_PFTO int version)const
  {
    ar & boost::serialization::make_nvp("particle", *this->m_vertex);
    ar & boost::serialization::make_nvp("volume", this->m_volume);
    double d = this->m_volume / (4./3.*CGAL_PI*this->m_radius*this->m_radius*this->m_radius);
    ar & boost::serialization::make_nvp("volume_ratio", d);
    ar & boost::serialization::make_nvp("shelling_order", this->m_shelling);
  }

  template <class Archive>
  void load(Archive& ar, const unsigned BOOST_PFTO int version)
  {
    assert(false);
  }

  BOOST_SERIALIZATION_SPLIT_MEMBER();

};//end class Packing_particle_oserialization

template <class Traits>
class T_Packing_oserialization
{
  typedef typename SBL::Modules::T_Partner_sheller_module<T_Partner_sheller_input<Traits>, Traits>::Sheller_module Packing_module;

  Packing_module* m_packing;
  SBL::Modules::T_Union_of_balls_surface_volume_3_module<T_Volume_input<Traits>, Traits>*          m_volume;

public:

  inline T_Packing_oserialization(Packing_module& packing, SBL::Modules::T_Union_of_balls_surface_volume_3_module<T_Volume_input<Traits>, Traits>& volume)
    : m_packing(&packing),
      m_volume(&volume)
  {

  }

  friend class boost::serialization::access;

  template <class Archive>
  void save(Archive& ar, const unsigned BOOST_PFTO int version)const
  {
    for(typename Packing_module::Ball_shelling_forest::Shells_iterator it = this->m_packing->get_ball_shelling_forest().shells_begin(); 
	it != this->m_packing->get_ball_shelling_forest().shells_end(); it++)
      for(typename Packing_module::Ball_shelling_forest::Cells_of_shell_iterator jt = this->m_packing->get_ball_shelling_forest().cells_begin(*it); 
	  jt != this->m_packing->get_ball_shelling_forest().cells_end(*it); jt++)
	{
	  double d;
	  if(this->m_volume->get_surface_volume().inexact == NULL)
	    d = CGAL::to_double(this->m_volume->get_surface_volume().exact->volume(**jt));
	  else
	    d = CGAL::to_double(this->m_volume->get_surface_volume().inexact->volume(**jt));
	  unsigned i = this->m_packing->get_ball_shelling_forest().get_shelling_order_of_shell(*it);
	  T_Packing_particle_oserialization<Traits> ppo(**jt, d, i);
	  ar << boost::serialization::make_nvp("particle_packing", ppo);
	}
  }
  
  template <class Archive>
  void load(Archive& ar, const unsigned BOOST_PFTO int version)
  {
    assert(false);
  }
  
  BOOST_SERIALIZATION_SPLIT_MEMBER();
  
};//end class Packing_oserialization



#endif
