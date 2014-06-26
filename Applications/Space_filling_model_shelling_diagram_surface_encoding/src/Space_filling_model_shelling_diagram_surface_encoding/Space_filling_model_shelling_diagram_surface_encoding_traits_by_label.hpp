#ifndef _SPACE_FILLING_MODEL_SHELLING_DIAGRAM_SURFACE_ENCODING_TRAITS_BY_LABEL_HPP_
#define _SPACE_FILLING_MODEL_SHELLING_DIAGRAM_SURFACE_ENCODING_TRAITS_BY_LABEL_HPP_

/**
   \file Space_filling_model_shelling_diagram_surface_encoding_traits_by_label.hpp

   \brief Traits class defining the types for encoding the shelling diagram of the binding patch defined by particles' labels.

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

#ifndef _SBL_MODULES_UNION_OF_BALLS_BOUNDARY_3_MODULE_HPP_
#include <SBL/Modules/Union_of_balls_boundary_3_module.hpp>
#endif

#ifndef _SBL_MODULES_UNION_OF_BALLS_BOUNDARY_PATCH_SHELLING_3_MODULE_HPP_
#include <SBL/Modules/Union_of_balls_boundary_patch_shelling_3_module.hpp>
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
struct T_Space_filling_model_shelling_diagram_surface_encoding_traits;

template <class Traits> struct T_Alpha_complex_module;
template <class Traits> struct T_Structure_classifier_module;
template <class Traits> struct T_One_label_alpha_complex_module;
template <class Traits> struct T_Boundary_module;
template <class Traits> struct T_Patch_sheller_module;


/**
   \addPackageComponent{Space_filling_model_shelling_diagram_surface_encoding, T_Space_filling_model_shelling_diagram_surface_encoding_traits
   ,
   Traits class defining the types used in the package,

   \tparam ParticleTraitsBase Traits class defining a particle (see \refPackage{ParticleTraits}).

   \tparam PartnerLabelsTraits Traits class defining the partners' labels (see \refPackage{MolecularSystemLabelsTraits}).
   }
*/
template <class ParticleTraitsBase, class PartnerLabelsTraits, class MediatorLabelsTraits, class ParticlesBuilder>
struct T_Space_filling_model_shelling_diagram_surface_encoding_traits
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
  
};//end struct T_Space_filling_model_shelling_diagram_surface_encoding_traits


template <class ParticleTraitsBase, class PartnerLabelsTraits, class MediatorLabelsTraits, class ParticlesBuilder>
struct T_Space_filling_model_shelling_diagram_surface_encoding_traits<ParticleTraitsBase, PartnerLabelsTraits, MediatorLabelsTraits, ParticlesBuilder>::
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
  
  std::set<typename Alpha_complex::Vertex_handle, Is_less_vertex> m_patch;

public:

  inline Is_in_patch(Molecular_structure_classifier* classifier = NULL,
		     typename PartnerLabelsTraits::Label label = typename PartnerLabelsTraits::Label())
    : m_label(label)
  {
    if(classifier != NULL)
      this->build(*classifier, label);
  }

  // fill this->m_patch with particles having the right label
  inline void build(Molecular_structure_classifier& classifier,
		    typename PartnerLabelsTraits::Label label)
  {
    classifier.get_particles(label,
			     std::inserter(this->m_patch, this->m_patch.begin()));
    // DEBUG
    /*
    for (typename std::set<typename Alpha_complex::Vertex_handle, Is_less_vertex>::iterator it = this->m_patch.begin();
	 it != this->m_patch.end(); ++it)
      std::cerr << (*it)->atom_serial_number()  << ", ";
    std::cerr << std::endl;
    */
  }
  
  // check whether the vertex (always a particle here) is in the patch
  inline bool operator()(typename Union_of_balls_boundary_3::Face_handle face)const
  {    
    return this->m_patch.find(face->get_dual_simplex()) != this->m_patch.end();
  }
  
};//end struct Is_in_patch



///////////////////////////////////////////////////////////////////////////////////////////////////:::
//Input of Alpha_complex_of_molecular_model module
template <class Traits>
struct T_Alpha_complex_module : public SBL::Modules::T_Alpha_complex_of_molecular_model_module<Traits>
{ 
  struct Module_input : public SBL::Modules::T_Alpha_complex_of_molecular_model_module<Traits>::Module_input
  {

    //Attributes of the module input: 
    //-- Base::particles
    //-- Base::triangulation

    typedef typename SBL::Modules::T_Alpha_complex_of_molecular_model_module<Traits>::Module_input Base;
    typename Traits::File_loader*                             file_loader_ptr;    

    inline Module_input(typename Traits::File_loader& file_loader)
      : Base(),
	file_loader_ptr(&file_loader)
    {
    }
    
    //Before running the module, the input is constructed: at this step, the file loader is assumed to be full of atoms.
    inline void build(void)
    {
      assert(file_loader_ptr != NULL);
      assert(this->file_loader_ptr->get_data().has_model(this->file_loader_ptr->get_model_number()));
      typename Traits::Particles_builder()(this->file_loader_ptr->get_data().get_model(this->file_loader_ptr->get_model_number()),
					   std::back_inserter(Base::particles));
      Base::triangulation.set_added_radius(this->file_loader_ptr->get_radius_of_water_probe());
    }
  };//end struct Module_input
};


///////////////////////////////////////////////////////////////////////////////////////////////////:::
//Input of  Molecular_structure_classifier module
template <class Traits>
struct T_Structure_classifier_module : public SBL::Modules::T_Molecular_structure_classifier_module<Traits>
{
  struct Module_input : public SBL::Modules::T_Molecular_structure_classifier_module<Traits>::Module_input
  {

    //Attributes of the module input: 
    //-- Base::partner_classifier
    //-- Base::mediator_classifier
    //-- Base::extra_classifier
    //-- Base::model

    typedef typename SBL::Modules::T_Molecular_structure_classifier_module<Traits>::Module_input Base;
    T_Alpha_complex_module<Traits>* alpha_complex_module_ptr;
    typename Traits::Labels_loader*        labels_loader_ptr;
    inline Module_input(std::pair<typename Traits::Labels_loader*, T_Alpha_complex_module<Traits>*> entry)
      : Base(),
	alpha_complex_module_ptr(entry.second),
	labels_loader_ptr(entry.first)
    {
      assert(entry.first != NULL && entry.second != NULL);
    }
    inline void build(void)
    {
      Base::partner_classifier = &this->labels_loader_ptr->get_partner_classifier();
      Base::mediator_classifier = &this->labels_loader_ptr->get_mediator_classifier();
      Base::extra_classifier = &this->labels_loader_ptr->get_extra_classifier();
      Base::model = &this->alpha_complex_module_ptr->get_alpha_complex();
    }
  };//end struct Module_input
};


///////////////////////////////////////////////////////////////////////////////////////////////////
//Input of Alpha_complex_of_molecular_model module for one label
template <class Traits>
struct T_One_label_alpha_complex_module : public SBL::Modules::T_Alpha_complex_of_molecular_model_module<Traits>
{ 
  struct Module_input : public  SBL::Modules::T_Alpha_complex_of_molecular_model_module<Traits>::Module_input
  {
    typedef typename SBL::Modules::T_Alpha_complex_of_molecular_model_module<Traits>::Module_input Base;
    typename Traits::File_loader*                   file_loader_ptr;    
    T_Structure_classifier_module<Traits>* structure_classifier_module_ptr;
    
    inline Module_input(std::pair<typename Traits::File_loader*, 
			T_Structure_classifier_module<Traits>*> entry)
      : Base(),
	file_loader_ptr(entry.first),
	structure_classifier_module_ptr(entry.second)
    {
    }
    
  // private

  //   //for individual inputs
  //   template <class Label, class InputIterator, class FT>
  //   inline Module_input(Label label, InputIterator begin, InputIterator end, const FT& radius)
  //     : Base(),
  // 	file_loader_ptr(NULL),
  // 	structure_classifier_module_ptr(NULL)
  //   {
  //     Base::triangulation.set_added_radius(radius);
  //     for(InputIterator it = begin; it != end; it++)
  // 	{
  // 	  typename Traits::Alpha_complex::Vertex_handle 
  // 	    v = Base::triangulation.insert(*it);
  // 	  // DEBUG
  // 	  // std::cerr << v->atom_serial_number() << std::endl;
  // 	  if(Base::triangulation.is_vertex(v)){
  // 	    v->set_partner_label(label);
  // 	  }
  // 	}
  //   }
    
  public:

    inline void build( void)
    { 
      std::vector<typename Traits::Alpha_complex::Vertex_handle> particles;
      this->structure_classifier_module_ptr->get_classifier().get_particles(Traits::Partner_labels_traits::IG_LABEL,
									    std::back_inserter(particles));
      Base::triangulation.set_added_radius(this->file_loader_ptr->get_radius_of_water_probe());
      for(unsigned i = 0; i < particles.size(); i++)
  	{
  	  typename Traits::Alpha_complex::Vertex_handle
  	    v = Base::triangulation.insert(*particles[i]);
  	  // DEBUG
  	  // std::cerr << v->atom_serial_number() << std::endl;
  	  if(Base::triangulation.is_vertex(v)){
  	    v->set_partner_label(Traits::Partner_labels_traits::IG_LABEL);
  	  }
	}
      
      // DEBUG
      //std::cerr << particles.size() << std::endl;
    }


    /*
    template <class OutputIterator>
    inline OutputIterator build(OutputIterator out)
    { 
      std::cerr << "Entered" << std::endl;	    
      std::vector<typename Traits::Alpha_complex::Vertex_handle> particles;
      this->structure_classifier_module_ptr->get_classifier().get_particles(Traits::Partner_labels_traits::IG_LABEL,
									    std::back_inserter(particles));
      *out = std::make_pair(Traits::Partner_labels_traits::to_string(Traits::Partner_labels_traits::IG_LABEL),
			    Module_input(Traits::Partner_labels_traits::IG_LABEL, 
					 boost::make_indirect_iterator(particles.begin()),
					 boost::make_indirect_iterator(particles.end()), 
					 this->file_loader_ptr->get_radius_of_water_probe()));
      std::cerr << particles.size() << std::endl;
      return out;
    } */
  };//end struct Module_input
};

///////////////////////////////////////////////////////////////////////////////////////////////////:::
//Input of  Union_of_balls_boundary_3_module for each partner
template <class Traits>
struct T_Boundary_module : public SBL::Modules::T_Union_of_balls_boundary_3_module<Traits>
{
  struct Module_input : public SBL::Modules::T_Union_of_balls_boundary_3_module<Traits>::Module_input
  {

    //Attributes of the module input: 
    //-- Base::alpha_complex

    typedef typename SBL::Modules::T_Union_of_balls_boundary_3_module<Traits>::Module_input Base;
    T_One_label_alpha_complex_module<Traits>* one_label_alpha_complex_module_ptr;
    
    inline Module_input(T_One_label_alpha_complex_module<Traits>& one_label_alpha_complex_module)
      : Base(),
	one_label_alpha_complex_module_ptr(&one_label_alpha_complex_module)
    {
    }

  public:
    
    inline void build(void)
    {
      //Base::alpha_complex = &one_label_alpha_complex_module_ptr->get_ith_module(0).get_alpha_complex();
      Base::alpha_complex = &one_label_alpha_complex_module_ptr->get_alpha_complex();
    }
  };//end struct Module_input
};
/*
///////////////////////////////////////////////////////////////////////////////////////////////////:::
//Input of  Union_of_balls_boundary_3_module for each partner
template <class Traits>
struct T_Boundary_module : public SBL::Modules::T_Union_of_balls_boundary_3_module<Traits>
{
  struct Module_input : public SBL::Modules::T_Union_of_balls_boundary_3_module<Traits>::Module_input
  {

    //Attributes of the module input: 
    //-- Base::alpha_complex

    typedef typename SBL::Modules::T_Union_of_balls_boundary_3_module<Traits>::Module_input Base;
    T_Alpha_complex_module<Traits>* alpha_complex_module_ptr;
    
    inline Module_input(T_Alpha_complex_module<Traits>& alpha_complex_module)
      : Base(),
	alpha_complex_module_ptr(&alpha_complex_module)
    {
    }

  public:
    
    inline void build(void)
    {
      Base::alpha_complex = &alpha_complex_module_ptr->get_alpha_complex();
    }
  };//end struct Module_input
};
*/


///////////////////////////////////////////////////////////////////////////////////////////////////:::
//Input of Union_of_balls_boundary_patch_shelling_3 module  for each partner
template <class Traits>
struct T_Patch_sheller_module : public SBL::Modules::T_Union_of_balls_boundary_patch_shelling_3_module<Traits>
{
  struct Module_input : public  SBL::Modules::T_Union_of_balls_boundary_patch_shelling_3_module<Traits>::Module_input
  {
    //Attributes of the module input: 
    //-- Base::is_in_patch
    //-- Base::boundary

    typedef typename SBL::Modules::T_Union_of_balls_boundary_patch_shelling_3_module<Traits>::Module_input Base;
    T_Structure_classifier_module<Traits>* structure_classifier_module_ptr;
    T_Boundary_module<Traits>* boundary_module_ptr;
    typename Traits::Partner_labels_traits::Label label;

    inline Module_input
    (typename Traits::Partner_labels_traits::Label l, T_Structure_classifier_module<Traits>* classifier_module, T_Boundary_module<Traits>* boundary_module)
      : Base(),
	boundary_module_ptr(boundary_module),
	structure_classifier_module_ptr(classifier_module),
	label(l)
    {
    }

  private:

    // private constructor, called by build(OutputIterator) once the members have been initialized by the public
    // constructor
    inline Module_input
    (typename Traits::Partner_labels_traits::Label l, typename  Traits::Molecular_structure_classifier& classifier, typename Traits::Union_of_balls_boundary_3& boundary)
      : Base(),
	boundary_module_ptr(NULL),
	structure_classifier_module_ptr(NULL)
    {
      Base::is_in_patch.build(classifier, l);
      Base::boundary = &boundary;
    }

  public:

    // prepare multiple inputs to be processed
    template <class OutputIterator> 
    OutputIterator build(OutputIterator out)
    {
      *out = std::make_pair("IG_LABEL", Module_input(Traits::Partner_labels_traits::IG_LABEL, 
						     this->structure_classifier_module_ptr->get_classifier(),
						     this->boundary_module_ptr->get_boundary() ));
      *out = std::make_pair("H_CDR", Module_input(Traits::Partner_labels_traits::H_CDR_LABEL, 
						  this->structure_classifier_module_ptr->get_classifier(),
						  this->boundary_module_ptr->get_boundary() ));
      *out = std::make_pair("L_CDR", Module_input(Traits::Partner_labels_traits::L_CDR_LABEL, 
						  this->structure_classifier_module_ptr->get_classifier(),
						  this->boundary_module_ptr->get_boundary() ));
      *out = std::make_pair("H_CDR1", Module_input(Traits::Partner_labels_traits::H_CDR1_LABEL, 
						   this->structure_classifier_module_ptr->get_classifier(),
						   this->boundary_module_ptr->get_boundary() ));
      *out = std::make_pair("H_CDR2", Module_input(Traits::Partner_labels_traits::H_CDR2_LABEL, 
						   this->structure_classifier_module_ptr->get_classifier(),
						   this->boundary_module_ptr->get_boundary() ));
      *out = std::make_pair("H_CDR3", Module_input(Traits::Partner_labels_traits::H_CDR3_LABEL, 
						   this->structure_classifier_module_ptr->get_classifier(),
						   this->boundary_module_ptr->get_boundary() ));
      *out = std::make_pair("L_CDR1", Module_input(Traits::Partner_labels_traits::L_CDR1_LABEL, 
						   this->structure_classifier_module_ptr->get_classifier(),
						   this->boundary_module_ptr->get_boundary() ));
      *out = std::make_pair("L_CDR2", Module_input(Traits::Partner_labels_traits::L_CDR2_LABEL, 
						   this->structure_classifier_module_ptr->get_classifier(),
						   this->boundary_module_ptr->get_boundary()));
      *out = std::make_pair("L_CDR3", Module_input(Traits::Partner_labels_traits::L_CDR3_LABEL, 
						   this->structure_classifier_module_ptr->get_classifier(),
						   this->boundary_module_ptr->get_boundary() ));
      return out;
    }
  };//end struct Module_input
};

/*
// definition of One_label_alpha_complex_module
template <class Traits>
struct T_One_label_alpha_complex_module : public SBL::Modules::T_Module_multiple_base<T_One_label_alpha_complex_module<Traits> >
{
  inline T_One_label_alpha_complex_module(void) :
    SBL::Modules::T_Module_multiple_base<T_One_label_alpha_complex_module<Traits> >(T_One_label_alpha_complex_module<Traits>()) 
  {
  }
};
*/
#endif
