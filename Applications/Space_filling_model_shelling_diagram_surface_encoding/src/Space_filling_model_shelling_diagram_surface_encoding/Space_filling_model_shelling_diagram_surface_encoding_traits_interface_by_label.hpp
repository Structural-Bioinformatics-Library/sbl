#ifndef _SPACE_FILLING_MODEL_SHELLING_DIAGRAM_SURFACE_ENCODING_TRAITS_HPP_
#define _SPACE_FILLING_MODEL_SHELLING_DIAGRAM_SURFACE_ENCODING_TRAITS_HPP_

/**
   \file Space_filling_model_shelling_diagram_surface_encoding_traits_interface_by_label.hpp

   \brief Traits class defining the types for encoding the shelling diagram of the binding patches comprising atoms having a given label at the interface between two partners.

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
template <class Traits> struct T_Partner_alpha_complex_module;
template <class Traits> struct T_Partner_alpha_complexes_module;
template <class Traits> struct T_Partner_boundary_module;
template <class Traits> struct T_Partner_boundaries_module;
template <class Traits> struct T_Partner_sheller_module;
template <class Traits> struct T_Partner_shellers_module;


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
  
  typename PartnerLabelsTraits::Label    m_label_other;
  
  // selected particles (at interface with a given label)
  std::set<typename Alpha_complex::Vertex_handle, Is_less_vertex> m_interface_with_label;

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
    std::set<typename Alpha_complex::Vertex_handle, Is_less_vertex> particles_at_interface;
    std::set<typename Alpha_complex::Vertex_handle, Is_less_vertex> particles_with_label;

    // particles at a bicolor interface
    classifier.get_particles_at_interface(label, label_other,
					  std::inserter(particles_at_interface, particles_at_interface.begin()));
    // particles at a mediated interface
    for(unsigned i = 1; i < MediatorLabelsTraits::get_number_of_primitive_labels(); i++)
      classifier.get_particles_at_interface(label, label_other, typename MediatorLabelsTraits::Label(i),
					    std::inserter(particles_at_interface, particles_at_interface.begin()));
    // particles with a given label
    classifier.get_particles(label, std::inserter(particles_with_label, particles_with_label.begin()));
     
    // both: particles at tricolor interface with a given label.
    std::set_intersection(particles_at_interface.begin(), particles_at_interface.end(),
			  particles_with_label.begin(), particles_with_label.end(),
			  std::inserter(this->m_interface_with_label, this->m_interface_with_label.begin()));

    // DEBUG
    /*
    for (typename std::set<typename Alpha_complex::Vertex_handle, Is_less_vertex>::iterator it = this->m_interface.begin();
	 it != this->m_interface.end(); ++it)
      std::cerr << (*it)->atom_serial_number()  << ", ";
    std::cerr << std::endl;
    */
  }
  
  // check if a given particle is in the list of selected particles
  inline bool operator()(typename Union_of_balls_boundary_3::Face_handle face)const
  {
    // DEBUG
    // std::cerr << face->get_dual_simplex()->atom_serial_number() << std::endl;
    return this->m_interface_with_label.find(face->get_dual_simplex()) != this->m_interface_with_label.end();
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
//Input of Alpha_complex_of_molecular_model module for each partner
template <class Traits>
struct T_Partner_alpha_complex_module : public SBL::Modules::T_Alpha_complex_of_molecular_model_module<Traits>
{ 
  struct Module_input : public  SBL::Modules::T_Alpha_complex_of_molecular_model_module<Traits>::Module_input
  {
    typedef typename SBL::Modules::T_Alpha_complex_of_molecular_model_module<Traits>::Module_input Base;
    typename Traits::File_loader*                   file_loader_ptr;    
    T_Structure_classifier_module<Traits>* structure_classifier_module_ptr;
    
    inline Module_input(std::pair<typename Traits::File_loader*, T_Structure_classifier_module<Traits>*> entry)
      : Base(),
	file_loader_ptr(entry.first),
	structure_classifier_module_ptr(entry.second)
    {
    }
    
  private:

    //for individual inputs
    template <class Label, class InputIterator, class FT>
    inline Module_input(Label label, InputIterator begin, InputIterator end, const FT& radius)
      : Base(),
	file_loader_ptr(NULL),
	structure_classifier_module_ptr(NULL)
    {
      Base::triangulation.set_added_radius(radius);
      for(InputIterator it = begin; it != end; it++)
	{
	  typename Traits::Alpha_complex::Vertex_handle 
	    v = Base::triangulation.insert(*it);
	  if(Base::triangulation.is_vertex(v))
	    v->set_partner_label(label);
	}
    }
    
    
  public:

    template <class OutputIterator>
    inline OutputIterator build(OutputIterator out)
    { 
      std::vector<typename Traits::Alpha_complex::Vertex_handle> particles;
      this->structure_classifier_module_ptr->get_classifier().get_particles(Traits::Partner_labels_traits::IG_LABEL,
									    std::back_inserter(particles));
      *out = std::make_pair(Traits::Partner_labels_traits::to_string(Traits::Partner_labels_traits::IG_LABEL),
			    Module_input(Traits::Partner_labels_traits::IG_LABEL, 
					 boost::make_indirect_iterator(particles.begin()),
					 boost::make_indirect_iterator(particles.end()), 
					 this->file_loader_ptr->get_radius_of_water_probe()));
      particles.clear();
      this->structure_classifier_module_ptr->get_classifier().get_particles(Traits::Partner_labels_traits::AG_LABEL,
									    std::back_inserter(particles));
      *out = std::make_pair(Traits::Partner_labels_traits::to_string(Traits::Partner_labels_traits::AG_LABEL),
			    Module_input(Traits::Partner_labels_traits::AG_LABEL, 
					 boost::make_indirect_iterator(particles.begin()),
					 boost::make_indirect_iterator(particles.end()), 
					 this->file_loader_ptr->get_radius_of_water_probe()));      
      return out;
    }
    

    /*
    template <class OutputIterator>
    inline OutputIterator build(OutputIterator out)
    {
      //build the alpha-complex of each partner's label
      for(typename Traits::Molecular_structure_classifier::Partner_labels_forest::Labels_iterator
	    it = this->structure_classifier_module_ptr->get_classifier().get_partners_forest().labels_begin();
	  it != this->structure_classifier_module_ptr->get_classifier().get_partners_forest().labels_end(); it++)
	{
	  std::vector<typename Traits::Alpha_complex::Vertex_handle> particles;
	  this->structure_classifier_module_ptr->get_classifier().get_particles(*it, std::back_inserter(particles));
	  *out = std::make_pair(Traits::Partner_labels_traits::to_string(*it),
				Module_input(*it, boost::make_indirect_iterator(particles.begin()),
					     boost::make_indirect_iterator(particles.end()), 
					     this->file_loader_ptr->get_radius_of_water_probe()));
	}
      return out;
    } 
    */   
  };//end struct Module_input
};

///////////////////////////////////////////////////////////////////////////////////////////////////:::
//Input of  Union_of_balls_boundary_3_module for each partner
template <class Traits>
struct T_Partner_boundary_module : public SBL::Modules::T_Union_of_balls_boundary_3_module<Traits>
{
  struct Module_input : public SBL::Modules::T_Union_of_balls_boundary_3_module<Traits>::Module_input
  {
    typedef typename SBL::Modules::T_Union_of_balls_boundary_3_module<Traits>::Module_input Base;
    T_Partner_alpha_complexes_module<Traits>* alpha_complex_modules_ptr;
    
    inline Module_input(T_Partner_alpha_complexes_module<Traits>& alpha_complex_modules)
      : Base(),
	alpha_complex_modules_ptr(&alpha_complex_modules)
    {
    }

  private:

    //for individual inputs
    template <class AlphaComplex>
    inline Module_input(AlphaComplex& alpha_complex)
      : Base(),
	alpha_complex_modules_ptr(NULL)
    {
      Base::alpha_complex = &alpha_complex;
    }

  public:
    
    template <class OutputIterator>
    inline OutputIterator build(OutputIterator out)
    {
      //build the boundaries for each partner's label
      for(unsigned i = 0; i < this->alpha_complex_modules_ptr->get_number_of_modules(); i++)
	*out = std::make_pair(this->alpha_complex_modules_ptr->get_ith_name(i), 
			      Module_input(this->alpha_complex_modules_ptr->get_ith_module(i).get_alpha_complex()));
      
      return out;
    }
  };//end struct Module_input
};



///////////////////////////////////////////////////////////////////////////////////////////////////:::
//Input of Union_of_balls_boundary_patch_shelling_3 module  for each partner
template <class Traits>
struct T_Partner_sheller_module : public SBL::Modules::T_Union_of_balls_boundary_patch_shelling_3_module<Traits>
{
  struct Module_input : public  SBL::Modules::T_Union_of_balls_boundary_patch_shelling_3_module<Traits>::Module_input
  {
    typedef typename SBL::Modules::T_Union_of_balls_boundary_patch_shelling_3_module<Traits>::Module_input Base;
    T_Structure_classifier_module<Traits>* structure_classifier_module_ptr;
    T_Partner_boundaries_module<Traits>* boundary_modules_ptr;
    
    inline Module_input
    (std::pair<T_Structure_classifier_module<Traits>*, T_Partner_boundaries_module<Traits>*> entry)
      : Base(),
	boundary_modules_ptr(entry.second),
	structure_classifier_module_ptr(entry.first)
    {
    }
    
  private:

    //for individual inputs
    template <class Label, class StructureClassifier, class Boundary>
    inline Module_input(Label label_1, Label label_2, StructureClassifier& classifier, Boundary& boundary)
      : Base(),
	boundary_modules_ptr(NULL),
	structure_classifier_module_ptr(NULL)
    {
      Base::is_in_patch.build(classifier, label_1, label_2);
      Base::boundary = &boundary;
    }

  public:
    
    template <class OutputIterator>
    inline OutputIterator build(OutputIterator out)
    {
      std::map<typename Traits::Partner_labels_traits::Label, typename Traits::Union_of_balls_boundary_3*> boundaries;
      for(unsigned i = 0; i < this->boundary_modules_ptr->get_number_of_modules(); i++)
	boundaries.insert(std::make_pair(this->boundary_modules_ptr->get_ith_module(i).get_boundary().faces_begin()->get_dual_simplex()->get_partner_label(),
					 &this->boundary_modules_ptr->get_ith_module(i).get_boundary()));
            
      *out = std::make_pair("AgH_CDR", Module_input(Traits::Partner_labels_traits::H_CDR_LABEL, 
						    Traits::Partner_labels_traits::AG_LABEL,
						    this->structure_classifier_module_ptr->get_classifier(),
						    *boundaries[Traits::Partner_labels_traits::IG_LABEL]));	
      /*
      *out = std::make_pair("L_CDR", Module_input(Traits::Partner_labels_traits::L_CDR_LABEL, 
						  this->structure_classifier_module_ptr->get_classifier(),
						  this->boundary_module_ptr->get_boundary() ));
      *out = std::make_pair("H_CDR1", Module_input(Traits::Partner_labels_traits::H_CDR1_LABEL, 
						   this->structure_classifier_module_ptr->get_classifier(),
						   this->boundary_module_ptr->get_boundary() ));
      *out = std::make_pair("H_CDR2", Module_input( Traits::Partner_labels_traits::H_CDR2_LABEL, 
						   this->structure_classifier_module_ptr->get_classifier(),
						   this->boundary_module_ptr->get_boundary() ));
      *out = std::make_pair("H_CDR3", Module_input( Traits::Partner_labels_traits::H_CDR3_LABEL, 
						   this->structure_classifier_module_ptr->get_classifier(),
						   this->boundary_module_ptr->get_boundary() ));
      *out = std::make_pair("L_CDR1", Module_input( Traits::Partner_labels_traits::L_CDR1_LABEL, 
						   this->structure_classifier_module_ptr->get_classifier(),
						   this->boundary_module_ptr->get_boundary() ));
      *out = std::make_pair("L_CDR2", Module_input( Traits::Partner_labels_traits::L_CDR2_LABEL, 
						   this->structure_classifier_module_ptr->get_classifier(),
						   this->boundary_module_ptr->get_boundary()));
      *out = std::make_pair("L_CDR3", Module_input( Traits::Partner_labels_traits::L_CDR3_LABEL, 
						   this->structure_classifier_module_ptr->get_classifier(),
						   this->boundary_module_ptr->get_boundary() ));
      */
      /*
      //Build the predicates for each possible interface, and associates a name
      for(typename Traits::Molecular_structure_classifier::Partner_labels_forest::Labels_iterator
	    it = this->structure_classifier_module_ptr->get_classifier().get_partners_forest().labels_begin();
	  it != this->structure_classifier_module_ptr->get_classifier().get_partners_forest().labels_end(); it++)
	{
	  for(typename Traits::Molecular_structure_classifier::Partner_labels_forest::Labels_iterator
		jt = it;
	      jt != this->structure_classifier_module_ptr->get_classifier().get_partners_forest().labels_end(); jt++)
	    if(jt != it && 
	       !this->structure_classifier_module_ptr->get_classifier().get_partners_forest().is_ancestor(*it, *jt) &&
	       !this->structure_classifier_module_ptr->get_classifier().get_partners_forest().is_ancestor(*jt, *it))
	      {
		std::string name_A = Traits::Partner_labels_traits::to_string(*it) + "_at_interface_with_" + Traits::Partner_labels_traits::to_string(*jt);
		*out = std::make_pair(name_A, 
				      Module_input(*it, *jt, this->structure_classifier_module_ptr->get_classifier(), *boundaries[*it]));
	      
		std::string name_B = Traits::Partner_labels_traits::to_string(*jt) + "_at_interface_with_" + Traits::Partner_labels_traits::to_string(*it);
		*out = std::make_pair(name_B, 
				      Module_input(*jt, *it, this->structure_classifier_module_ptr->get_classifier(), *boundaries[*jt]));
	      }
	}
      */
    
      return out;
      
    }
  };//end struct Module_input
};


///////////////////////////////////////////////////////////////////////////////////////////////////:::
//Duplicating the modules for each partner
template <class Traits>
struct T_Partner_alpha_complexes_module : public SBL::Modules::T_Module_multiple_base<T_Partner_alpha_complex_module<Traits> >
{
  inline T_Partner_alpha_complexes_module(void) :
    SBL::Modules::T_Module_multiple_base<T_Partner_alpha_complex_module<Traits> >(T_Partner_alpha_complex_module<Traits>()) 
  {
  }
};
template <class Traits>
struct T_Partner_boundaries_module : public SBL::Modules::T_Module_multiple_base<T_Partner_boundary_module<Traits> >
{
};

template <class Traits>
struct T_Partner_shellers_module : public SBL::Modules::T_Module_multiple_base<T_Partner_sheller_module<Traits> >
{
};

#endif
