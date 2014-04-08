#ifndef _INTERVOR_TRAITS_HPP_
#define _INTERVOR_TRAITS_HPP_

/**
\file Intervor_traits.hpp

\brief Instantiations of the types in Core with types in Models for Intervor.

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

//Classifier
 
#ifndef _SBL_CSB_MOLECULAR_MODEL_CLASSIFIER_FOR_ALPHA_COMPLEX_HPP_
#include <SBL/CSB/Molecular_model_classifier_for_alpha_complex.hpp>
#endif

#ifndef _SBL_CSB_MOLECULAR_STRUCTURE_CLASSIFIER_HPP_
#include <SBL/CSB/Molecular_structure_classifier.hpp>
#endif
 
#ifndef _SBL_CSB_MOLECULAR_INTERFACE_BUILDER_HPP_
#include <SBL/CSB/Molecular_interface_builder.hpp>
#endif

//Shelling order

#ifndef _SBL_CADS_CELL_COMPLEX_SHELLING_DIAGRAM_HPP_
#include <SBL/CADS/Cell_complex_shelling_diagram.hpp>
#endif

//Statistics

#ifndef _SBL_GT_WEIGHTED_ALPHA_COMPLEX_EXTENSION_3_HPP_
#include <SBL/GT/Weighted_alpha_complex_extension_3.hpp>
#endif

#ifndef _SBL_CSB_BURIED_SURFACE_AREA_HPP_
#include <SBL/CSB/Buried_surface_area.hpp>
#endif

//Output

#ifndef _BOOST_ARCHIVE_XML_OARCHIVE_HPP_
#define _BOOST_ARCHIVE_XML_OARCHIVE_HPP_
#include <boost/archive/xml_oarchive.hpp>
#endif

#ifndef _STL_IOSTREAM_
#define _STL_IOSTREAM_
#include <iostream>
#endif

#ifndef _STL_FSTREAM_
#define _STL_FSTREAM_
#include <fstream>
#endif

#ifndef _SBL_CSB_IO_MOLECULAR_INTERFACE_DATA_STRUCTURES_SERIALIZATION_OUTPUT_HPP_
#include <SBL/CSB/IO/Molecular_interface_data_structures_serialization_output.hpp>
#endif

//List of classes
template <class PartnerLabelTraits, 
	  class MediatorLabelTraits, 
	  class ParticleTraitsBase, 
	  class ESBTLParticlesBuilder,
	  class PartnersOptionsDescription>      struct T_Intervor_traits;

/**
\struct T_Intervor_traits

\brief Instantiations of the types in Core with types in Models for Intervor.

*/
template <class PartnerLabelTraits, class MediatorLabelTraits, 
	  class ParticleTraitsBase, class ESBTLParticlesBuilder,
	  class PartnersOptionsDescription>
struct T_Intervor_traits
{

public:

  typedef T_Intervor_traits<PartnerLabelTraits,
			    MediatorLabelTraits,
			    ParticleTraitsBase,
			    ESBTLParticlesBuilder,
			    PartnersOptionsDescription>              Self;

  typedef PartnersOptionsDescription                                 Partners_options_description;

  //Labels and Particles Definitions

public:

  typedef PartnerLabelTraits                                         Partner_label_traits;

  typedef MediatorLabelTraits                                        Mediator_label_traits;

  typedef ParticleTraitsBase                                         Particle_traits_base;

  typedef SBL::Models::T_Particle_with_system_label_traits
  <Particle_traits_base, 
   Partner_label_traits, Mediator_label_traits, SBL::Models::Extra_label_traits>  Particle_traits;

  //ESBTL Definitions

public:

  //take a ESBTL model as input, and fill a container of Particle_value_type
  typedef ESBTLParticlesBuilder                                      ESBTL_particles_builder;

  typedef typename Particle_traits::Molecular_system                 Molecular_system;

  typedef SBL::Models::T_PDB_file_loader<Molecular_system>                        PDB_file_loader;

  //Molecular Model definition

public:

  typedef SBL::CSB::T_Alpha_complex_of_molecular_model
  <Particle_traits,
   CGAL::Alpha_shape_vertex_base_3,
   CGAL::Alpha_shape_cell_base_3,
   CGAL::Alpha_shape_3>                                             Alpha_complex;

  typedef typename Alpha_complex::Triangulation_of_molecular_model  Triangulation;

  //Classifiers definitions

public:

  typedef SBL::CSB::T_Molecular_model_classifier_for_alpha_complex
  <Alpha_complex>                                                   Model_classifier;

  typedef SBL::CSB::T_Molecular_structure_classifier
  <Particle_traits, Model_classifier>                               Structure_classifier;

  //Interfaces definitions

public:

  typedef SBL::CSB::T_Molecular_interface_builder
  <Particle_traits, Model_classifier>                            Interface_builder;

  typedef typename Interface_builder::Bicolor_interface          Bicolor_interface;

  typedef typename Interface_builder::Mediated_interface         Mediated_interface;

  typedef typename Interface_builder::Tricolor_interface         Tricolor_interface;

  //Shelling Order definitions

public:

  struct Cell_complex_2_traits
  {

    typedef Tricolor_interface                          Cell_complex;

    //Cell: serialized version of a contact for serialized shelling order diagram; Note that load is not required
    struct Cell
    {
      typename Structure_classifier::Contact contact;
      inline Cell(const typename Structure_classifier::Contact& c):contact(c){}
      inline Cell(const Cell& cell):contact(cell.contact){}
      inline Cell(void):contact(){}
      inline friend bool operator<(const Cell& c, const Cell& d)
      {
	return
	  (*c.contact.get<0>() < *d.contact.get<0>()) or  
	  (*c.contact.get<0>() == *d.contact.get<0>() && 
	   *c.contact.get<1>() < *d.contact.get<1>());
      }
      template<class Archive> 
      inline void save(Archive& ar, const unsigned version)const
      {
	ar & boost::serialization::make_nvp("particle_1", *contact.get<0>());
	ar & boost::serialization::make_nvp("particle_2", *contact.get<1>());
      }
      template<class Archive> 
      inline void load(Archive& ar, const unsigned version)
      {
	assert(false);
      }
      BOOST_SERIALIZATION_SPLIT_MEMBER();
    };//end struct Cell

    struct Get_cell_from_contact
    {
      typedef Cell result_type;
      inline result_type operator()(const typename Structure_classifier::Contact& contact)const{return Cell(contact);}
    };//end struct Get_cell_from_contact

    typedef boost::transform_iterator<Get_cell_from_contact,
				      typename Cell_complex::Contacts_iterator>     Cells_iterator;

    //Iterator for traversing triple of pairs of contacts when there
    //are contact order 3 in bicolor and mediated interface
    struct Cell_boundaries_iterator : public std::iterator<std::input_iterator_tag,
							   std::pair<Cell, Cell> >
    {
    private:
      typename Cell_complex::Not_frontier_iterator m_it;
      typename Cell_complex::Not_frontier_iterator m_end;
      unsigned                                       m_k;
    public:
      inline Cell_boundaries_iterator(typename Cell_complex::Not_frontier_iterator it,
				      typename Cell_complex::Not_frontier_iterator end)
	: m_it(it),
	  m_end(end),
	  m_k(1)
      {
	if(it != end)
	  this->m_k = it->second;
	if(this->m_k == 3)
	  this->m_k = 1;
      }
      inline Cell_boundaries_iterator(const Cell_boundaries_iterator& other)
	: m_it(other.m_it),
	  m_end(other.m_end),
	  m_k(other.m_k)
      {
      }
      
      inline std::pair<Cell, Cell> operator*(void)const
      {
	//THIS ITERATOR IS NOT VALID
	//we have to redo it
	assert(false);
	assert(this->m_it != this->m_end);
	std::pair<Cell, Cell> p(Cell(boost::make_tuple(this->m_it->first.get<0>(),
						       this->m_it->first.get<1>())),
				Cell(boost::make_tuple(this->m_it->first.get<1>(), 
						       this->m_it->first.get<2>())));
	if(this->m_it->second == 3 && this->m_k == 2)
	  p = std::make_pair(Cell(boost::make_tuple(this->m_it->first.get<0>(),
						    this->m_it->first.get<2>())),
			     Cell(boost::make_tuple(this->m_it->first.get<2>(),
						    this->m_it->first.get<1>())));
	else if(this->m_it->second == 3 && this->m_k == 3)
	  p = std::make_pair(Cell(boost::make_tuple(this->m_it->first.get<1>(),
						    this->m_it->first.get<0>())),
			     Cell(boost::make_tuple(this->m_it->first.get<0>(),
						    this->m_it->first.get<2>())));
	
	if(p.first.contact.get<1>() < p.first.contact.get<0>())
	  std::swap(p.first.contact.get<0>(), p.first.contact.get<1>());
	if(p.second.contact.get<1>() < p.second.contact.get<0>())
	  std::swap(p.second.contact.get<0>(), p.second.contact.get<1>());
	return p;
      }

      inline Cell_boundaries_iterator& operator++(void)
      {
	assert(this->m_it != this->m_end);
	if(this->m_k < this->m_it->second)
	  this->m_k++;
	else
	  {
	    this->m_it++;
	    this->m_k = 1;
	    if(this->m_it != this->m_end && this->m_it->second == 2)
	      this->m_k = 2;	      
	  }
	return *this;
      }

      inline Cell_boundaries_iterator operator++(int)
      {
	Cell_boundaries_iterator tmp(*this); 
	operator++() ;
	return tmp;
      }

      inline bool operator==(const Cell_boundaries_iterator& other)
      {
	return this->m_it == other.m_it && this->m_end == other.m_end && this->m_k == other.m_k;
      }

      inline bool operator!=(const Cell_boundaries_iterator& other)
      {
	return this->m_it != other.m_it || this->m_end != other.m_end || this->m_k != other.m_k;
      }
    };

    static inline bool is_at_boundary(Cell_complex& complex, const Cell& cell)
    {return complex.is_at_frontier(cell.contact);}
    static inline Cells_iterator cells_begin(Cell_complex& complex)
    {return Cells_iterator(complex.contacts_begin(), Get_cell_from_contact());}
    static inline Cells_iterator cells_end(Cell_complex& complex)
    {return Cells_iterator(complex.contacts_end(), Get_cell_from_contact());}
    static inline Cell_boundaries_iterator cell_boundaries_begin(Cell_complex& complex)
    {return Cell_boundaries_iterator(complex.not_frontier_begin(), complex.not_frontier_end());}
    static inline Cell_boundaries_iterator cell_boundaries_end(Cell_complex& complex)
    {return Cell_boundaries_iterator(complex.not_frontier_end(), complex.not_frontier_end());}
  };

  typedef SBL::CADS::T_Cell_complex_shelling_diagram<typename Cell_complex_2_traits::Cell> Shelling_forest;

  //Statistics definitions

public:

  typedef SBL::GT::T_Weighted_alpha_complex_extension_3<Alpha_complex>Alpha_complex_extension;

  typedef typename Alpha_complex_extension::
  Get_area_of_dual_of_edge                                       Get_area;

  typedef typename Alpha_complex_extension::
  Get_squared_length_of_dual_of_facet                            Get_squared_length;

  typedef typename Alpha_complex_extension::
  template T_Get_Betti_numbers<>                                 Get_Betti_numbers;

  typedef typename SBL::CSB::T_Buried_surface_area_with_labels<Particle_traits>   Buried_surface_area;

  //Output definitions

public:

  typedef SBL::CSB::T_Bicolor_interface_serialization_output
  <Bicolor_interface>                                            Bicolor_interface_statistics_serialization;

  typedef SBL::CSB::T_Molecular_interface_serialization_output
  <Bicolor_interface>                                            Bicolor_interface_details_serialization;

  typedef SBL::CSB::T_Mediated_interface_serialization_output
  <Mediated_interface>                                           Mediated_interface_statistics_serialization;

  typedef SBL::CSB::T_Molecular_interface_serialization_output
  <Mediated_interface>                                           Mediated_interface_details_serialization;

  typedef SBL::CSB::T_Tricolor_interface_serialization_output
  <Tricolor_interface>                                           Tricolor_interface_statistics_serialization;

  typedef SBL::CSB::T_Molecular_interface_serialization_output
  <Tricolor_interface>                                           Tricolor_interface_details_serialization;
  
};//end struct T_Intervor_traits

#endif
