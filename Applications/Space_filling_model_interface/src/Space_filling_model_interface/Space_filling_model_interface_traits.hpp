#ifndef _SPACE_FILLING_MODEL_INTERFACE_TRAITS_HPP_
#define _SPACE_FILLING_MODEL_INTERFACE_TRAITS_HPP_


/**
\file Space_filling_model_interface_traits.hpp

   \brief Instantiations of the types in Core with types in Models for using Space_filling_model_interface.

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

#ifndef _SBL_GT_BETTI_NUMBERS_3_HPP_
#include <SBL/GT/Betti_numbers_3.hpp>
#endif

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

#ifndef _SBL_IO_MOLECULAR_INTERFACE_DATA_STRUCTURES_SERIALIZATION_OUTPUT_HPP_
#include <SBL/IO/Molecular_interface_data_structures_serialization_output.hpp>
#endif

//List of classes
template <class PartnerLabelTraits, class MediatorLabelTraits,  class ParticleTraitsBase, 
	  class ESBTLParticlesBuilder, class PartnersOptionsDescription>
struct T_Space_filling_model_interface_traits;


/**
   \addPackageComponent{Space_filling_model_interface, T_Space_filling_model_interface_traits
   ,
   Traits class defining the types used in the package,

   \tparam PartnerLabelTraits Traits class defining the partners' labels (see \refPackage{MolecularSystemLabelsTraits}).

   \tparam MediatorLabelTraits Traits class defining the mediators' labels (see \refPackage{MolecularSystemLabelsTraits}).

   \tparam ParticleTraitsBase Base traits class defining the types related to a particle (see \refPackage{ParticleTraits}).

   \tparam ESBTLParticlesBuilder Build the particles loaded from a file loader (in particular\, allows to construct coarse grain models\, see \refPackage{ParticleTraits}).

   \tparam PartnersOptionsDescription Specific options depending on the application\, in particular for specifying the partners' labels.
 }
*/
template <class PartnerLabelTraits, class MediatorLabelTraits, 
	  class ParticleTraitsBase, class ESBTLParticlesBuilder,
	  class PartnersOptionsDescription>
struct T_Space_filling_model_interface_traits
{

  //Types

public:

  typedef T_Space_filling_model_interface_traits<PartnerLabelTraits,
						 MediatorLabelTraits,
						 ParticleTraitsBase,
						 ESBTLParticlesBuilder,
						 PartnersOptionsDescription>   Self;

  typedef PartnerLabelTraits                                                   Partner_label_traits;

  typedef MediatorLabelTraits                                                  Mediator_label_traits;

  typedef ParticleTraitsBase                                                   Particle_traits_base;

  typedef ESBTLParticlesBuilder                                                ESBTL_particles_builder;

  typedef PartnersOptionsDescription                                           Partners_options_description;
    
  //! \name Systems' Labels
  //! @{

public:

  //! Traits class for particles enriched with a system's label (see \refPackage{ParticleTraits}).
  typedef SBL::Models::T_Particle_with_system_label_traits
  <Particle_traits_base, 
   Partner_label_traits, Mediator_label_traits, 
   SBL::Models::Extra_label_traits>                                           Particle_traits;
    
  //! @}
  //! \name Load a PDB file
  //! @{

public:

  //! Representation of a molecular system in ESBTL.
  typedef typename Particle_traits::Molecular_system                         Molecular_system;

  //! File loader for PDB files (see \refPackage{FileLoader}).
  typedef SBL::Models::T_PDB_file_loader<Molecular_system>                   PDB_file_loader;
    
  //! @}
  //! \name Geometric Model of Molecular Model
  //! @{

public:

  //! 3D weighted alpha-complex where vertices are the particles of a molecular structure (see \refPackage{Alpha_complex_of_molecular_model}).
  typedef SBL::CSB::T_Alpha_complex_of_molecular_model
  <Particle_traits,
   CGAL::Alpha_shape_vertex_base_3,
   CGAL::Alpha_shape_cell_base_3,
   CGAL::Alpha_shape_3>                                                     Alpha_complex;

  //! Underlaying triangulation of the alpha-complex of the molecular structure.
  typedef typename Alpha_complex::Triangulation_of_molecular_model          Triangulation;
    
  //! @}
  //! \name Molecular Structure Classifier
  //! @{

public:

  //! alpha-complex based data structure classifying particles and contacts (see \refPackage{Molecular_model_classifier}).
  typedef SBL::CSB::T_Molecular_model_classifier_for_alpha_complex
  <Alpha_complex>                                                           Model_classifier;

  //! Data structure classifying the particles and contacts w.r.t their systems' labels (see \refPackage{Molecular_structure_classifier}).
  typedef SBL::CSB::T_Molecular_structure_classifier
  <Particle_traits, Model_classifier>                                       Structure_classifier;
    
  //! @}
  //! \name Molecular Interfaces
  //! @{

public:

  //! Builder of Voronoi interfaces of a given molecular structure (see \refPackage{Molecular_interface_builder}).
  typedef SBL::CSB::T_Molecular_interface_builder
  <Particle_traits, Model_classifier>                            Interface_builder;

  //! Data structure representing the interfaces involving two partners (see \refPackage{Molecular_interface_data_structures}).
  typedef typename Interface_builder::Bicolor_interface          Bicolor_interface;

  //! Data structure representing the interfaces involving two partners mediated by a mediator (see \refPackage{Molecular_interface_data_structures}).
  typedef typename Interface_builder::Mediated_interface         Mediated_interface;

  //! Data structure joining the connected bicolor and mediated interfaces (see \refPackage{Molecular_interface_data_structures}).
  typedef typename Interface_builder::Tricolor_interface         Tricolor_interface;
    
  //! @}
  //! \name Molecular Interfaces Shelling Diagram
  //! @{

public:

  struct Cell_complex_2_traits;

  //! Directed acyclic graph representing the shelling diagram of an interface (see \refPackage{Cell_complex_shelling_diagram}).
  typedef SBL::CADS::T_Cell_complex_shelling_diagram<typename Cell_complex_2_traits::Cell> Shelling_forest;
    
  //! @}
  //! \name Statistics
  //! @{

public:

  //! Computation of the Betti numbers of the alpha-complex representing a molecular structure (see \refPackage{Betti_numbers_3}).
  typedef SBL::GT::T_Betti_numbers_3<Alpha_complex>                    Get_Betti_numbers;

  //! Traits class defining supplemental constructions on the 3D weighted alpha-complex (see \refPackage{Alpha_complexes_extensions}).
  typedef SBL::GT::T_Weighted_alpha_complex_extension_3<Alpha_complex> Alpha_complex_extension;

  //! Compute the area of a Voronoi face, dual of an edge in the alpha-complex (see \refPackage{Alpha_complexes_extensions}).
  typedef typename Alpha_complex_extension::
  Get_area_of_dual_of_edge                                             Get_area;

  //! Compute the length of a Voronoi edge, dual of a facet in the alpha-complex (see \refPackage{Alpha_complexes_extensions}).
  typedef typename Alpha_complex_extension::
  Get_squared_length_of_dual_of_facet                                  Get_squared_length;

  //! Compute the Buried Surface Area of a partner in a molecular structure (see \refPackage{Buried_surface_area}).
  typedef typename SBL::CSB::T_Buried_surface_area_with_labels
  <Particle_traits>                                                    Buried_surface_area;
    
  //! @}
  //! \name Output
  //! @{

public:

  //! Serialize in a file high level information on a bicolor interface (see \refPackage{Molecular_interface_data_structures}).
  typedef SBL::CSB::T_Bicolor_interface_serialization_output
  <Bicolor_interface>                                                  Bicolor_interface_statistics_serialization;

  //! Serialize in a file the particles and contacts involved in a bicolor interface (see \refPackage{Molecular_interface_data_structures}).
  typedef SBL::CSB::T_Molecular_interface_serialization_output
  <Bicolor_interface>                                                  Bicolor_interface_details_serialization;

  //! Serialize in a file high level information on a mediated interface (see \refPackage{Molecular_interface_data_structures}).
  typedef SBL::CSB::T_Mediated_interface_serialization_output
  <Mediated_interface>                                                 Mediated_interface_statistics_serialization;

  //! Serialize in a file the particles and contacts involved in a mediated interface (see \refPackage{Molecular_interface_data_structures}).
  typedef SBL::CSB::T_Molecular_interface_serialization_output
  <Mediated_interface>                                                 Mediated_interface_details_serialization;

  //! Serialize in a file high level information on a tricolor interface (see \refPackage{Molecular_interface_data_structures}).
  typedef SBL::CSB::T_Tricolor_interface_serialization_output
  <Tricolor_interface>                                                 Tricolor_interface_statistics_serialization;

  //! Serialize in a file the particles and contacts involved in a tricolor interface (see \refPackage{Molecular_interface_data_structures}).
  typedef SBL::CSB::T_Molecular_interface_serialization_output
  <Tricolor_interface>                                                 Tricolor_interface_details_serialization;
    
  //! @}
  
};//end struct T_Space_filling_model_interface_traits

//Implementation

//! Traits class defining base types and static methods on a 2D cell complex representing a molecular interface (see \refPackage{Cell_complex_shelling_diagram}).
template <class PartnerLabelTraits, class MediatorLabelTraits, 
	  class ParticleTraitsBase, class ESBTLParticlesBuilder,
	  class PartnersOptionsDescription>
struct T_Space_filling_model_interface_traits<PartnerLabelTraits, MediatorLabelTraits, 
					      ParticleTraitsBase, ESBTLParticlesBuilder,
					      PartnersOptionsDescription>::
Cell_complex_2_traits
{

  //Types

public:

  typedef Cell_complex_2_traits                       Self;

  //! \name Cell Complex Objects
  //! @{

public:

  //! The cell complex is a tricolor molecular interface.
  typedef Tricolor_interface                          Cell_complex;

  //! Wrapper for a contact, that is the cell of the cell complex, allowing to compare two contacts, and to serialize a contact.
  struct Cell
  {

    //Types

  public:

    typedef Cell  Self;

  //! \name Attributes
  //! @{

  public:

    //! Contact of the wrapper.
    typename Structure_classifier::Contact contact;
    
  //! @}
  //! \name Constructors
  //! @{

  public:

    //! Initialize with the input contact.
    inline Cell(const typename Structure_classifier::Contact& c):contact(c){}

    //! Copy constructor.
    inline Cell(const Cell& cell):contact(cell.contact){}

    //! Default constructor (contact not initialized).
    inline Cell(void):contact(){}
    
  //! @}
  //! \name Ordering
  //! @{

  public:

    //! Compare two contacts lexicographically using the natural order over the particles.
    inline friend bool operator<(const Cell& c, const Cell& d)
    {
      typename Structure_classifier::Particle_handle c1 = c.contact.get<0>();
      typename Structure_classifier::Particle_handle c2 = c.contact.get<1>();
      if(*c2 < *c1)
	std::swap(c1, c2);
      typename Structure_classifier::Particle_handle d1 = d.contact.get<0>();
      typename Structure_classifier::Particle_handle d2 = d.contact.get<1>();
      if(*d2 < *d1)
	std::swap(d1, d2);
      return
	(*c1 < *d1) || (*c1 == *d1 && *c2 < *d2);
    }
    
  //! @}
  //! \name Serialization
  //! @{

  public:

    //! Serialize the contact by saving the two incident particles.
    template<class Archive> 
    inline void save(Archive& ar, const unsigned version)const
    {
      ar & boost::serialization::make_nvp("particle_1", *contact.get<0>());
      ar & boost::serialization::make_nvp("particle_2", *contact.get<1>());
    }

    //! Load a contact (not implemented).
    template<class Archive> 
    inline void load(Archive& ar, const unsigned version)
    {
      assert(false);
    }

    BOOST_SERIALIZATION_SPLIT_MEMBER();
    
  //! @}

  };//end struct Cell
    
  //! @}
  //! \name Iterators
  //! @{

public:

  //! Functor creating a cell from a contact.
  struct Get_cell_from_contact
  {

    //Types

  public:

    typedef Get_cell_from_contact Self;

    //! Result of the functor, that is a cell.
    typedef Cell result_type;
    
  //! @}
  //! \name Functors
  //! @{

  public:

    //! Simple functor returning the cell wrapper  of the input contact.
    inline result_type operator()(const typename Structure_classifier::Contact& contact)const
    {
      return Cell(contact);
    }
    
  //! @}

  };//end struct Get_cell_from_contact

  //! Iterator over the cells of the complex, i.e the contacts, or Voronoi faces, of the interface.
  typedef boost::transform_iterator<Get_cell_from_contact,
				    typename Cell_complex::Contacts_iterator>     Cells_iterator;

  //! Iterator over the boundaries of all cells in a complex, i.e the Voronoi edges bounding the Voronoi faces (or contacts) in the interface.
  struct Cell_boundaries_iterator : public std::iterator<std::input_iterator_tag,
							 std::pair<Cell, Cell> >
  {

    //Types

  public:

    typedef Cell_boundaries_iterator                                       Self;

    typedef std::iterator<std::input_iterator_tag, std::pair<Cell, Cell> > Base;

  //! \name Attributes
  //! @{

  private:

    //! Current iterator over the boundaries of cells that are not at the boundary of the interface.
    typename Cell_complex::Not_frontier_iterator m_it;

    //! End iterator over the boundaries of cells that are not at the boundary of the interface.
    typename Cell_complex::Not_frontier_iterator m_end;
    
  //! @}
  //! \name Constructors
  //! @{

  public:

    //! Initialize the start and the end of the traversal over the boundaries of cells that are not at the boundary of the interface.
    inline Cell_boundaries_iterator(typename Cell_complex::Not_frontier_iterator it,
				    typename Cell_complex::Not_frontier_iterator end)
      : m_it(it),
	m_end(end)
    {
    }

    //! Copy constructor.
    inline Cell_boundaries_iterator(const Cell_boundaries_iterator& other)
      : m_it(other.m_it),
	m_end(other.m_end)
    {
    }
    
  //! @}
  //! \name Iterator Operators
  //! @{
      
    //! Return a pair of cells from the triple of particles defining the boundary of two cells pointed by the current iterator.
    inline std::pair<Cell, Cell> operator*(void)const
    {
      assert(this->m_it != this->m_end);
      assert(this->m_it->second > 1);
      std::pair<Cell, Cell> p(Cell(boost::make_tuple(this->m_it->first.get<0>(),
						     this->m_it->first.get<1>())),
			      Cell(boost::make_tuple(this->m_it->first.get<1>(), 
						     this->m_it->first.get<2>())));
      return p;
    }
      
    //! Increment the current iterator to the next boundary.
    inline Cell_boundaries_iterator& operator++(void)
    {
      assert(this->m_it != this->m_end);
      this->m_it++;
      return *this;
    }
      
    //! Increment the current iterator to the next boundary.
    inline Cell_boundaries_iterator operator++(int)
    {
      Cell_boundaries_iterator tmp(*this); 
      operator++() ;
      return tmp;
    }

    //! Equality test comparing the current and end iterators stored on two iterators.
    inline bool operator==(const Cell_boundaries_iterator& other)
    {
      return this->m_it == other.m_it && this->m_end == other.m_end;
    }

    //! Inequality test comparing the current and end iterators stored on two iterators.
    inline bool operator!=(const Cell_boundaries_iterator& other)
    {
      return this->m_it != other.m_it || this->m_end != other.m_end;
    }
    
  //! @}

  };//end struct Cell_boundaries_iterator
    
  //! @}
  //! \name Static Methods
  //! @{

public:

  //! Check that a cell is at the boundary of the input cell complex.
  static inline bool is_at_boundary(Cell_complex& complex, const Cell& cell)
  {
    return complex.is_at_frontier(cell.contact);
  }

  //! Iterator starting the set of cells in the input cell complex.
  static inline Cells_iterator cells_begin(Cell_complex& complex)
  {
    return Cells_iterator(complex.contacts_begin(), Get_cell_from_contact());
  }

  //! Iterator ending the set of cells in the input cell complex.
  static inline Cells_iterator cells_end(Cell_complex& complex)
  {
    return Cells_iterator(complex.contacts_end(), Get_cell_from_contact());
  }

  //! Iterator starting the set of boundaries in the input cell complex.
  static inline Cell_boundaries_iterator cell_boundaries_begin(Cell_complex& complex)
  {
    return Cell_boundaries_iterator(complex.not_frontier_begin(), complex.not_frontier_end());
  }

  //! Iterator ending the set of boundaries in the input cell complex.
  static inline Cell_boundaries_iterator cell_boundaries_end(Cell_complex& complex)
  {
    return Cell_boundaries_iterator(complex.not_frontier_end(), complex.not_frontier_end());
  }
    
  //! @}

};//end struct Cell_complex_traits

#endif
