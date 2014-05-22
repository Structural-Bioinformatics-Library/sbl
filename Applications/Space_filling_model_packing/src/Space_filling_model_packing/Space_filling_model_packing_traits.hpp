#ifndef _SPACE_FILLING_MODEL_PACKING_TRAITS_HPP_
#define _SPACE_FILLING_MODEL_PACKING_TRAITS_HPP_


/**
\file Space_filling_model_packing_traits.hpp

   \brief Instantiations of the types in Core with types in Models for using Space_filling_model_packing.

   \author Tom Dreyfus

 */

//Biological models

#ifndef _SBL_MODELS_DEFAULT_ATOM_TRAITS_HPP_
#include <SBL/Models/Default_atom_traits.hpp>
#endif

#ifndef _SBL_MODELS_EXTRA_LABEL_TRAITS_HPP_
#include <SBL/Models/Extra_label_traits.hpp>
#endif

#ifndef _SBL_MODELS_WATER_LABEL_TRAITS_HPP_
#include <SBL/Models/Water_label_traits.hpp>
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

//Volume computation

#ifndef _CGAL_SIMPLE_CARTESIAN_H_
#define _CGAL_SIMPLE_CARTESIAN_H_
#include <CGAL/Simple_cartesian.h>
#endif

#ifndef _SBL_GT_UNION_OF_BALLS_VOLUME_3_HPP_
#include <SBL/GT/Union_of_balls_volume_3.hpp>
#endif

//Statistics

#ifndef _SBL_GT_BETTI_NUMBERS_3_HPP_
#include <SBL/GT/Betti_numbers_3.hpp>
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
template <class PartnerLabelTraits, class PartnersOptionsDescription>
struct T_Space_filling_model_packing_traits;


/**
   \addPackageComponent{Space_filling_model_packing, T_Space_filling_model_packing_traits
   ,
   Traits class defining the types used in the package,

   \tparam PartnerLabelTraits Traits class defining the partners' labels (see \refPackage{MolecularSystemLabelsTraits}).

   \tparam PartnersOptionsDescription Specific options depending on the application\, in particular for specifying the partners' labels.
 }
*/
template <class PartnerLabelTraits, 
	  class PartnersOptionsDescription>
struct T_Space_filling_model_packing_traits
{

  //Types

public:

  typedef T_Space_filling_model_packing_traits<PartnerLabelTraits,
			   PartnersOptionsDescription>   Self;

  typedef PartnerLabelTraits                                                   Partner_label_traits;

  typedef PartnersOptionsDescription                                           Partners_options_description;
    
  //! \name Systems' Labels
  //! @{

public:

  //! Particles are necessary atoms
  typedef SBL::Models::Default_atom_with_epick_traits                         Particle_traits_base;

  //! Defautl construction of atoms
  typedef typename Particle_traits_base::Default_atoms_builder                ESBTL_particles_builder;

  //! Mediators are reduced to the water molecules.
  typedef SBL::Models::Water_label_traits                                     Mediator_label_traits;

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
  <Particle_traits>                                                         Alpha_complex;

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

  //! Data structure joining the connected bicolor and mediated interfaces (see \refPackage{Molecular_interface_data_structures}).
  typedef typename Interface_builder::Tricolor_interface         Tricolor_interface;
    
  //! @}
  //! \name Molecular Interfaces Shelling Diagram
  //! @{

public:

  struct Cell_complex_2_traits;

  //! Directed acyclic graph representing the shelling diagram of an interface (see \refPackage{Cell_complex_shelling_diagram}).
  typedef SBL::CADS::T_Cell_complex_shelling_diagram<typename Cell_complex_2_traits::Cell> Shelling_forest;
    
  //! \name Volume Computation
  //! @{

public:

  //! Data structure representing the boundary of the union of 3D balls. (see \refPackage{Union_of_balls_boundary_3}).
  typedef SBL::GT::T_Union_of_balls_boundary_3_data_structure<Alpha_complex>   Boundary;

  //! Algorithm filling an input boundary data structure using the alpha-complex of a set of 3D balls. (see \refPackage{Union_of_balls_boundary_3}).
  typedef SBL::GT::T_Union_of_balls_boundary_3_builder<Boundary>               Boundary_builder;

  //! 3D geometric kernel dealing with interval arithmetic (see \refPackage{CGAL 2D and 3D Linear Geometry Kernel, http://doc.cgal.org/latest/Kernel_23/index.html#Chapter_2D_and_3D_Geometry_Kernel}).
  typedef CGAL::Simple_cartesian<CGAL::Interval_nt<false> >                    Interval_kernel;

  //! Algebraic kernel for a 3D spherical kernel dealing with interval arithmetic (see \refPackage{CGAL 3D Spherical Geometry Kernel, http://doc.cgal.org/latest/Circular_kernel_3/index.html#Chapter_3D_Spherical_Geometry_Kernel}).
  typedef CGAL::Algebraic_kernel_for_spheres_2_3<typename Interval_kernel::FT> Interval_algebraic_kernel;

  //! 3D spherical kernelAlgebraic kernel for a 3D spherical kernel dealing with interval arithmetic (see \refPackage{CGAL 3D Spherical Geometry Kernel, http://doc.cgal.org/latest/Circular_kernel_3/index.html#Chapter_3D_Spherical_Geometry_Kernel}).
  typedef CGAL::Spherical_kernel_3<Interval_kernel, Interval_algebraic_kernel> Interval_spherical_kernel;

  //! Algorithm implementing the computation of the surface and volume of a collection of balls, using the interval arithmetic kernel (see \refPackage{Union_of_balls_surface_volume_3}).
  typedef SBL::GT::T_Union_of_balls_volume_3<Alpha_complex, 
					     Interval_spherical_kernel>        Union_of_balls_volume_3;
    
  //! @}
  //! \name Statistics
  //! @{

public:

  //! Computation of the Betti numbers of the alpha-complex representing a molecular structure (see \refPackage{Betti_numbers_3}).
  typedef SBL::GT::T_Betti_numbers_3<Alpha_complex>                            Get_Betti_numbers;
    
  //! @}
  //! \name Output
  //! @{

public:
    
  struct Serialized_output;
  
  typedef SBL::IO::T_Hierarchical_serialization_xml_oarchive<typename Alpha_complex::Particle> Output_archive;


  //! @}
  
};//end struct T_Space_filling_model_packing_traits

//Implementation

//! Traits class defining base types and static methods on a 2D cell complex representing a molecular interface (see \refPackage{Cell_complex_shelling_diagram}).
template <class PartnerLabelTraits, 
	  class PartnersOptionsDescription>
struct T_Space_filling_model_packing_traits<PartnerLabelTraits, 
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
      return
	(*c.contact.get<0>() < *d.contact.get<0>()) or  
	(*c.contact.get<0>() == *d.contact.get<0>() && 
	 *c.contact.get<1>() < *d.contact.get<1>());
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


//! Serialization of the output of the package, i.e atoms with a shelling order and a volume ratio.
template <class PartnerLabelTraits, 
	  class PartnersOptionsDescription>
struct T_Space_filling_model_packing_traits<PartnerLabelTraits, 
			PartnersOptionsDescription>::
Serialized_output
{

public:

  typedef Serialized_output Self;
    

  //! \name Attributes
  //! @{

private:

  typename Alpha_complex::Particle_handle     m_particle;

  unsigned                                    m_shelling_order;

  typename Union_of_balls_volume_3::FT_output m_restricted_volume;

  //! @}
  //! \name Constructors
  //! @{

  public:

  inline Serialized_output(typename Alpha_complex::Particle_handle particle,
			   unsigned shelling_order,
			   const typename Union_of_balls_volume_3::FT_output& restricted_volume)
    : m_particle(particle),
      m_shelling_order(shelling_order),
      m_restricted_volume(restricted_volume)
  {
  }

  //! @}
  //! \name Serialization
  //! @{

  public:

    //! Serialize the contact by saving the two incident particles.
    template<class Archive> 
    inline void save(Archive& ar, const unsigned version)const
    {
      ar & boost::serialization::make_nvp("particle", boost::serialization::base_object<typename Particle_traits_base::Particle_base>(*this->m_particle));
      ar & boost::serialization::make_nvp("shelling_order", this->m_shelling_order);
      double radius =  CGAL::sqrt(CGAL::to_double(this->m_particle->point().weight()));
      double vol = 4./3.*CGAL_PI*radius*radius*radius;
      ar & boost::serialization::make_nvp("volume", vol);
      double rvol = CGAL::to_double(this->m_restricted_volume);
      ar & boost::serialization::make_nvp("restricted_volume", rvol);
      double r = rvol / vol;
      ar & boost::serialization::make_nvp("volume_ratio", r);
    }

    //! Load a contact (not implemented).
    template<class Archive> 
    inline void load(Archive& ar, const unsigned version)
    {
      assert(false);
    }

    BOOST_SERIALIZATION_SPLIT_MEMBER();
    
  //! @}

};//end struct Serialized_output

#endif
