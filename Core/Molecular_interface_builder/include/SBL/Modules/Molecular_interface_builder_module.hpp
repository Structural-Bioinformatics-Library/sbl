#ifndef _SBL_MODULES_MOLECULAR_INTERFACE_BUILDER_MODULE_HPP_
#define _SBL_MODULES_MOLECULAR_INTERFACE_BUILDER_MODULE_HPP_

/**
   \file Molecular_interface_builder_module.hpp

   \brief Application's module for building the molecular interfaces defined the labels over a molecular structure.

   \author Tom Dreyfus
 */

#ifndef _SBL_MODULES_MODULE_BASE_HPP_
#include <SBL/Modules/Module_base.hpp>
#endif

#ifndef _SBL_CSB_MOLECULAR_INTERFACE_BUILDER_HPP_
#include <SBL/CSB/Molecular_interface_builder.hpp>
#endif

#ifndef _SBL_CADS_CELL_COMPLEX_SHELLING_DIAGRAM_HPP_
#include <SBL/CADS/Cell_complex_shelling_diagram.hpp>
#endif

#ifndef _SBL_MODULES_MOLECULAR_INTERFACE_BUILDER_MODULE_STATISTICS_HPP_
#include <SBL/Modules/Molecular_interface_builder_module_statistics.hpp>
#endif

#ifndef _SBL_MODULES_MOLECULAR_INTERFACE_BUILDER_MODULE_OSERIALIZATION_HPP_
#include <SBL/Modules/Molecular_interface_builder_module_oserialization.hpp>
#endif

//TODO: visualisation files for VMD and output for shelling, but almost everything is already done for shelling.

namespace SBL
{

  namespace Modules
  {

    //List of classes
    template <class MolecularInterfaceBuilderModuleTraits> 
    class T_Molecular_interface_builder_module;

    /**
       \addPackageComponent{Molecular_interface_builder, T_Molecular_interface_builder_module,
       Application's module for building the alpha-complex of a molecular model.,

       Builds the alpha-complex of the input 3D balls.

       When using \vorlumeET, the \eql{\alpha}-complex of these
       spheres is computed, as described in the CGAL
       documentation. When using \vorlumeEP, the class
       SBL::CSB::T_Molecular_interface_builder<\refPackage{ParticleTraits}>
       is used instead, allowing to represent each particle without a
       vertex of the \eql{\alpha}-complex. The
       \refPackage{ParticleTraits} concept defines the base data
       structure for representing a particle.

       \tparam MolecularInterfaceBuilderModuleTraits Traits class for the module (see \refUserManual{Molecular_interface_builder} user's manual).

       }
    */
    template <class MolecularInterfaceBuilderModuleTraits>
    class T_Molecular_interface_builder_module : public SBL::Modules::Module_base
    {

      //Types

    public:

      typedef T_Molecular_interface_builder_module<MolecularInterfaceBuilderModuleTraits> Self;

      typedef SBL::Modules::Module_base                                               Base;

      struct Molecular_interface_builder_input;

      typedef Molecular_interface_builder_input Module_input;

      //! @}
      //! \name Traits Requirements
      //! @{

    public:

      //! Model of the alpha-complex of a molecular model.
      typedef typename MolecularInterfaceBuilderModuleTraits::Particle_traits             Particle_traits;

      typedef typename MolecularInterfaceBuilderModuleTraits::Molecular_model_classifier  Molecular_model_classifier;

      //! @}
      //! \name Internal Types
      //! @{

    public:

      typedef SBL::CSB::T_Molecular_interface_builder<Particle_traits, Molecular_model_classifier> Molecular_interface_builder;

      typedef typename Molecular_interface_builder::Molecular_structure_classifier                 Molecular_structure_classifier;

      typedef typename Molecular_interface_builder::Bicolor_interface                              Bicolor_interface;

      typedef typename Molecular_interface_builder::Mediated_interface                             Mediated_interface;

      typedef typename Molecular_interface_builder::Tricolor_interface                             Tricolor_interface;

      typedef typename Molecular_interface_builder::Molecular_structure_traits                     Molecular_structure_traits;

      typedef typename Molecular_structure_traits::Partner_labels_traits                           Partner_labels_traits;

      typedef typename Molecular_structure_traits::Mediator_labels_traits                          Mediator_labels_traits;

      typedef typename Partner_labels_traits::Label                                                Partner_label;

      typedef typename Mediator_labels_traits::Label                                               Mediator_label;

    private:

      typedef typename Molecular_structure_traits::Partner_labels_forest              Partner_labels_forest;

      typedef typename Molecular_structure_traits::Mediator_labels_forest             Mediator_labels_forest;

      typedef typename Molecular_model_classifier::Alpha_complex                      Alpha_complex;

      typedef SBL::Modules::T_Molecular_interface_builder_module_statistics
      <Molecular_structure_classifier>                                                Interface_statistics;

      struct Cell_complex_2_traits;

      //! Directed acyclic graph representing the shelling diagram of an interface (see \refPackage{Cell_complex_shelling_diagram}).
      typedef SBL::CADS::T_Cell_complex_shelling_diagram
      <typename Cell_complex_2_traits::Cell>                                          Interface_shelling_forest;
    
      typedef std::map<boost::tuple<Partner_label, Partner_label>,
		       Bicolor_interface>                                             Bicolor_interfaces_map;
    
      typedef std::map<boost::tuple<Partner_label, Partner_label, Mediator_label>,
		       Mediated_interface>                                            Mediated_interfaces_map;
    
      typedef std::map<boost::tuple<Partner_label, Partner_label, Mediator_label>,
		       Tricolor_interface>                                            Tricolor_interfaces_map;

      typedef SBL::Modules::T_Bicolor_interface_oserialization<Molecular_interface_builder> Bicolor_interface_oserialization;

      typedef SBL::Modules::T_Mediated_interface_oserialization<Molecular_interface_builder> Mediated_interface_oserialization;

      typedef SBL::Modules::T_Tricolor_interface_oserialization<Molecular_interface_builder> Tricolor_interface_oserialization;
    
      //! \name Attributes
      //! @{

    private:

      //! Output builder
      Molecular_interface_builder* m_interface_builder;

      Bicolor_interfaces_map       m_bicolor_interfaces;

      Mediated_interfaces_map      m_mediated_interfaces;

      Tricolor_interfaces_map      m_tricolor_interfaces;

      Partner_labels_forest        m_partners_forest;

      Mediator_labels_forest       m_mediators_forest;
      
      Interface_statistics         m_statistics;

      bool                         m_extra_interfaces;

      bool                         m_interface_shelling;
      
      //! @}
      //! \name Constructors
      //! @{
    
    public:
  
      //! Constructs the module.
      inline T_Molecular_interface_builder_module(void);
  
      //! Constructs the module.
      inline T_Molecular_interface_builder_module(const Self& other);

      //! \cond INTERNAL_PUBLIC_METHODS \brief Destructs the alpha-complex.
      inline ~T_Molecular_interface_builder_module(void);
      //! \endcond

      //! @}
      //! \name Accessors
      //! @{
    
    public:

      //! Const access to the alpha-complex.
      inline const Molecular_interface_builder& get_interface_builder(void)const;

      //! Access to the alpha-complex.
      inline Molecular_interface_builder& get_interface_builder(void);

      //! Access to a bicolor interface.
      inline Bicolor_interface& get_bicolor_interface(Partner_label partner_1, Partner_label partner_2);

      //! Const access to a bicolor interface.
      inline const Bicolor_interface& get_bicolor_interface(Partner_label partner_1, Partner_label partner_2)const;

      //! Access to a mediated interface.
      inline Mediated_interface& get_mediated_interface(Partner_label partner_1, Partner_label partner_2, 
							Mediator_label mediator);

      //! Const access to a mediated interface.
      inline const Mediated_interface& get_mediated_interface(Partner_label partner_1, Partner_label partner_2, 
							      Mediator_label mediator)const;

      //! Access to a tricolor interface.
      inline Tricolor_interface& get_tricolor_interface(Partner_label partner_1, Partner_label partner_2, 
							Mediator_label mediator);

      //! Const access to a tricolor interface.
      inline const Tricolor_interface& get_tricolor_interface(Partner_label partner_1, Partner_label partner_2, 
							      Mediator_label mediator)const;

      //! @}
      //! \name Computing Statistics
      //! @{
    

    private:

      template <class Interface>
      inline void print_interface_particles_statistics(const Interface& interface, std::ostream& out)const;

      template <class Interface>
      inline void print_interface_area_statistics(const Interface& interface, std::ostream& out)const;

      template <class Interface>
      inline void  print_interface_area_statistics(const Interface& interface, 
						   Partner_label partner_1, Partner_label partner_2, Mediator_label mediator, 
						   std::ostream& out)const;
      
      template <class Interface>
      inline void print_interface_area_statistics(const Interface& interface, Mediator_label mediator, std::ostream& out)const;
    

      template <class Interface>
      inline void print_interface_perimeter_statistics(const Interface& interface, std::ostream& out)const;

      template <class Interface>
      inline void print_interface_curvature_statistics(const Interface& interface, std::ostream& out, bool is_signed)const;

      template <class Interface>
      inline void print_interface_signed_curvature_statistics(const Interface& interface, std::ostream& out)const;

      template <class Interface>
      inline void print_interface_unsigned_curvature_statistics(const Interface& interface, std::ostream& out)const;

      //! Print high level statistics on the input bicolor interface.
      inline void print_bicolor_interface_statistics(const Bicolor_interface& bi, std::ostream& out)const;
      
      //! Print high level statistics on the input mediated interface.
      inline void print_mediated_interface_statistics(const Mediated_interface& mi, std::ostream& out)const;
      
      //! Print high level statistics on the input tricolor interface.
      inline void print_tricolor_interface_statistics(const Tricolor_interface& ti, std::ostream& out)const;

      inline void print_interface_shelling_statistics(const Interface_shelling_forest& shelling, std::ostream& out)const;
      

      //! @}
      //! \name Requirements
      //! @{
    
    public:

      inline std::string get_output_prefix(void)const;

      //! Report high-level statistics on the built alpha-complex.
      inline void statistics(std::ostream& out);

      //! Report the alpha-complex in an output file.
      inline void report(const std::string& prefix);

      inline void run(typename Base::Module_input& input, bool verbose, std::ostream& out);

      //! @}

    };//end class T_Molecular_interface_builder_module
  
    //Implementation

    template <class MolecularInterfaceBuilderModuleTraits>
    struct T_Molecular_interface_builder_module<MolecularInterfaceBuilderModuleTraits>::
      Molecular_interface_builder_input : public Base::Module_input
    {

      Molecular_structure_classifier* structure_classifier;

    public:

      inline Molecular_interface_builder_input(void)
	: structure_classifier(NULL)
      {
      }

      inline Molecular_interface_builder_input(const Molecular_interface_builder_input& other)
	: structure_classifier(other.structure_classifier)
      {
      }  

    };//end struct Molecular_interface_builder_input

    //! Traits class defining base types and static methods on a 2D cell complex representing a molecular interface (see \refPackage{Cell_complex_shelling_diagram}).
    template <class MolecularInterfaceBuilderModuleTraits>
    struct T_Molecular_interface_builder_module<MolecularInterfaceBuilderModuleTraits>::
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
	typename Molecular_structure_classifier::Contact contact;
    
	//! @}
	//! \name Constructors
	//! @{

      public:

	//! Initialize with the input contact.
	inline Cell(const typename Molecular_structure_classifier::Contact& c):contact(c){}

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
	  typename Molecular_structure_classifier::Particle_handle c1 = c.contact.get<0>();
	  typename Molecular_structure_classifier::Particle_handle c2 = c.contact.get<1>();
	  if(*c2 < *c1)
	    std::swap(c1, c2);
	  typename Molecular_structure_classifier::Particle_handle d1 = d.contact.get<0>();
	  typename Molecular_structure_classifier::Particle_handle d2 = d.contact.get<1>();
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
	inline result_type operator()(const typename Molecular_structure_classifier::Contact& contact)const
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


    };//end struct Cell_complex_2_traits

    template <class MolecularInterfaceBuilderModuleTraits>
    T_Molecular_interface_builder_module<MolecularInterfaceBuilderModuleTraits>::
    T_Molecular_interface_builder_module(void)
      : Base("Molecular Interface Builder"),
	m_interface_builder(NULL)
    {
      this->get_options()->add_options()
	("extra-interfaces",
	 boost::program_options::value<bool>(&this->m_extra_interfaces)->default_value(false)->implicit_value(true), "Report only interfaces between labels having no common ancestors")
	("interface-shelling",
	 boost::program_options::value<bool>(&this->m_interface_shelling)->default_value(false)->implicit_value(true), "Do the shelling of each non empty tricolor interface");
    }

    template <class MolecularInterfaceBuilderModuleTraits>
    T_Molecular_interface_builder_module<MolecularInterfaceBuilderModuleTraits>::
    T_Molecular_interface_builder_module(const Self& other)
      : Base(),
	m_interface_builder(NULL),
	m_extra_interfaces(other.m_extra_interfaces),
	m_interface_shelling(other.m_interface_shelling)
    {
    }
  
    //! \cond INTERNAL_PUBLIC_METHODS
    template <class MolecularInterfaceBuilderModuleTraits>
    T_Molecular_interface_builder_module<MolecularInterfaceBuilderModuleTraits>::
    ~T_Molecular_interface_builder_module(void)
    {
      if(this->m_interface_builder != NULL) 
	delete this->m_interface_builder;
      this->m_interface_builder = NULL;
    }
    //! \endcond

    template <class MolecularInterfaceBuilderModuleTraits>
    const typename T_Molecular_interface_builder_module<MolecularInterfaceBuilderModuleTraits>::Molecular_interface_builder&
    T_Molecular_interface_builder_module<MolecularInterfaceBuilderModuleTraits>::
    get_interface_builder(void)const
    {
      assert(this->m_interface_builder != NULL);
      return *this->m_interface_builder;
    }

    template <class MolecularInterfaceBuilderModuleTraits>
    typename T_Molecular_interface_builder_module<MolecularInterfaceBuilderModuleTraits>::Molecular_interface_builder&
    T_Molecular_interface_builder_module<MolecularInterfaceBuilderModuleTraits>::
    get_interface_builder(void)
    {
      assert(this->m_interface_builder != NULL);
      return *this->m_interface_builder;
    }

    template <class MolecularInterfaceBuilderModuleTraits>
    typename T_Molecular_interface_builder_module<MolecularInterfaceBuilderModuleTraits>::Bicolor_interface&
    T_Molecular_interface_builder_module<MolecularInterfaceBuilderModuleTraits>::
    get_bicolor_interface(Partner_label partner_1, Partner_label partner_2)
    {
      if(partner_2 < partner_1)
	std::swap(partner_1, partner_2);
      assert(this->m_bicolor_interfaces.find(boost::make_tuple(partner_1, partner_2)) != this->m_bicolor_interfaces.end());
      return this->m_bicolor_interfaces.find(boost::make_tuple(partner_1, partner_2))->second;
    }

    template <class MolecularInterfaceBuilderModuleTraits>
    const typename T_Molecular_interface_builder_module<MolecularInterfaceBuilderModuleTraits>::Bicolor_interface&
    T_Molecular_interface_builder_module<MolecularInterfaceBuilderModuleTraits>::
    get_bicolor_interface(Partner_label partner_1, Partner_label partner_2)const
    {
      if(partner_2 < partner_1)
	std::swap(partner_1, partner_2);
      assert(this->m_bicolor_interfaces.find(boost::make_tuple(partner_1, partner_2)) != this->m_bicolor_interfaces.end());
      return this->m_bicolor_interfaces.find(boost::make_tuple(partner_1, partner_2))->second;
    }

    template <class MolecularInterfaceBuilderModuleTraits>
    typename T_Molecular_interface_builder_module<MolecularInterfaceBuilderModuleTraits>::Mediated_interface&
    T_Molecular_interface_builder_module<MolecularInterfaceBuilderModuleTraits>::
    get_mediated_interface(Partner_label partner_1, Partner_label partner_2,  Mediator_label mediator)
    {
      if(partner_2 < partner_1)
	std::swap(partner_1, partner_2);
      assert(this->m_mediated_interfaces.find(boost::make_tuple(partner_1, partner_2, mediator)) != this->m_mediated_interfaces.end());
      return this->m_mediated_interfaces.find(boost::make_tuple(partner_1, partner_2, mediator))->second;
    }

    template <class MolecularInterfaceBuilderModuleTraits>
    const typename T_Molecular_interface_builder_module<MolecularInterfaceBuilderModuleTraits>::Mediated_interface&
    T_Molecular_interface_builder_module<MolecularInterfaceBuilderModuleTraits>::
    get_mediated_interface(Partner_label partner_1, Partner_label partner_2,  Mediator_label mediator)const
    {
      if(partner_2 < partner_1)
	std::swap(partner_1, partner_2);
      assert(this->m_mediated_interfaces.find(boost::make_tuple(partner_1, partner_2, mediator)) != this->m_mediated_interfaces.end());
      return this->m_mediated_interfaces.find(boost::make_tuple(partner_1, partner_2, mediator))->second;
    }

    template <class MolecularInterfaceBuilderModuleTraits>
    typename T_Molecular_interface_builder_module<MolecularInterfaceBuilderModuleTraits>::Tricolor_interface&
    T_Molecular_interface_builder_module<MolecularInterfaceBuilderModuleTraits>::
    get_tricolor_interface(Partner_label partner_1, Partner_label partner_2, Mediator_label mediator)
    {
      if(partner_2 < partner_1)
	std::swap(partner_1, partner_2);
      assert(this->m_tricolor_interfaces.find(boost::make_tuple(partner_1, partner_2, mediator)) != this->m_tricolor_interfaces.end());
      return this->m_tricolor_interfaces.find(boost::make_tuple(partner_1, partner_2, mediator))->second;
    }

    template <class MolecularInterfaceBuilderModuleTraits>
    const typename T_Molecular_interface_builder_module<MolecularInterfaceBuilderModuleTraits>::Tricolor_interface&
    T_Molecular_interface_builder_module<MolecularInterfaceBuilderModuleTraits>::
    get_tricolor_interface(Partner_label partner_1, Partner_label partner_2, Mediator_label mediator)const
    {
      if(partner_2 < partner_1)
	std::swap(partner_1, partner_2);
      assert(this->m_tricolor_interfaces.find(boost::make_tuple(partner_1, partner_2, mediator)) != this->m_tricolor_interfaces.end());
      return this->m_tricolor_interfaces.find(boost::make_tuple(partner_1, partner_2, mediator))->second;
    }
      
    template <class MolecularInterfaceBuilderModuleTraits>
    template <class Interface>
    void
    T_Molecular_interface_builder_module<MolecularInterfaceBuilderModuleTraits>::
    print_interface_particles_statistics(const Interface& interface, std::ostream& out)const
    {
      out << "-- number of particles per connected component" << std::endl;
      out << "-- --";
      for(typename Interface::Connected_components_iterator
	    it = interface.connected_components_begin();
	  it !=  interface.connected_components_end(); it++)
	out << " " << it->get_number_of_particles(); 
      out << std::endl << "-- -- Total: " << interface.get_number_of_particles() << std::endl;
    }
      
    template <class MolecularInterfaceBuilderModuleTraits>
    template <class Interface>
    void
    T_Molecular_interface_builder_module<MolecularInterfaceBuilderModuleTraits>::
    print_interface_area_statistics(const Interface& interface, std::ostream& out)const
    {
      const Alpha_complex& alpha_complex = this->m_interface_builder->get_structure_classifier().get_model_classifier().get_geometric_model();

      double total_area = 0;
      out << "-- number of contacts per connected component with interface area (in squared Angstrom): " << std::endl;
      out << "-- --";
      for(typename Interface::Connected_components_iterator
	    it = interface.connected_components_begin();
	  it !=  interface.connected_components_end(); it++)
	{
	  double area = this->m_statistics.compute_area(alpha_complex, it->contacts_begin(), 
							it->contacts_end(), interface.get_first_partner());
	  total_area += area;
	  out << " (" << it->get_number_of_contacts()
	      << ", " << area << ")";
	}
      out << std::endl << "-- -- Total: (" << interface.get_number_of_contacts() 
	  << ", " << total_area << ")" << std::endl;
      
    }
      
    template <class MolecularInterfaceBuilderModuleTraits>
    template <class Interface>
    void
    T_Molecular_interface_builder_module<MolecularInterfaceBuilderModuleTraits>::
    print_interface_area_statistics(const Interface& interface, Partner_label partner_1, Partner_label partner_2, Mediator_label mediator, std::ostream& out)const
    {
      const Alpha_complex& alpha_complex = this->m_interface_builder->get_structure_classifier().get_model_classifier().get_geometric_model();
      double total_area = 0;
      out << "-- number of contacts (" 
	  << Partner_labels_traits::to_string(partner_1) 
	  << " side) per connected component with interface area (in squared Angstrom): " << std::endl;
      out << "-- --";
      for(typename Interface::Connected_components_iterator
	    it = interface.connected_components_begin();
	  it !=  interface.connected_components_end(); it++)
	if(it->get_number_of_contacts(partner_1, mediator) > 0 || it->get_number_of_contacts(partner_1, partner_2) > 0) 
	  {
	    double area = this->m_statistics.compute_area(alpha_complex, it->contacts_begin(), 
							  it->contacts_end(), partner_1);
	    total_area += area;
	    out << " (" << (it->get_number_of_contacts(partner_1, mediator) + it->get_number_of_contacts(partner_1, partner_2))
		<< ", " << area
		<< ")";
	  }
      out << std::endl << "-- -- Total: (" 
	  << (interface.get_number_of_contacts(partner_1, mediator) + interface.get_number_of_contacts(partner_1, partner_2)) 
	  << ", " << total_area << ")" << std::endl;      
    }
      
    template <class MolecularInterfaceBuilderModuleTraits>
    template <class Interface>
    void
    T_Molecular_interface_builder_module<MolecularInterfaceBuilderModuleTraits>::
    print_interface_area_statistics(const Interface& interface, Mediator_label mediator, std::ostream& out)const
    {
      this->print_interface_area_statistics(interface, interface.get_first_partner(), interface.get_second_partner(), mediator, out);
      this->print_interface_area_statistics(interface, interface.get_second_partner(), interface.get_first_partner(), mediator, out);    
    }
      
    template <class MolecularInterfaceBuilderModuleTraits>
    template <class Interface>
    void
    T_Molecular_interface_builder_module<MolecularInterfaceBuilderModuleTraits>::
    print_interface_perimeter_statistics(const Interface& interface, std::ostream& out)const
    {
      const Alpha_complex& alpha_complex = this->m_interface_builder->get_structure_classifier().get_model_classifier().get_geometric_model();
      double total_perimeter = 0;
      out << "-- size of frontier per connected component with perimeter (in Angstrom): " << std::endl;
      out << "-- --";
      for(typename Interface::Connected_components_iterator
	    it = interface.connected_components_begin(); it !=  interface.connected_components_end(); it++)
	{
	  double perimeter = this->m_statistics.compute_perimeter(alpha_complex, it->frontier_begin(), 
								  it->frontier_end());
	  total_perimeter += perimeter;
	  out << " (" << it->get_size_of_frontier()
	      << ", " << perimeter << ")";
	}
      out << std::endl << "-- -- Total: (" << interface.get_size_of_frontier()
	  << ", " << total_perimeter << ")" << std::endl;
    
    }
      
    template <class MolecularInterfaceBuilderModuleTraits>
    template <class Interface>
    void
    T_Molecular_interface_builder_module<MolecularInterfaceBuilderModuleTraits>::
    print_interface_curvature_statistics(const Interface& interface, std::ostream& out, bool is_signed)const
    {    
      const Alpha_complex& alpha_complex = this->m_interface_builder->get_structure_classifier().get_model_classifier().get_geometric_model();
      double mean_curvatures_1 = 0;
      double mean_curvatures_2 = 0;
      if(is_signed)
	out << "-- mean signed curvature per connected component (both sides): " << std::endl;
      else
	out << "-- mean unsigned curvature per connected component (both sides): " << std::endl;
      out << "-- -- ";
      
      for(typename Interface::Connected_components_iterator
	    it = interface.connected_components_begin(); it !=  interface.connected_components_end(); it++)
	{
	  double mean_curvature_cc_1, mean_curvature_cc_2;
	  if(is_signed)
	    {
	      mean_curvature_cc_1 = this->m_statistics.compute_mean_signed_curvature(interface.get_first_partner(), 
										      (*it).not_frontier_begin(), (*it).not_frontier_end(), 
										      alpha_complex);
	      mean_curvature_cc_2 = this->m_statistics.compute_mean_signed_curvature(interface.get_second_partner(), 
										     (*it).not_frontier_begin(), (*it).not_frontier_end(), 
										     alpha_complex);
	    }
	  else
	    {
	      mean_curvature_cc_1 = this->m_statistics.compute_mean_unsigned_curvature(interface.get_first_partner(), 
										       (*it).not_frontier_begin(), (*it).not_frontier_end(), 
										       alpha_complex);
	      mean_curvature_cc_2 = this->m_statistics.compute_mean_unsigned_curvature(interface.get_second_partner(), 
										       (*it).not_frontier_begin(), (*it).not_frontier_end(), 
										       alpha_complex);
	    }
	  mean_curvatures_1 += mean_curvature_cc_1;
	  mean_curvatures_2 += mean_curvature_cc_2;
	  out << " (" << mean_curvature_cc_1 << ", " << mean_curvature_cc_2 << ")";
	}
      out << std::endl << "-- -- Total: (" 
	  << mean_curvatures_1 << ", " << mean_curvatures_2 << ")" << std::endl;    
    }

    template <class MolecularInterfaceBuilderModuleTraits>
    template <class Interface>
    void
    T_Molecular_interface_builder_module<MolecularInterfaceBuilderModuleTraits>::
    print_interface_signed_curvature_statistics(const Interface& interface, std::ostream& out)const
    {    
      this->print_interface_curvature_statistics(interface, out, true);
    }

    template <class MolecularInterfaceBuilderModuleTraits>
    template <class Interface>
    void
    T_Molecular_interface_builder_module<MolecularInterfaceBuilderModuleTraits>::
    print_interface_unsigned_curvature_statistics(const Interface& interface, std::ostream& out)const
    {    
      this->print_interface_curvature_statistics(interface, out, false);
    }
      
    template <class MolecularInterfaceBuilderModuleTraits>
    void
    T_Molecular_interface_builder_module<MolecularInterfaceBuilderModuleTraits>::
    print_bicolor_interface_statistics(const Bicolor_interface& bi, std::ostream& out)const
    {
      if(bi.is_empty())
	{
	  out  << std::endl << "Empty bicolor interface "
	       << Partner_labels_traits::to_string(bi.get_first_partner())
	       << Partner_labels_traits::to_string(bi.get_second_partner())
	       << std::endl;
	  return;
	}

      out  << std::endl << "Bicolor interface "
	   << Partner_labels_traits::to_string(bi.get_first_partner())
	   << Partner_labels_traits::to_string(bi.get_second_partner())
	   << " statistics:" << std::endl;
      out << "-- number of connected components: "
			 << bi.get_number_of_connected_components() << std::endl;
      
      this->print_interface_particles_statistics(bi, out);
      this->print_interface_area_statistics(bi, out);
      this->print_interface_perimeter_statistics(bi, out);
      this->print_interface_signed_curvature_statistics(bi, out);
      this->print_interface_unsigned_curvature_statistics(bi, out);
    

  }
      
    template <class MolecularInterfaceBuilderModuleTraits>
    void
    T_Molecular_interface_builder_module<MolecularInterfaceBuilderModuleTraits>::
    print_mediated_interface_statistics(const Mediated_interface& mi, std::ostream& out)const
    {

      if(mi.is_empty())
	{
	  out  << std::endl << "Empty mediated interface "
	       << Partner_labels_traits::to_string(mi.get_first_partner())
	       << Mediator_labels_traits::to_string(mi.get_mediator())
	       << "-"
	       << Partner_labels_traits::to_string(mi.get_second_partner())
	       << Mediator_labels_traits::to_string(mi.get_mediator())
	       << std::endl;
	  return;
	}

      out  << std::endl << "Mediated interface "
	   << Partner_labels_traits::to_string(mi.get_first_partner())
	   << Mediator_labels_traits::to_string(mi.get_mediator())
	   << "-"
	   << Partner_labels_traits::to_string(mi.get_second_partner())
	   << Mediator_labels_traits::to_string(mi.get_mediator())
	   << " statistics:" << std::endl;
      out << "-- number of connected components: "
			 << mi.get_number_of_connected_components() << std::endl;

      this->print_interface_particles_statistics(mi, out);
      this->print_interface_area_statistics(mi, mi.get_mediator(), out);
      this->print_interface_perimeter_statistics(mi, out);
      this->print_interface_signed_curvature_statistics(mi, out);
      this->print_interface_unsigned_curvature_statistics(mi, out);

    }
      
    template <class MolecularInterfaceBuilderModuleTraits>
    void
    T_Molecular_interface_builder_module<MolecularInterfaceBuilderModuleTraits>::
    print_tricolor_interface_statistics(const Tricolor_interface& ti, std::ostream& out)const
    {

      if(ti.is_empty())
	{
	  out  << std::endl << "Empty tricolor interface "
	       << Partner_labels_traits::to_string(ti.get_first_partner())
	       << Partner_labels_traits::to_string(ti.get_second_partner())
	       << Mediator_labels_traits::to_string(ti.get_mediator())
	       << std::endl;
	  return;
	}

      out  << std::endl << "Tricolor interface "
	   << Partner_labels_traits::to_string(ti.get_first_partner())
	   << Partner_labels_traits::to_string(ti.get_second_partner())
	   << Mediator_labels_traits::to_string(ti.get_mediator())
	   << " statistics:" << std::endl;
      out << "-- number of connected components: "
			 << ti.get_number_of_connected_components() << std::endl;

      this->print_interface_particles_statistics(ti, out);
      this->print_interface_area_statistics(ti, ti.get_mediator(), out);
      this->print_interface_perimeter_statistics(ti, out);
      this->print_interface_signed_curvature_statistics(ti, out);
      this->print_interface_unsigned_curvature_statistics(ti, out);
    }
      
    template <class MolecularInterfaceBuilderModuleTraits>
    void
    T_Molecular_interface_builder_module<MolecularInterfaceBuilderModuleTraits>::
    print_interface_shelling_statistics(const Interface_shelling_forest& shelling, std::ostream& out)const
    {
      out << std::endl << "Interface Shelling: " << std::endl;
      out << "-- maximal shelling order: " << shelling.get_maximal_shelling_order() << std::endl;
      out << "-- number of connected components per shelling order: " << std::endl;
      out << "-- --";
      for(unsigned i = 1; i <= shelling.get_maximal_shelling_order(); i++)
	out << " " << shelling.get_number_of_shells_of_same_order(i);
      out << std::endl;
      out << "-- number of cells per shelling order: " << std::endl;
      out << "-- --";
      unsigned n = 0;
      for(unsigned i = 1; i <= shelling.get_maximal_shelling_order(); i++)
	{
	  n += shelling.get_number_of_cells_of_shelling_order(i);
	  out << " " << shelling.get_number_of_cells_of_shelling_order(i);
	}
      out << std::endl;
      out << "-- -- Total: " << n << std::endl;

    }

    template <class MolecularInterfaceBuilderModuleTraits>
    std::string
    T_Molecular_interface_builder_module<MolecularInterfaceBuilderModuleTraits>::
    get_output_prefix(void)const
    {
      return "";
    }

    template <class MolecularInterfaceBuilderModuleTraits>
    void
    T_Molecular_interface_builder_module<MolecularInterfaceBuilderModuleTraits>::
    run(typename Base::Module_input& input, bool verbose, std::ostream& out)
    {
      Module_input& input_spe = (Module_input&)input;
      assert(input_spe.structure_classifier != NULL);

      this->m_bicolor_interfaces.clear();
      this->m_mediated_interfaces.clear();
      this->m_tricolor_interfaces.clear();

      if(this->m_interface_builder != NULL)
	delete this->m_interface_builder;
      this->m_interface_builder = new Molecular_interface_builder(*input_spe.structure_classifier);

      for(typename Partner_labels_forest::Labels_iterator it = this->m_partners_forest.labels_begin(); it != this->m_partners_forest.labels_end(); it++)
	for(typename Partner_labels_forest::Labels_iterator jt = it; jt != this->m_partners_forest.labels_end(); jt++)
	  if(it != jt)
	    {
	      Partner_label partner_1 = *it;
	      Partner_label partner_2 = *jt;
	      if(partner_2 < partner_1)
		std::swap(partner_1, partner_2);
	      
	      if(this->m_partners_forest.is_ancestor(partner_1, partner_2) || this->m_partners_forest.is_ancestor(partner_2, partner_1))
		continue;
	      
	      this->m_bicolor_interfaces.insert(std::make_pair(boost::make_tuple(partner_1, partner_2), 
							       this->m_interface_builder->get_bicolor_interface(partner_1, partner_2)));
	  
	      for(typename Mediator_labels_forest::Labels_iterator kt = this->m_mediators_forest.labels_begin(); kt != this->m_mediators_forest.labels_end(); kt++)
		{
		  Mediator_label mediator = *kt;

		  this->m_mediated_interfaces.insert(std::make_pair(boost::make_tuple(partner_1, partner_2, mediator), 
								    this->m_interface_builder->get_mediated_interface(partner_1, partner_2, mediator)));
		  
		  this->m_tricolor_interfaces.insert(std::make_pair(boost::make_tuple(partner_1, partner_2, mediator), 
								    this->m_interface_builder->get_tricolor_interface(partner_1, partner_2, mediator)));
		}
	    }
    
    }


    template <class MolecularInterfaceBuilderModuleTraits>
    void
    T_Molecular_interface_builder_module<MolecularInterfaceBuilderModuleTraits>::
    statistics(std::ostream& out)
    {
      if(this->m_interface_builder == NULL)
	return;

      out << "Statistics on the interfaces..." << std::endl;

      for(typename Partner_labels_forest::Labels_iterator it = this->m_partners_forest.labels_begin(); it != this->m_partners_forest.labels_end(); it++)
	for(typename Partner_labels_forest::Labels_iterator jt = it; jt != this->m_partners_forest.labels_end(); jt++)
	  if(it != jt)
	    {
	      Partner_label partner_1 = *it;
	      Partner_label partner_2 = *jt;
	      if(partner_2 < partner_1)
		std::swap(partner_1, partner_2);

	  
	      if(this->m_extra_interfaces)
	      	{
	      	  Partner_label it_root = partner_1;
	      	  while(Partner_labels_traits::get_parent_of(it_root) != it_root)
	      	    it_root = Partner_labels_traits::get_parent_of(it_root);
	      	  Partner_label jt_root = partner_2;
	      	  while(Partner_labels_traits::get_parent_of(jt_root) != jt_root)
	      	    jt_root = Partner_labels_traits::get_parent_of(jt_root);
	      	  if(it_root == jt_root)
	      	    continue;
	      	} 

	      this->print_bicolor_interface_statistics(this->get_bicolor_interface(partner_1, partner_2), out);
		

	      for(typename Mediator_labels_forest::Labels_iterator kt = this->m_mediators_forest.labels_begin(); kt != this->m_mediators_forest.labels_end(); kt++)
		{
		  Mediator_label mediator = *kt;

		  this->print_mediated_interface_statistics(this->get_mediated_interface(partner_1, partner_2, mediator), out);
		  this->print_tricolor_interface_statistics(this->get_tricolor_interface(partner_1, partner_2, mediator), out);
		  if(this->m_interface_shelling && !this->get_tricolor_interface(partner_1, partner_2, mediator).is_empty())
		    {
		      Interface_shelling_forest shelling;
		      shelling.template build<Cell_complex_2_traits>(this->get_tricolor_interface(partner_1, partner_2, mediator));
		      this->print_interface_shelling_statistics(shelling, out);
		    }
		}

	    }

    }

    template <class MolecularInterfaceBuilderModuleTraits>
    void
    T_Molecular_interface_builder_module<MolecularInterfaceBuilderModuleTraits>::
    report(const std::string& prefix)
    {
      if(this->m_interface_builder == NULL)
	return;

      const Alpha_complex& alpha_complex = this->m_interface_builder->get_structure_classifier().get_model_classifier().get_geometric_model();

      for(typename Partner_labels_forest::Labels_iterator it = this->m_partners_forest.labels_begin(); it != this->m_partners_forest.labels_end(); it++)
	for(typename Partner_labels_forest::Labels_iterator jt = it; jt != this->m_partners_forest.labels_end(); jt++)
	  if(it != jt)
	    {
	      Partner_label partner_1 = *it;
	      Partner_label partner_2 = *jt;
	      if(partner_2 < partner_1)
		std::swap(partner_1, partner_2);
	  
	      if(this->m_extra_interfaces)
	      	{
	      	  Partner_label it_root = partner_1;
	      	  while(Partner_labels_traits::get_parent_of(it_root) != it_root)
	      	    it_root = Partner_labels_traits::get_parent_of(it_root);
	      	  Partner_label jt_root = partner_2;
	      	  while(Partner_labels_traits::get_parent_of(jt_root) != jt_root)
	      	    jt_root = Partner_labels_traits::get_parent_of(jt_root);
	      	  if(it_root == jt_root)
	      	    continue;
	      	} 

	      
	      Bicolor_interface_oserialization bio(this->get_bicolor_interface(partner_1, partner_2), alpha_complex);

	      std::list<Mediated_interface_oserialization> mios;
	      std::list<Tricolor_interface_oserialization> tios;
	      bool is_existing = !this->get_bicolor_interface(partner_1, partner_2).is_empty();

	      for(typename Mediator_labels_forest::Labels_iterator kt = this->m_mediators_forest.labels_begin(); kt != this->m_mediators_forest.labels_end(); kt++)
		{
		  Mediator_label mediator = *kt;
		  
		  mios.push_back(Mediated_interface_oserialization(this->get_mediated_interface(partner_1, partner_2, mediator), alpha_complex));
		  tios.push_back(Tricolor_interface_oserialization(this->get_tricolor_interface(partner_1, partner_2, mediator), alpha_complex));
		  
		  if(!this->get_mediated_interface(partner_1, partner_2, mediator).is_empty() || 
		     !this->get_tricolor_interface(partner_1, partner_2, mediator).is_empty())
		    is_existing = true;
		}

	      if(is_existing)
		{
		  std::string f_name =
		    prefix + "_" + 
		    Partner_labels_traits::to_string(partner_1) + Partner_labels_traits::to_string(partner_2) +
		    "__interfaces.xml";
		  std::ofstream xml_out(f_name.c_str());
		  boost::archive::xml_oarchive* xml = new boost::archive::xml_oarchive(xml_out);
	  
		  if(!this->get_bicolor_interface(partner_1, partner_2).is_empty())
		    {
		      std::string bio_name = Partner_labels_traits::to_string(partner_1) + Partner_labels_traits::to_string(partner_2) + "_interface_output";
		      *xml << boost::serialization::make_nvp(bio_name.c_str(), bio);
		    }

		  typename std::list<Mediated_interface_oserialization>::const_iterator mios_it = mios.begin();
		  typename std::list<Tricolor_interface_oserialization>::const_iterator tios_it = tios.begin();
		  for(; mios_it != mios.end() && tios_it != tios.end(); mios_it++, tios_it++)
		    {
		      if(!mios_it->interface.is_empty())
			{
			  std::string mio_name = 
			    Partner_labels_traits::to_string(partner_1) + Mediator_labels_traits::to_string(mios_it->interface.get_mediator()) + "-" +
			    Partner_labels_traits::to_string(partner_2) + Mediator_labels_traits::to_string(mios_it->interface.get_mediator()) +
			    "_interface_output";
			  *xml << boost::serialization::make_nvp(mio_name.c_str(), *mios_it);
			}
		      if(!tios_it->interface.is_empty())
			{
			  std::string ti_name = 
			    Partner_labels_traits::to_string(partner_1) + Partner_labels_traits::to_string(partner_2) +
			    Mediator_labels_traits::to_string(tios_it->interface.get_mediator());
			  std::string tio_name = ti_name + "_interface_output";
			  *xml << boost::serialization::make_nvp(tio_name.c_str(), *tios_it);

			  if(this->m_interface_shelling)
			    {
			      std::string f_name_dot = prefix + ti_name + "_interface-shelling.dot";
			      std::string f_name_so_xml = prefix + ti_name + "_interface-shelling.xml";
			      std::ofstream dot_out(f_name_dot.c_str());
			      std::ofstream so_xml_out(f_name_so_xml.c_str());
			      boost::archive::xml_oarchive* so_xml = new boost::archive::xml_oarchive(so_xml_out);
			      Interface_shelling_forest shelling;
			      shelling.template build<Cell_complex_2_traits>(tios_it->interface);
			      shelling.print(dot_out);
			      std::string so_name = ti_name + "_interface_shelling";
			      *so_xml <<  boost::serialization::make_nvp(so_name.c_str(), shelling);
			      delete so_xml;
			      so_xml_out.close();
			      dot_out.close();
			    }
			}
		    }

		  delete xml;
		  xml_out.close();
		}

	    }
    }

  }//end namespace Modules

}//end namespace SBL

#endif
