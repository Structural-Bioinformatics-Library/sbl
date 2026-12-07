// Copyright (c) 2008-2014 Inria Sophia Antipolis - Méditerranée (France).
// All rights reserved.
//
// This file is part of the STRUCTURAL BIOINFORMATICS LIBRARY (SBL, see http://sbl.inria.fr).
// Inria freely grants, for the duration of the copyright, the worldwide non-exclusive right
// to use this file for non-commercial research purposes only.
// This file remains at your institution and is not published, distributed, 
// or otherwise transferred or made available to other than institution employees
// and students involved in research under your supervision.
//
// NO COMMERCIAL USE, EXPLOITATION NOR DISTRIBUTION IS AUTHORIZED BY THIS LICENSE. 
// PLEASE CONTACT Inria IF SUCH USE IS DESIRED (sbl-contact@inria.fr).
//
// This file is provided "as is" and user undertakes to use the file on its own and entire liability. 
// Any express or implied warranties, including, but not limited to, the implied warranties of merchantability 
// and fitness for a particular purpose are disclaimed.
//
// You should have received a copy of the license along with SBL (see LICENSE.txt). 
// If not, see <http://sbl.inria.fr/license>
//
// Author(s)     : Frédéric Cazals <frederic.cazals@inria.fr>
//                 Tom Dreyfus <tom.dreyfus@inria.fr>
//                
//                
#ifndef _SBL_MODULES_MOLECULAR_INTERFACES_MODULE_HPP_
#define _SBL_MODULES_MOLECULAR_INTERFACES_MODULE_HPP_

#include <algorithm>
#include <vector>

/**
   \file Molecular_interfaces_module.hpp

   \brief Module building the bicolor\, mediated and tricolor interfaces of a molecular structure.,

   \author Frederic Cazals and Tom Dreyfus
   <b>Namespace</b>: Modules\n

   <b>Dependency level</b>: 0\n

   <b>Dependency list</b>: None\n
 
   <b>External Dependency list</b> :
 */

#ifndef _SBL_MODULES_MODULE_BASE_HPP_
#include <SBL/Modules/Module_base.hpp>
#endif

#ifndef _SBL_CADS_CELL_COMPLEX_SHELLING_DIAGRAM_HPP_
#include <SBL/CADS/Cell_complex_shelling_diagram.hpp>
#endif

#ifndef _SBL_IO_CELL_COMPLEX_SHELLING_DIAGRAM_SERIALIZE_HPP_
#include <SBL/IO/Cell_complex_shelling_diagram_serialize.hpp>
#endif

#ifndef _SBL_MODULES_MOLECULAR_INTERFACES_MODULE_STATISTICS_HPP_
#include <SBL/Modules/Molecular_interfaces_module_statistics.hpp>
#endif

#ifndef _SBL_MODULES_MOLECULAR_INTERFACES_MODULE_OSERIALIZATION_HPP_
#include <SBL/Modules/Molecular_interfaces_module_oserialization.hpp>
#endif

#ifndef _SBL_IO_VMD_VIEWER_HPP_
#include <SBL/IO/VMD_viewer.hpp>
#endif

#ifndef _SBL_IO_PYMOL_VIEWER_HPP_
#include <SBL/IO/PyMOL_viewer.hpp>
#endif

#ifndef _SBL_IO_CHIMERAX_VIEWER_HPP_
#include <SBL/IO/ChimeraX_viewer.hpp>
#endif

#ifndef _SBL_IO_ALPHA_COMPLEX_OF_MOLECULAR_MODEL_MOLECULAR_VIEW_HPP_
#include <SBL/IO/Alpha_complex_of_molecular_model_molecular_view.hpp>
#endif

#ifndef _SBL_CADS_CONTAINER_OF_CONTAINERS_ITERATOR_HPP_
#include <SBL/CADS/Container_of_containers_iterator.hpp>
#endif

namespace SBL
{

  namespace IO
  {

    struct Residue_for_viewer {
      int  res_id;
      char chain_id;

      friend bool operator==(const Residue_for_viewer& r1, const Residue_for_viewer& r2) {
	return r1.res_id == r2.res_id && r1.chain_id == r2.chain_id;
      }
    };
    
    class Residue_hash {
    public:
      size_t operator()(const Residue_for_viewer &res) const 
      {
	return std::hash<char>()(res.chain_id) ^ std::hash<int>()(res.res_id);
      }
    };

    template <class Dummy> 
    class Molecular_view<T_VMD_viewer<Dummy>, Residue_for_viewer>
    {
    public:
      inline Molecular_view(T_VMD_viewer<Dummy>& viewer, const Residue_for_viewer& res)
      {
	std::ostringstream selection;
	selection << "(chain " << res.chain_id << " and resid " << res.res_id << ")";
	viewer << "set sblisexisting [info exist sblatomselect]; if {$sblisexisting} then {append sblatomselect \" or " << selection.str() << "\"} else {set sblatomselect \"" << selection.str() << "\"}\n";
      }
    };

    template <class Dummy> 
    class Molecular_view<T_PyMOL_viewer<Dummy>, Residue_for_viewer>
    {
    public:
      inline Molecular_view(T_PyMOL_viewer<Dummy>& viewer, const Residue_for_viewer& res)
      {
	viewer << "if ('selection' in locals() or 'selection' in globals()) and selection != None:\n";
	viewer << "   selection = selection + \" or (chain " << res.chain_id << " and resid " << res.res_id;	
	viewer << ")\"\n";

	viewer << "else:\n";
	viewer << "   selection = \"(chain " << res.chain_id << " and resid " << res.res_id << ")\"\n";
	viewer << "pymol.cmd.rebuild()\n";
	viewer << "pymol.cmd.delete('sele')\n";
      }
    };

    template <class Dummy>
    class Molecular_view<T_ChimeraX_viewer<Dummy>, Residue_for_viewer>
    {
    public:
      inline Molecular_view(T_ChimeraX_viewer<Dummy>& viewer, const Residue_for_viewer& res)
      {
        viewer.add_to_selection(res.chain_id, res.res_id, ' ');
      }
    };

  }// end namespace IO

  namespace Modules
  {

    //List of classes
    template <class ModuleTraits> 
    class T_Molecular_interfaces_module;
    
    /**
       \sbl_add_module{Molecular_interfaces,T_Molecular_interfaces_module,
       Module building the bicolor\, mediated and tricolor interfaces of a molecular structure.,
       Module building the bicolor\, mediated and tricolor interfaces of a molecular structure
       \details It builds from a given structure classifier an object
       SBL::Modules::T_Molecular_interfaces_module::Molecular_interfaces_builder
       that groups into data structures the contacts between two given
       partners\, and possibly contacts mediated by a mediator:

       \li SBL::Modules::T_Molecular_interfaces_module::Bicolor_interface accessible from SBL::Modules::T_Molecular_interfaces_module::get_bicolor_interface\,

       \li SBL::Modules::T_Molecular_interfaces_module::Mediated_interface accessible from SBL::Modules::T_Molecular_interfaces_module::get_mediated_interface\,

       \li SBL::Modules::T_Molecular_interfaces_module::Tricolor_interface accessible from SBL::Modules::T_Molecular_interfaces_module::get_tricolor_interface.

       These data structures offer iterators over the different
       components of the interfaces (particles of a partner or a
       mediator\, contacts between two given partners\, or mediated
       contacts\, connected components of adjacent contacts\,
       etc...). Note that while the primitive interfaces are computed
       at the construction of the
       SBL::Modules::T_Molecular_interfaces_module::Molecular_interfaces_builder
       object\, the hierarchical interfaces are computed when one wants
       to access them.

       Various statistics on the interfaces are dumped:

       \li the particles: number of connected components\, number of particles per connected component\,

       \li the contacts: number of contacts per connected component\, surface area\, perimeter and curvature of the interface\,

       \li the interface shelling (optional): integer representing how much a contact is buried in the interface.

       When reporting the results into files\, three files are created for each pair of partners:

       \li an XML file containing the full description of all the
       interfaces involving the two given partners\,

       \li a VMD file for visualizing the interfaces involving the two
       given partners; note that when the interface shelling is
       computed\, the interfaces are colored following the burying of
       the contacts\,

       \li when computing the interface shelling\, a XML file
       describing the shelling of the interfaces of the two given
       partners with all possible mediators.

       \tparam ModuleTraits Traits class defining the type SBL::Modules::T_Molecular_interfaces_module::Molecular_interfaces_builder.

       }
    */
    template <class ModuleTraits>
    class T_Molecular_interfaces_module : public SBL::Modules::Module_base
    {

      //Types

    public:

      typedef T_Molecular_interfaces_module<ModuleTraits>                              Self;

      typedef SBL::Modules::Module_base                                                Base;

      //! \name Traits Requirements
      //! @{

    public:

      //! \copydoc SBL::CSB::T_Molecular_interfaces_builder
      typedef typename ModuleTraits::Molecular_interfaces_builder                       Molecular_interfaces_builder;

      //! @}
      //! \name Other Types
      //! @{

    public:

      //! \copydoc SBL::CSB::T_Molecular_structure_classifier
      typedef typename Molecular_interfaces_builder::Molecular_structure_classifier     Molecular_structure_classifier;

      //! \copydoc SBL::CSB::T_Molecular_interfaces_builder::Bicolor_interface
      typedef typename Molecular_interfaces_builder::Bicolor_interface                  Bicolor_interface;

      //! \copydoc SBL::CSB::T_Molecular_interfaces_builder::Mediated_interface
      typedef typename Molecular_interfaces_builder::Mediated_interface                 Mediated_interface;

      //! \copydoc SBL::CSB::T_Molecular_interfaces_builder::Tricolor_interface
      typedef typename Molecular_interfaces_builder::Tricolor_interface                 Tricolor_interface;

    private:

      //! \cond INTERNAL_PUBLIC_METHODS

      class Cell_complex_2_traits;

      //! \endcond

      //! \copydoc SBL::CSB::T_Molecular_structure_classifier::Particle_traits
      typedef typename Molecular_structure_classifier::Particle_traits                 Particle_traits;

      //! \copydoc SBL::CSB::T_Molecular_structure_classifier::Molecular_geometric_model_classifier
      typedef typename Molecular_structure_classifier::Molecular_geometric_model_classifier      Molecular_geometric_model_classifier;

      //! \copydoc SBL::CSB::T_Molecular_interfaces_builder::Molecular_structure_traits
      typedef typename Molecular_interfaces_builder::Molecular_structure_traits         Molecular_structure_traits;

      //! \copydoc SBL::CSB::T_Molecular_structure_traits::Partner_labels_traits
      typedef typename Molecular_structure_traits::Partner_labels_traits               Partner_labels_traits;

      //! \copydoc SBL::CSB::T_Molecular_structure_traits::Mediator_labels_traits
      typedef typename Molecular_structure_traits::Mediator_labels_traits              Mediator_labels_traits;

      //! System's label of partners.
      typedef typename Partner_labels_traits::Label                                    Partner_label;

      //! System's label of mediators.
      typedef typename Mediator_labels_traits::Label                                   Mediator_label;

      //! \copydoc SBL::CSB::T_Molecular_structure_traits::Partner_labels_forest 
      typedef typename Molecular_structure_traits::Partner_labels_forest               Partner_labels_forest;

      //! \copydoc SBL::CSB::T_Molecular_structure_traits::Mediator_labels_forest 
      typedef typename Molecular_structure_traits::Mediator_labels_forest              Mediator_labels_forest;

      //! \copydoc SBL::CSB::T_Molecular_geometric_model_classifier_for_alpha_complex::Alpha_complex
      typedef typename Molecular_geometric_model_classifier::Alpha_complex                       Alpha_complex;

      //! \copydoc SBL::Modules::T_Molecular_interfaces_module_statistics
      typedef SBL::Modules::T_Molecular_interfaces_module_statistics
      <Molecular_structure_classifier>                                                 Interface_statistics;

      //! \copydoc SBL::CADS::T_Cell_complex_shelling_diagram
      typedef SBL::CADS::T_Cell_complex_shelling_diagram
      <typename Cell_complex_2_traits::Cell>                                          Interface_shelling_forest;
    
      //! Map recording the bicolor interfaces for each pair of partners.
      typedef std::map<boost::tuple<Partner_label, Partner_label>,
		       Bicolor_interface>                                             Bicolor_interfaces_map;
    
      //! Map recording the mediated interfaces for each pair of partners with a given mediator.
      typedef std::map<boost::tuple<Partner_label, Partner_label, Mediator_label>,
		       Mediated_interface>                                            Mediated_interfaces_map;
    
      //! Map recording the tricolor interfaces for each pair of partners with a given mediator.
      typedef std::map<boost::tuple<Partner_label, Partner_label, Mediator_label>,
		       Tricolor_interface>                                            Tricolor_interfaces_map;

      //! \copydoc SBL::Modules::T_Bicolor_interface_oserialization
      typedef SBL::Modules::T_Bicolor_interface_oserialization<Molecular_interfaces_builder>  Bicolor_interface_oserialization;

      //! \copydoc SBL::Modules::T_Mediated_interface_oserialization
      typedef SBL::Modules::T_Mediated_interface_oserialization<Molecular_interfaces_builder> Mediated_interface_oserialization;

      //! \copydoc SBL::Modules::T_Tricolor_interface_oserialization
      typedef SBL::Modules::T_Tricolor_interface_oserialization<Molecular_interfaces_builder> Tricolor_interface_oserialization;
    
      //! \name Attributes
      //! @{

    private:

      //! Input functor classifying the particles and contacts within a molecular structure.
      Molecular_structure_classifier* m_structure_classifier;

      //! Output functor building the primitive and hierarchical interfaces of a molecular structure.
      Molecular_interfaces_builder* m_interfaces_builder;

      //! Output bicolor interfaces.
      Bicolor_interfaces_map       m_bicolor_interfaces;

      //! Output mediated interfaces.
      Mediated_interfaces_map      m_mediated_interfaces;

      //! Output tricolor interfaces.
      Tricolor_interfaces_map      m_tricolor_interfaces;

      //! Hierarchy of partners' labels (constructed when the module is run).
      Partner_labels_forest*       m_partners_forest;

      //! Hierarchy of mediators' labels (constructed when the module is run).
      Mediator_labels_forest*      m_mediators_forest;
      
      //! Toolbox for computing high-level statistics overthe interfaces.
      Interface_statistics         m_statistics;

      //! Parameter checking that only interfaces between labels with no common ancestors are constructed.
      static bool                  s_extra_interfaces;

      //! Parameter checking that the shelling of the interfaces will be computed.
      static bool                  s_interface_shelling;
      
      //! Select residues per chain instead of atoms for the viewer.
      static bool                  s_residues_viewer;

      static std::vector<std::string> s_molecular_viewer_names;

      //! \cond INTERNAL_PUBLIC_METHODS
      
      //! @}
      //! \name Constructors / Destructors
      //! @{
    
    public:
  
      //! Constructs the module with default parameters, and no input / output..
      inline T_Molecular_interfaces_module(void);
  
      //! Constructs the module by cloning the parameters but not the input / output.
      inline T_Molecular_interfaces_module(const Self& other);

      //! Destructs the interface builder and the labels' forests.
      inline ~T_Molecular_interfaces_module(void);

      //! \endcond

      //! @}
      //! \name Input Accessors
      //! @{
    
    public:

      //! Reference to a pointer to the input structure classifier.
      inline Molecular_structure_classifier*& get_structure_classifier(void);

      //! @}
      //! \name Output Accessors
      //! @{
    
    public:

      //! Const reference to the output interface builder.
      inline const Molecular_interfaces_builder& get_interfaces_builder(void)const;

      //! Reference to the output interface builder.
      inline Molecular_interfaces_builder& get_interfaces_builder(void);

      //! Const reference to the output bicolor interface between the given partners.
      inline const Bicolor_interface& get_bicolor_interface(Partner_label partner_1, Partner_label partner_2)const;

      //! Reference to the output bicolor interface between the given partners.
      inline Bicolor_interface& get_bicolor_interface(Partner_label partner_1, Partner_label partner_2);

      //! Const reference to the output mediated interface between the given partners and mediator.
      inline const Mediated_interface& get_mediated_interface(Partner_label partner_1, Partner_label partner_2, 
							      Mediator_label mediator)const;

      //! Reference to the output mediated interface between the given partners and mediator.
      inline Mediated_interface& get_mediated_interface(Partner_label partner_1, Partner_label partner_2, 
							Mediator_label mediator);

      //! Const reference to the output tricolor interface between the given partners and mediator.
      inline const Tricolor_interface& get_tricolor_interface(Partner_label partner_1, Partner_label partner_2, 
							      Mediator_label mediator)const;

      //! Reference to the output tricolor interface between the given partners and mediator.
      inline Tricolor_interface& get_tricolor_interface(Partner_label partner_1, Partner_label partner_2, 
							Mediator_label mediator);

      //! @}
      //! \name Mandatory Requirements
      //! @{
    
    public:

      //! \copydoc SBL::Modules::Module_base::run
      inline void run(unsigned verbose, std::ostream& out) override;

      //! \copydoc SBL::Modules::Module_base::is_runnable
      inline bool is_runnable(void) const override;

      //! \copydoc SBL::Modules::Module_base::statistics
      inline void statistics(std::ostream& out) override;

      //! \copydoc SBL::Modules::Module_base::get_name
      inline std::string get_name(void) const override;

      //! @}
      //! \name Optional Requirements
      //! @{
    
    public:

      //! \copydoc SBL::Modules::Module_base::add_options(void)
      inline boost::program_options::options_description add_options(void) override;

      //! \copydoc SBL::Modules::Module_base::check_options
      inline bool check_options(std::string& message) const override;

      //! \copydoc SBL::Modules::Module_base::get_output_prefix
      inline std::string get_output_prefix(void) const override;

      //! \copydoc SBL::Modules::Module_base::report
      inline void report(const std::string& prefix) override;

      //! @}
      //! \name Internal Methods
      //! @{

    private:

      //! Prints the number of particles per connected component of the input interface.
      template <class Interface>
      inline void print_interface_particles_statistics(const Interface& interface, std::ostream& out)const;

      //! Prints the number of contacts, and the surface area of their dual, per connected component of the input interface.
      template <class Interface>
      inline void print_interface_area_statistics(const Interface& interface, std::ostream& out)const;

      //! \copybrief print_interface_area_statistics(const Interface& interface, std::ostream& out)const
      //! \details Same as previous, but for mediated and tricolor interfaces, and only for contacts incident to the first input partner's label.
      template <class Interface>
      inline void  print_interface_area_statistics(const Interface& interface, 
						   Partner_label partner_1, Partner_label partner_2, Mediator_label mediator, 
						   std::ostream& out)const;
      
      //! \copybrief print_interface_area_statistics(const Interface& interface, std::ostream& out)const
      //! \details Same as previous, but for mediated and tricolor interfaces.
      template <class Interface>
      inline void print_interface_area_statistics(const Interface& interface, Mediator_label mediator, std::ostream& out)const;
    
      //! Prints the perimeter of the connected components of the input interface.
      template <class Interface>
      inline void print_interface_perimeter_statistics(const Interface& interface, std::ostream& out)const;

      //! Prints the curvatures (signed or unsigned) of the connected components of the input interface.
      template <class Interface>
      inline void print_interface_curvature_statistics(const Interface& interface, std::ostream& out, bool is_signed)const;

      //! Prints the signed curvatures of the connected components of the input interface.
      template <class Interface>
      inline void print_interface_signed_curvature_statistics(const Interface& interface, std::ostream& out)const;

      //! Prints the unsigned curvatures of the connected components of the input interface.
      template <class Interface>
      inline void print_interface_unsigned_curvature_statistics(const Interface& interface, std::ostream& out)const;

      //! Prints all high level statistics over the input bicolor interface.
      inline void print_bicolor_interface_statistics(const Bicolor_interface& bi, std::ostream& out)const;
      
      //! Prints all high level statistics over the input mediated interface.
      inline void print_mediated_interface_statistics(const Mediated_interface& mi, std::ostream& out)const;
      
      //! Prints all high level statistics over the input tricolor interface.
      inline void print_tricolor_interface_statistics(const Tricolor_interface& ti, std::ostream& out)const;

      //! Prints all high level statistics over the input interface's shelling.
      inline void print_interface_shelling_statistics(const Interface_shelling_forest& shelling, std::ostream& out)const;

      //! View in a file the input bicolor interface (particles and Voronoi interface).
      template <class Viewer, class Interface>
      inline void report_molecular_interface_Voronoi(const std::string& label, Viewer& viewer, Interface& interface);

      //! View in a file the input bicolor interface (particles and Voronoi interface).
      template <class Viewer, class Interface>
      inline void report_molecular_interface_partner_1(const std::string& label, Viewer& viewer, Interface& interface);

      //! View in a file the input bicolor interface (particles and Voronoi interface).
      template <class Viewer, class Interface>
      inline void report_molecular_interface_partner_2(const std::string& label, Viewer& viewer, Interface& interface);

      //! View in a file the input bicolor interface (particles and Voronoi interface).
      template <class Viewer, class Interface>
      inline void report_molecular_interface_mediator(const std::string& label, Viewer& viewer, Interface& interface);

      //! View in a file the input bicolor interface (particles and Voronoi interface).
      template <class Viewer>
      inline void report_molecular_interface(Viewer& viewer, Bicolor_interface& interface);

      //! View in a file the input mediated interface (particles and Voronoi interface).
      template <class Viewer>
      inline void report_molecular_interface(Viewer& viewer, Mediated_interface& interface);

      //! View in a file the input tricolor interface (particles and Voronoi interface colored by the shelling order of its Voronoi faces).
      template <class Viewer>
      inline void report_molecular_interface(Viewer& viewer, Tricolor_interface& interface, Interface_shelling_forest& shelling);
      
      //! @}

    };//end class T_Molecular_interfaces_module
  
    //Implementation

    //! \cond INTERNAL_PUBLIC_METHODS

    //! Traits class defining base types and static methods on a 2D cell complex representing a molecular interface (see \sbl_ref_package{Cell_complex_shelling_diagram}).
    template <class ModuleTraits>
    class T_Molecular_interfaces_module<ModuleTraits>::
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
      class Cell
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
	  typename Molecular_structure_classifier::Particle_vertex_handle_with_order c1 = boost::get<0>(c.contact);
	  typename Molecular_structure_classifier::Particle_vertex_handle_with_order c2 = boost::get<1>(c.contact);
	  if(c2 < c1)
	    std::swap(c1, c2);
	  typename Molecular_structure_classifier::Particle_vertex_handle_with_order d1 = boost::get<0>(d.contact);
	  typename Molecular_structure_classifier::Particle_vertex_handle_with_order d2 = boost::get<1>(d.contact);
	  if(d2 < d1)
	    std::swap(d1, d2);
	  return
	    (c1 < d1) || (c1 == d1 && c2 < d2);
	}
    
	//! @}
	//! \name Serialization
	//! @{

      public:

	//! Serialize the contact by saving the two incident particles.
	template<class Archive> 
	inline void save(Archive& ar, const unsigned version)const
	{
	  ar & boost::serialization::make_nvp("particle_1", boost::get<0>(contact)->get_particle());
	  ar & boost::serialization::make_nvp("particle_2", boost::get<1>(contact)->get_particle());
	}

	//! Load a contact (not implemented).
	template<class Archive> 
	inline void load(Archive& ar, const unsigned version)
	{
	  assert(false);
	}

	BOOST_SERIALIZATION_SPLIT_MEMBER();
    
	//! @}

      };//end class Cell
    
      //! @}
      //! \name Iterators
      //! @{

    public:

      //! Functor creating a cell from a contact.
      class Get_cell_from_contact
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

      };//end class Get_cell_from_contact

      //! Iterator over the cells of the complex, i.e the contacts, or Voronoi faces, of the interface.
      typedef boost::transform_iterator<Get_cell_from_contact,
					typename Cell_complex::Contacts_iterator>     Cells_iterator;

      //! Iterator over the boundaries of all cells in a complex, i.e the Voronoi edges bounding the Voronoi faces (or contacts) in the interface.
      class Cell_boundaries_iterator : public SBL::iterator<std::pair<Cell, Cell> >
      {

	//Types

      public:

	typedef Cell_boundaries_iterator                                       Self;

	typedef SBL::iterator<std::pair<Cell, Cell> >                          Base;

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
	  std::pair<Cell, Cell> p(Cell(boost::make_tuple(boost::get<0>(this->m_it->first),
							 boost::get<1>(this->m_it->first))),
				  Cell(boost::make_tuple(boost::get<1>(this->m_it->first), 
							 boost::get<2>(this->m_it->first))));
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

      };//end class Cell_boundaries_iterator
    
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


    };//end class Cell_complex_2_traits

    template <class ModuleTraits>
    bool T_Molecular_interfaces_module<ModuleTraits>::s_extra_interfaces = false;

    template <class ModuleTraits>
    bool T_Molecular_interfaces_module<ModuleTraits>::s_interface_shelling = false;

    template <class ModuleTraits>
    bool T_Molecular_interfaces_module<ModuleTraits>::s_residues_viewer = false;

    template <class ModuleTraits>
    std::vector<std::string> T_Molecular_interfaces_module<ModuleTraits>::s_molecular_viewer_names = {"none"};

    template <class ModuleTraits>
    T_Molecular_interfaces_module<ModuleTraits>::
    T_Molecular_interfaces_module(void)
      : Base(),
	m_interfaces_builder(NULL),
	m_partners_forest(NULL),
	m_mediators_forest(NULL)
    {
    }

    template <class ModuleTraits>
    T_Molecular_interfaces_module<ModuleTraits>::
    T_Molecular_interfaces_module(const Self& other)
      : Base(),
	m_interfaces_builder(NULL),
	m_partners_forest(NULL),
	m_mediators_forest(NULL)
    {
    }
  
    template <class ModuleTraits>
    T_Molecular_interfaces_module<ModuleTraits>::
    ~T_Molecular_interfaces_module(void)
    {
      if(this->m_interfaces_builder != NULL) 
	delete this->m_interfaces_builder;
      this->m_interfaces_builder = NULL;

      if(this->m_partners_forest != NULL) 
	delete this->m_partners_forest;
      this->m_partners_forest = NULL;

      if(this->m_mediators_forest != NULL) 
	delete this->m_mediators_forest;
      this->m_mediators_forest = NULL;
    }

    //! \endcond

    template <class ModuleTraits>
    typename T_Molecular_interfaces_module<ModuleTraits>::Molecular_structure_classifier*&
    T_Molecular_interfaces_module<ModuleTraits>::
    get_structure_classifier(void)
    {
      return this->m_structure_classifier;
    }

    template <class ModuleTraits>
    const typename T_Molecular_interfaces_module<ModuleTraits>::Molecular_interfaces_builder&
    T_Molecular_interfaces_module<ModuleTraits>::
    get_interfaces_builder(void)const
    {
      assert(this->m_interfaces_builder != NULL);
      return *this->m_interfaces_builder;
    }

    template <class ModuleTraits>
    typename T_Molecular_interfaces_module<ModuleTraits>::Molecular_interfaces_builder&
    T_Molecular_interfaces_module<ModuleTraits>::
    get_interfaces_builder(void)
    {
      assert(this->m_interfaces_builder != NULL);
      return *this->m_interfaces_builder;
    }

    template <class ModuleTraits>
    const typename T_Molecular_interfaces_module<ModuleTraits>::Bicolor_interface&
    T_Molecular_interfaces_module<ModuleTraits>::
    get_bicolor_interface(Partner_label partner_1, Partner_label partner_2)const
    {
      if(partner_2 < partner_1)
	std::swap(partner_1, partner_2);
      assert(this->m_bicolor_interfaces.find(boost::make_tuple(partner_1, partner_2)) != this->m_bicolor_interfaces.end());
      return this->m_bicolor_interfaces.find(boost::make_tuple(partner_1, partner_2))->second;
    }

    template <class ModuleTraits>
    typename T_Molecular_interfaces_module<ModuleTraits>::Bicolor_interface&
    T_Molecular_interfaces_module<ModuleTraits>::
    get_bicolor_interface(Partner_label partner_1, Partner_label partner_2)
    {
      if(partner_2 < partner_1)
	std::swap(partner_1, partner_2);
      assert(this->m_bicolor_interfaces.find(boost::make_tuple(partner_1, partner_2)) != this->m_bicolor_interfaces.end());
      return this->m_bicolor_interfaces.find(boost::make_tuple(partner_1, partner_2))->second;
    }

    template <class ModuleTraits>
    const typename T_Molecular_interfaces_module<ModuleTraits>::Mediated_interface&
    T_Molecular_interfaces_module<ModuleTraits>::
    get_mediated_interface(Partner_label partner_1, Partner_label partner_2,  Mediator_label mediator)const
    {
      if(partner_2 < partner_1)
	std::swap(partner_1, partner_2);
      assert(this->m_mediated_interfaces.find(boost::make_tuple(partner_1, partner_2, mediator)) != this->m_mediated_interfaces.end());
      return this->m_mediated_interfaces.find(boost::make_tuple(partner_1, partner_2, mediator))->second;
    }

    template <class ModuleTraits>
    typename T_Molecular_interfaces_module<ModuleTraits>::Mediated_interface&
    T_Molecular_interfaces_module<ModuleTraits>::
    get_mediated_interface(Partner_label partner_1, Partner_label partner_2,  Mediator_label mediator)
    {
      if(partner_2 < partner_1)
	std::swap(partner_1, partner_2);
      assert(this->m_mediated_interfaces.find(boost::make_tuple(partner_1, partner_2, mediator)) != this->m_mediated_interfaces.end());
      return this->m_mediated_interfaces.find(boost::make_tuple(partner_1, partner_2, mediator))->second;
    }

    template <class ModuleTraits>
    const typename T_Molecular_interfaces_module<ModuleTraits>::Tricolor_interface&
    T_Molecular_interfaces_module<ModuleTraits>::
    get_tricolor_interface(Partner_label partner_1, Partner_label partner_2, Mediator_label mediator)const
    {
      if(partner_2 < partner_1)
	std::swap(partner_1, partner_2);
      assert(this->m_tricolor_interfaces.find(boost::make_tuple(partner_1, partner_2, mediator)) != this->m_tricolor_interfaces.end());
      return this->m_tricolor_interfaces.find(boost::make_tuple(partner_1, partner_2, mediator))->second;
    }

    template <class ModuleTraits>
    typename T_Molecular_interfaces_module<ModuleTraits>::Tricolor_interface&
    T_Molecular_interfaces_module<ModuleTraits>::
    get_tricolor_interface(Partner_label partner_1, Partner_label partner_2, Mediator_label mediator)
    {
      if(partner_2 < partner_1)
	std::swap(partner_1, partner_2);
      assert(this->m_tricolor_interfaces.find(boost::make_tuple(partner_1, partner_2, mediator)) != this->m_tricolor_interfaces.end());
      return this->m_tricolor_interfaces.find(boost::make_tuple(partner_1, partner_2, mediator))->second;
    }

    template <class ModuleTraits>
    void
    T_Molecular_interfaces_module<ModuleTraits>::
    run(unsigned verbose, std::ostream& out)
    {
      this->m_bicolor_interfaces.clear();
      this->m_mediated_interfaces.clear();
      this->m_tricolor_interfaces.clear();

      if(this->m_interfaces_builder != NULL)
	delete this->m_interfaces_builder;
      this->m_interfaces_builder = new Molecular_interfaces_builder(*this->get_structure_classifier());

      if(this->m_partners_forest != NULL)
	delete this->m_partners_forest;
      this->m_partners_forest =new Partner_labels_forest();
      if(this->m_mediators_forest != NULL)
	delete this->m_mediators_forest;
      this->m_mediators_forest =new Mediator_labels_forest();

      for(typename Partner_labels_forest::Labels_iterator it = this->m_partners_forest->labels_begin(); it != this->m_partners_forest->labels_end(); it++)
	for(typename Partner_labels_forest::Labels_iterator jt = it; jt != this->m_partners_forest->labels_end(); jt++)
	  if(it != jt)
	    {
	      Partner_label partner_1 = *it;
	      Partner_label partner_2 = *jt;
	      if(partner_2 < partner_1)
		std::swap(partner_1, partner_2);
	      
	      if(this->m_partners_forest->is_ancestor(partner_1, partner_2) || this->m_partners_forest->is_ancestor(partner_2, partner_1))
		continue;
	      
	      this->m_bicolor_interfaces.insert(std::make_pair(boost::make_tuple(partner_1, partner_2), 
							       this->m_interfaces_builder->get_bicolor_interface(partner_1, partner_2)));
	  
	      for(typename Mediator_labels_forest::Labels_iterator kt = this->m_mediators_forest->labels_begin(); kt != this->m_mediators_forest->labels_end(); kt++)
		{
		  Mediator_label mediator = *kt;

		  this->m_mediated_interfaces.insert(std::make_pair(boost::make_tuple(partner_1, partner_2, mediator), 
								    this->m_interfaces_builder->get_mediated_interface(partner_1, partner_2, mediator)));
		  
		  this->m_tricolor_interfaces.insert(std::make_pair(boost::make_tuple(partner_1, partner_2, mediator), 
								    this->m_interfaces_builder->get_tricolor_interface(partner_1, partner_2, mediator)));
		}
	    }
    
    }

    template <class ModuleTraits>
    bool
    T_Molecular_interfaces_module<ModuleTraits>::
    is_runnable(void)const
    {
      return true;
    }

    template <class ModuleTraits>
    void
    T_Molecular_interfaces_module<ModuleTraits>::
    statistics(std::ostream& out)
    {
      if(this->m_interfaces_builder == NULL)
	return;

      out << "Statistics on the interfaces..." << std::endl;

      for(typename Partner_labels_forest::Labels_iterator it = this->m_partners_forest->labels_begin(); it != this->m_partners_forest->labels_end(); it++)
	for(typename Partner_labels_forest::Labels_iterator jt = it; jt != this->m_partners_forest->labels_end(); jt++)
	  if(it != jt)
	    {
	      Partner_label partner_1 = *it;
	      Partner_label partner_2 = *jt;
	      if(partner_2 < partner_1)
		std::swap(partner_1, partner_2);

	      Partner_label it_root = partner_1;
	      while(Partner_labels_traits::get_parent_of(it_root) != it_root && it_root != partner_2)
		it_root = Partner_labels_traits::get_parent_of(it_root);
		
	      if(it_root == partner_2)
		continue;

	      Partner_label jt_root = partner_2;
	      while(Partner_labels_traits::get_parent_of(jt_root) != jt_root && jt_root != partner_1)
		jt_root = Partner_labels_traits::get_parent_of(jt_root);
		
	      if(jt_root == partner_1)
		continue;
	  
	      if(Self::s_extra_interfaces && it_root == jt_root)
		continue;

	      this->print_bicolor_interface_statistics(this->get_bicolor_interface(partner_1, partner_2), out);
		

	      for(typename Mediator_labels_forest::Labels_iterator kt = this->m_mediators_forest->labels_begin(); kt != this->m_mediators_forest->labels_end(); kt++)
		{
		  Mediator_label mediator = *kt;

		  this->print_mediated_interface_statistics(this->get_mediated_interface(partner_1, partner_2, mediator), out);
		  this->print_tricolor_interface_statistics(this->get_tricolor_interface(partner_1, partner_2, mediator), out);
		  if(Self::s_interface_shelling && !this->get_tricolor_interface(partner_1, partner_2, mediator).is_empty())
		    {
		      Interface_shelling_forest shelling;
		      shelling.template build<Cell_complex_2_traits>(this->get_tricolor_interface(partner_1, partner_2, mediator));
		      this->print_interface_shelling_statistics(shelling, out);
		    }
		}

	    }

    }

    template <class ModuleTraits>
    std::string
    T_Molecular_interfaces_module<ModuleTraits>::
    get_name(void)const
    {
      return "Molecular_interfaces";
    }

    template <class ModuleTraits>
    boost::program_options::options_description
    T_Molecular_interfaces_module<ModuleTraits>::
    add_options(void)
    {
      boost::program_options::options_description options("Molecular Interface Builder");
      options.add_options()
	("extra-interfaces",
	 boost::program_options::bool_switch(&Self::s_extra_interfaces)->default_value(false)->implicit_value(true), "Report only interfaces between labels having no common ancestors")
	("interface-shelling",
	 boost::program_options::bool_switch(&Self::s_interface_shelling)->default_value(false)->implicit_value(true), "Do the shelling of each non empty tricolor interface")
	("interface-viewer",
	 boost::program_options::value<std::vector<std::string> >(&Self::s_molecular_viewer_names)->multitoken()->default_value(std::vector<std::string>{"none"}, "none"), "Viewers for the interfaces (one or more of: vmd, pymol, chimerax, none)")
	("view-residues",
	 boost::program_options::bool_switch(&Self::s_residues_viewer)->default_value(false)->implicit_value(true), "View the residues contributing interface atoms--per chain--rather than the atoms themselves");
      return options;
    }

    template <class ModuleTraits>
    bool
    T_Molecular_interfaces_module<ModuleTraits>::
    check_options(std::string& message)const
    {
      for(std::vector<std::string>::const_iterator viewer = Self::s_molecular_viewer_names.begin(); viewer != Self::s_molecular_viewer_names.end(); viewer++)
	if(viewer->compare("vmd") != 0 && viewer->compare("pymol") != 0 && viewer->compare("chimerax") != 0 && viewer->compare("none") != 0)
	  {
	    message = "Error: molecular viewer should be vmd, pymol, chimerax or none !";
	    return false;
	  }
      return Base::check_options(message);
    }

    template <class ModuleTraits>
    std::string
    T_Molecular_interfaces_module<ModuleTraits>::
    get_output_prefix(void)const
    {
      return "";
    }

/* 
Reporting interfaces is done on the basis of pairs of labels defining the partners.
The most classical case is that of two partners A and B, mediated by water molecules W. 

Note that the labels for partners are provided by  Partner_labels_forest::Labels_iterator,
while labels for mediators are provided by Mediator_labels_forest::Labels_iterator .

For the sake of explanation, consider the three labels  A, B and W -- two partners and one mediator.

One file is produced for sure: sbl-intervor-ABW-atomic__AB__interfaces.xml
Two optional files are produced when pymol and vmd are requested with the interface-viewer option:
 sbl-intervor-ABW-atomic__AB__interfaces.py sbl-intervor-ABW-atomic__AB__interfaces.vmd

NB: the filenames are choosen carefully: AB refers to the 2 partners. the plural interfaceS
refers to the fact that we have up to 3 interfaces, as we shall see now.

The structure of these three files is alike, we only describe that of AB__interfaces.xml

Recall that for two labels and a mediator, we have three interfaces (bicolor, mediated, tricolor),
with tricolor interface  = bicolor Union mediated

Therefore, the output file is created in three steps, as we iteratively dump the bicolor, then mediated, then tricolor interface.
In the xml file, these sections correspond to the tagds 
   AB_interface_output, AW-BW_interface_output, ABW_interface_output
*/
    template <class ModuleTraits>
    void
    T_Molecular_interfaces_module<ModuleTraits>::
    report(const std::string& prefix)
    {
      if(this->m_interfaces_builder == NULL)
	return;

      const bool vmd_output_requested = std::find(Self::s_molecular_viewer_names.begin(), Self::s_molecular_viewer_names.end(), "vmd") != Self::s_molecular_viewer_names.end();
      const bool pymol_output_requested = std::find(Self::s_molecular_viewer_names.begin(), Self::s_molecular_viewer_names.end(), "pymol") != Self::s_molecular_viewer_names.end();
      const bool chimerax_output_requested = std::find(Self::s_molecular_viewer_names.begin(), Self::s_molecular_viewer_names.end(), "chimerax") != Self::s_molecular_viewer_names.end();
      
      const Alpha_complex& alpha_complex = this->m_interfaces_builder->get_structure_classifier().get_model_classifier().get_geometric_model();

      // process a pair of labels. not these two nested loops contains a third one for the labels of mediators
      for(typename Partner_labels_forest::Labels_iterator it = this->m_partners_forest->labels_begin(); it != this->m_partners_forest->labels_end(); it++)
	for(typename Partner_labels_forest::Labels_iterator jt = it; jt != this->m_partners_forest->labels_end(); jt++)
	  if(it != jt)
	    {
	      Partner_label partner_1 = *it;
	      Partner_label partner_2 = *jt;
	      if(partner_2 < partner_1)
		std::swap(partner_1, partner_2);
	      
	      std::string f_name_vmd = 	prefix + "_" + 	Partner_labels_traits::to_string(partner_1) + Partner_labels_traits::to_string(partner_2) + "__interfaces.vmd";
	      std::ofstream* vmd_out = NULL;
	      SBL::IO::VMD_viewer* vmd_viewer = NULL;

	      std::string f_name_pymol =
		prefix + "_" + 
		Partner_labels_traits::to_string(partner_1) + Partner_labels_traits::to_string(partner_2) +
		"__interfaces.py";
	      std::ofstream* pymol_out = NULL;
	      SBL::IO::PyMOL_viewer* pymol_viewer = NULL;

	      std::string f_name_chimerax =
		prefix + "_" + 
		Partner_labels_traits::to_string(partner_1) + Partner_labels_traits::to_string(partner_2) +
		"__interfaces_chimerax.py";
	      std::ofstream* chimerax_out = NULL;
	      SBL::IO::ChimeraX_viewer* chimerax_viewer = NULL;

	      Partner_label it_root = partner_1;
	      while(Partner_labels_traits::get_parent_of(it_root) != it_root && it_root != partner_2)
		it_root = Partner_labels_traits::get_parent_of(it_root);
		
	      if(it_root == partner_2)
		continue;

	      Partner_label jt_root = partner_2;
	      while(Partner_labels_traits::get_parent_of(jt_root) != jt_root && jt_root != partner_1)
		jt_root = Partner_labels_traits::get_parent_of(jt_root);
		
	      if(jt_root == partner_1)
		continue;
	  
	      if(Self::s_extra_interfaces && it_root == jt_root)
		continue;
	      
	      Bicolor_interface_oserialization bio(this->get_bicolor_interface(partner_1, partner_2), alpha_complex);

	      std::list<Mediated_interface_oserialization> mios;
	      std::list<Tricolor_interface_oserialization> tios;
	      bool is_existing = !this->get_bicolor_interface(partner_1, partner_2).is_empty();

	      // loop for mediator labels. make sure there is at least one mediated (and thus tricolor) interface
	      for(typename Mediator_labels_forest::Labels_iterator kt = this->m_mediators_forest->labels_begin(); kt != this->m_mediators_forest->labels_end(); kt++)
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
		  std::string f_name =	prefix + "_" +  Partner_labels_traits::to_string(partner_1) + Partner_labels_traits::to_string(partner_2) + "__interfaces.xml";
		  std::ofstream xml_out(f_name.c_str());
		  boost::archive::xml_oarchive* xml = new boost::archive::xml_oarchive(xml_out);

		  // Serialize the partner chain specifications (e.g. "AB" and "C") into the xml file,
		  // so that downstream tools can retrieve them without parsing the filename.
		  {
		    std::string p1_chains = Partner_labels_traits::get_chains_spec(partner_1);
		    std::string p2_chains = Partner_labels_traits::get_chains_spec(partner_2);
		    *xml << boost::serialization::make_nvp("partner_1_chains", p1_chains);
		    *xml << boost::serialization::make_nvp("partner_2_chains", p2_chains);
		  }

		  // typical case if only  2 labels:  the AB__interfaces.xml file for interface AB
		  if(!this->get_bicolor_interface(partner_1, partner_2).is_empty())
		    {
		      std::string bio_name = Partner_labels_traits::to_string(partner_1) + Partner_labels_traits::to_string(partner_2) + "_interface_output";
		      *xml << boost::serialization::make_nvp(bio_name.c_str(), bio); // bio: bicolor interface serialization
		      
		      if(vmd_output_requested)
			{
			  vmd_out = new std::ofstream(f_name_vmd.c_str());
			  vmd_viewer = new SBL::IO::VMD_viewer(*vmd_out);
			  vmd_viewer->set_cloning(true);
			  vmd_viewer->set_graphics_color("green");
			  this->report_molecular_interface(*vmd_viewer, this->get_bicolor_interface(partner_1, partner_2));
			}
		      if(pymol_output_requested)
			{
			  pymol_out = new std::ofstream(f_name_pymol.c_str());
			  pymol_viewer = new SBL::IO::PyMOL_viewer(*pymol_out);
			  pymol_viewer->set_cloning(true);
			  pymol_viewer->set_graphics_color("green");
			  this->report_molecular_interface(*pymol_viewer, this->get_bicolor_interface(partner_1, partner_2));
			}
		      if(chimerax_output_requested)
			{
			  chimerax_out = new std::ofstream(f_name_chimerax.c_str());
			  chimerax_viewer = new SBL::IO::ChimeraX_viewer(*chimerax_out);
			  chimerax_viewer->set_cloning(true);
			  chimerax_viewer->set_graphics_color("green");
			  this->report_molecular_interface(*chimerax_viewer, this->get_bicolor_interface(partner_1, partner_2));
			}
		    } // end bicolor interface

		  // we now process the mediated and the tricolor interfaces. 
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

			  if(vmd_output_requested && vmd_out == NULL)
			    {
			      vmd_out = new std::ofstream(f_name_vmd.c_str());
			      vmd_viewer = new SBL::IO::VMD_viewer(*vmd_out);
			      vmd_viewer->set_cloning(true);
			      vmd_viewer->set_graphics_color("gray");
			    }
			  if(pymol_output_requested && pymol_out == NULL)
			    {
			      pymol_out = new std::ofstream(f_name_pymol.c_str());
			      pymol_viewer = new SBL::IO::PyMOL_viewer(*pymol_out);
			      pymol_viewer->set_cloning(true);
			      pymol_viewer->set_graphics_color("gray");
			    }
			  if(chimerax_output_requested && chimerax_out == NULL)
			    {
			      chimerax_out = new std::ofstream(f_name_chimerax.c_str());
			      chimerax_viewer = new SBL::IO::ChimeraX_viewer(*chimerax_out);
			      chimerax_viewer->set_cloning(true);
			      chimerax_viewer->set_graphics_color("gray");
			    }
			 
			  if(vmd_viewer != NULL)
			    this->report_molecular_interface(*vmd_viewer, mios_it->interface);
			  if(pymol_viewer != NULL)
			    this->report_molecular_interface(*pymol_viewer, mios_it->interface);
			  if(chimerax_viewer != NULL)
			    this->report_molecular_interface(*chimerax_viewer, mios_it->interface);

			}
		      if(!tios_it->interface.is_empty())
			{
			  std::string ti_name = 
			    Partner_labels_traits::to_string(partner_1) + Partner_labels_traits::to_string(partner_2) +
			    Mediator_labels_traits::to_string(tios_it->interface.get_mediator());
			  std::string tio_name = ti_name + "_interface_output";
			  *xml << boost::serialization::make_nvp(tio_name.c_str(), *tios_it);

			  if(vmd_output_requested && vmd_out == NULL)
			    {
			      vmd_out = new std::ofstream(f_name_vmd.c_str());
			      vmd_viewer = new SBL::IO::VMD_viewer(*vmd_out);
			      vmd_viewer->set_cloning(true);
			      vmd_viewer->set_graphics_color("gray");
			    }
			  if(pymol_output_requested && pymol_out == NULL)
			    {
			      pymol_out = new std::ofstream(f_name_pymol.c_str());
			      pymol_viewer = new SBL::IO::PyMOL_viewer(*pymol_out);
			      pymol_viewer->set_cloning(true);
			      pymol_viewer->set_graphics_color("gray");
			    }
			  if(chimerax_output_requested && chimerax_out == NULL)
			    {
			      chimerax_out = new std::ofstream(f_name_chimerax.c_str());
			      chimerax_viewer = new SBL::IO::ChimeraX_viewer(*chimerax_out);
			      chimerax_viewer->set_cloning(true);
			      chimerax_viewer->set_graphics_color("gray");
			    }

			  if(Self::s_interface_shelling)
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

			      if(vmd_viewer != NULL)
				this->report_molecular_interface(*vmd_viewer, tios_it->interface, shelling);
			      if(pymol_viewer != NULL)
				this->report_molecular_interface(*pymol_viewer, tios_it->interface, shelling);
			      if(chimerax_viewer != NULL)
				this->report_molecular_interface(*chimerax_viewer, tios_it->interface, shelling);
			    }

			}
		    }

		  if(vmd_out != NULL)
		    {
		      assert(vmd_out->is_open());
		      delete vmd_out;
		    }
		  if(vmd_viewer != NULL)
		    delete vmd_viewer;

		  if(pymol_out != NULL)
		    {
		      assert(pymol_out->is_open());
		      delete pymol_out;
		    }
		  if(chimerax_out != NULL)
		    {
		      assert(chimerax_out->is_open());
		      delete chimerax_out;
		    }
		  if(pymol_viewer != NULL)
		    delete pymol_viewer;
		  if(chimerax_viewer != NULL)
		    delete chimerax_viewer;
		  delete xml;
		  xml_out.close();
		}

	    }
    }
      
    template <class ModuleTraits>
    template <class Interface>
    void
    T_Molecular_interfaces_module<ModuleTraits>::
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
      
    template <class ModuleTraits>
    template <class Interface>
    void
    T_Molecular_interfaces_module<ModuleTraits>::
    print_interface_area_statistics(const Interface& interface, std::ostream& out)const
    {
      const Alpha_complex& alpha_complex = this->m_interfaces_builder->get_structure_classifier().get_model_classifier().get_geometric_model();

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
      
    template <class ModuleTraits>
    template <class Interface>
    void
    T_Molecular_interfaces_module<ModuleTraits>::
    print_interface_area_statistics(const Interface& interface, Partner_label partner_1, Partner_label partner_2, Mediator_label mediator, std::ostream& out)const
    {
      const Alpha_complex& alpha_complex = this->m_interfaces_builder->get_structure_classifier().get_model_classifier().get_geometric_model();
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
      
    template <class ModuleTraits>
    template <class Interface>
    void
    T_Molecular_interfaces_module<ModuleTraits>::
    print_interface_area_statistics(const Interface& interface, Mediator_label mediator, std::ostream& out)const
    {
      this->print_interface_area_statistics(interface, interface.get_first_partner(), interface.get_second_partner(), mediator, out);
      this->print_interface_area_statistics(interface, interface.get_second_partner(), interface.get_first_partner(), mediator, out);    
    }
      
    template <class ModuleTraits>
    template <class Interface>
    void
    T_Molecular_interfaces_module<ModuleTraits>::
    print_interface_perimeter_statistics(const Interface& interface, std::ostream& out)const
    {
      const Alpha_complex& alpha_complex = this->m_interfaces_builder->get_structure_classifier().get_model_classifier().get_geometric_model();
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
      
    template <class ModuleTraits>
    template <class Interface>
    void
    T_Molecular_interfaces_module<ModuleTraits>::
    print_interface_curvature_statistics(const Interface& interface, std::ostream& out, bool is_signed)const
    {    
      const Alpha_complex& alpha_complex = this->m_interfaces_builder->get_structure_classifier().get_model_classifier().get_geometric_model();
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

    template <class ModuleTraits>
    template <class Interface>
    void
    T_Molecular_interfaces_module<ModuleTraits>::
    print_interface_signed_curvature_statistics(const Interface& interface, std::ostream& out)const
    {    
      this->print_interface_curvature_statistics(interface, out, true);
    }

    template <class ModuleTraits>
    template <class Interface>
    void
    T_Molecular_interfaces_module<ModuleTraits>::
    print_interface_unsigned_curvature_statistics(const Interface& interface, std::ostream& out)const
    {    
      this->print_interface_curvature_statistics(interface, out, false);
    }
      
    template <class ModuleTraits>
    void
    T_Molecular_interfaces_module<ModuleTraits>::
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
      
    template <class ModuleTraits>
    void
    T_Molecular_interfaces_module<ModuleTraits>::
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
      
    template <class ModuleTraits>
    void
    T_Molecular_interfaces_module<ModuleTraits>::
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
      
    template <class ModuleTraits>
    void
    T_Molecular_interfaces_module<ModuleTraits>::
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
      
    template <class ModuleTraits>
    template <class Viewer, class Interface>
    void
    T_Molecular_interfaces_module<ModuleTraits>::
    report_molecular_interface_Voronoi(const std::string& label, Viewer& viewer, Interface& interface)
    {
      std::list<std::pair<const Alpha_complex*, typename Alpha_complex::Edge> > contacts;
      for(typename Interface::Contacts_iterator it = interface.contacts_begin(); it != interface.contacts_end(); it++)
	{
	  typename Alpha_complex::Cell_handle c;
	  int i, j;
	  this->get_structure_classifier()->get_model_classifier().get_geometric_model().is_edge(boost::get<0>(*it), boost::get<1>(*it), c, i, j);
	  contacts.push_back(std::make_pair(&this->get_structure_classifier()->get_model_classifier().get_geometric_model(),
					    typename Alpha_complex::Edge(c, i, j)));
	}

      std::list<std::pair<const Alpha_complex*, typename Alpha_complex::Facet> > frontier;
      for(typename Interface::Frontier_iterator it = interface.frontier_begin(); it != interface.frontier_end(); it++)
	{
	  typename Alpha_complex::Cell_handle c;
	  int i, j ,k;
	  this->get_structure_classifier()->get_model_classifier().get_geometric_model().is_facet(boost::get<0>(*it), boost::get<1>(*it), boost::get<2>(*it), c, i, j, k);
	  frontier.push_back(std::make_pair(&this->get_structure_classifier()->get_model_classifier().get_geometric_model(),
					    typename Alpha_complex::Facet(c, 6 - (i + j + k))));
	}
      
      viewer << std::make_pair((label + "_Interface").c_str(),
			       std::make_pair(contacts.begin(), contacts.end()));
      
      viewer.set_graphics_color("gray");
      viewer << std::make_pair(frontier.begin(), frontier.end());
      viewer.finalize_molecule();

    }
      
    template <class ModuleTraits>
    template <class Viewer, class Interface>
    void
    T_Molecular_interfaces_module<ModuleTraits>::
    report_molecular_interface_partner_1(const std::string& label, Viewer& viewer, Interface& interface)
    {
      if(Self::s_residues_viewer)
	{
	  std::unordered_map<char, std::unordered_set<IO::Residue_for_viewer, IO::Residue_hash>> residues;
	  typename Interface::Particles_of_label_iterator
	    it = interface.particles_begin(interface.get_first_partner());
	  for(; it != interface.particles_end(interface.get_first_partner()); it++) {
	    IO::Residue_for_viewer res;
	    res.chain_id = (*it)->get_particle().chain_identifier();
	    res.res_id = (*it)->get_particle().residue_sequence_number();
	    residues[res.chain_id].insert(res);
	  }
	  for(auto jt = residues.begin(); jt != residues.end(); jt++)
	    {
	      viewer.set_graphics_color("blue");
	      std::ostringstream oss;
	      oss << label << "_Partner_" << Partner_labels_traits::to_string(interface.get_first_partner()) << "_Residues_" << jt->first;
	      viewer << std::make_pair(oss.str().c_str(),
				       std::make_pair((*jt).second.begin(), (*jt).second.end()));
	      viewer.finalize_molecule();
	      viewer.set_representation("NewCartoon"); // "vdw"
	      viewer.set_color("blue");
	    }
	}
      else
	{
	  viewer.set_graphics_color("blue");
	  std::list<typename Particle_traits::Particle_type*> particles_1;
	  typename Interface::Particles_of_label_iterator
	    it = interface.particles_begin(interface.get_first_partner());
	  for(; it != interface.particles_end(interface.get_first_partner()); it++)
	    particles_1.push_back(&(*it)->get_particle());
	  viewer << std::make_pair((label + "_Partner_" + Partner_labels_traits::to_string(interface.get_first_partner())).c_str(),
				   std::make_pair(particles_1.begin(), particles_1.end()));
	  viewer.finalize_molecule();
	  viewer.set_representation("vdw");
	  viewer.set_color("blue");
	}
    }
      
    template <class ModuleTraits>
    template <class Viewer, class Interface>
    void
    T_Molecular_interfaces_module<ModuleTraits>::
    report_molecular_interface_partner_2(const std::string& label, Viewer& viewer, Interface& interface)
    {

      if(Self::s_residues_viewer)
	{
	  std::unordered_map<char, std::unordered_set<IO::Residue_for_viewer, IO::Residue_hash>> residues;
	  typename Interface::Particles_of_label_iterator
	    it = interface.particles_begin(interface.get_second_partner());
	  for(; it != interface.particles_end(interface.get_second_partner()); it++) {
	    IO::Residue_for_viewer res;
	    res.chain_id = (*it)->get_particle().chain_identifier();
	    res.res_id = (*it)->get_particle().residue_sequence_number();
	    residues[res.chain_id].insert(res);
	  }
	  for(auto jt = residues.begin(); jt != residues.end(); jt++)
	    {
	      viewer.set_graphics_color("red");
	      std::ostringstream oss;
	      oss << label << "_Partner_" << Partner_labels_traits::to_string(interface.get_second_partner()) << "_Residues_" << jt->first;
	      viewer << std::make_pair(oss.str().c_str(),
				       std::make_pair((*jt).second.begin(), (*jt).second.end()));
	      viewer.finalize_molecule();
	      viewer.set_representation("NewCartoon"); // "vdw"
	      viewer.set_color("red");
	    }	  
	}
      else
	{
	  viewer.set_graphics_color("red");
	  std::list<typename Particle_traits::Particle_type*> particles_2;
	  typename Interface::Particles_of_label_iterator
	    it = interface.particles_begin(interface.get_second_partner());
	  for(; it != interface.particles_end(interface.get_second_partner()); it++)
	    particles_2.push_back(&(*it)->get_particle());
	  viewer << std::make_pair((label + "_Partner_" + Partner_labels_traits::to_string(interface.get_second_partner())).c_str(),
				   std::make_pair(particles_2.begin(), particles_2.end()));
	  viewer.finalize_molecule();
	  viewer.set_representation("vdw");
	  viewer.set_color("red");
	}

    }
      
    template <class ModuleTraits>
    template <class Viewer, class Interface>
    void
    T_Molecular_interfaces_module<ModuleTraits>::
    report_molecular_interface_mediator(const std::string& label, Viewer& viewer, Interface& interface)
    {
      std::list<typename Particle_traits::Particle_type*> particles_M;
      typename Interface::Particles_of_label_iterator
	it = interface.particles_begin(interface.get_mediator());
      for(; it != interface.particles_end(interface.get_mediator()); it++)
	particles_M.push_back(&(*it)->get_particle());
      viewer.set_graphics_color("gray");
      viewer << std::make_pair((label + "_Mediator_" + Mediator_labels_traits::to_string(interface.get_mediator())).c_str(),
			       std::make_pair(particles_M.begin(), particles_M.end()));
      viewer.finalize_molecule();
      viewer.set_representation("vdw");
      viewer.set_color("gray");

    }
      
    template <class ModuleTraits>
    template <class Viewer>
    void
    T_Molecular_interfaces_module<ModuleTraits>::
    report_molecular_interface(Viewer& viewer, Bicolor_interface& interface)
    {
      std::string label =
	Partner_labels_traits::to_string(interface.get_first_partner()) + 
	Partner_labels_traits::to_string(interface.get_second_partner());

      this->report_molecular_interface_Voronoi(label, viewer, interface);
      this->report_molecular_interface_partner_1(label, viewer, interface);
      this->report_molecular_interface_partner_2(label, viewer, interface);
    }
      
    template <class ModuleTraits>
    template <class Viewer>
    void
    T_Molecular_interfaces_module<ModuleTraits>::
    report_molecular_interface(Viewer& viewer, Mediated_interface& interface)
    {
      std::string label = 
	Partner_labels_traits::to_string(interface.get_first_partner()) + Mediator_labels_traits::to_string(interface.get_mediator()) + "-" +
	Partner_labels_traits::to_string(interface.get_second_partner()) + Mediator_labels_traits::to_string(interface.get_mediator());

      this->report_molecular_interface_Voronoi(label, viewer, interface);
      this->report_molecular_interface_partner_1(label, viewer, interface);
      this->report_molecular_interface_partner_2(label, viewer, interface);
      this->report_molecular_interface_mediator(label, viewer, interface);
    }
      
    template <class ModuleTraits>
    template <class Viewer>
    void
    T_Molecular_interfaces_module<ModuleTraits>::
    report_molecular_interface(Viewer& viewer, Tricolor_interface& interface, Interface_shelling_forest& shelling)
    {
      std::string label = 
	Partner_labels_traits::to_string(interface.get_first_partner()) + 
	Partner_labels_traits::to_string(interface.get_second_partner()) +
	Mediator_labels_traits::to_string(interface.get_mediator());
		      
      //viewing Voronoi interface with shelling colors
      for(typename Interface_shelling_forest::Shells_iterator it = shelling.shells_begin(); it != shelling.shells_end(); it++)
	{
	  //viewing Voronoi interface
	  std::list<std::pair<const Alpha_complex*, typename Alpha_complex::Edge> > contacts;
	  for(typename Interface_shelling_forest::Cells_of_shell_iterator jt = shelling.cells_begin(*it); jt != shelling.cells_end(*it); jt++)
	    {
	      typename Alpha_complex::Cell_handle c;
	      int i, j;
	      this->get_structure_classifier()->get_model_classifier().get_geometric_model().is_edge(boost::get<0>(jt->contact),
												     boost::get<1>(jt->contact), c, i, j);
	      contacts.push_back(std::make_pair(&this->get_structure_classifier()->get_model_classifier().get_geometric_model(),
						typename Alpha_complex::Edge(c, i, j)));
	    }
	  viewer.set_graphics_color(shelling.get_color_of_shell(*it));
	  if(it == shelling.shells_begin())
	    viewer << std::make_pair((label + "_Shelling").c_str(), std::make_pair(contacts.begin(), contacts.end()));
	  else
	    viewer << std::make_pair(contacts.begin(), contacts.end());
	}

      std::list<std::pair<const Alpha_complex*, typename Alpha_complex::Facet> > frontier;
      for(typename Tricolor_interface::Frontier_iterator it = interface.frontier_begin(); it != interface.frontier_end(); it++)
	{
	  typename Alpha_complex::Cell_handle c;
	  int i, j ,k;
	  this->get_structure_classifier()->get_model_classifier().get_geometric_model().is_facet(boost::get<0>(*it), boost::get<1>(*it), boost::get<2>(*it), c, i, j, k);
	  frontier.push_back(std::make_pair(&this->get_structure_classifier()->get_model_classifier().get_geometric_model(),
					    typename Alpha_complex::Facet(c, 6 - (i + j + k))));
	}
      viewer.set_graphics_color("gray");
      viewer << std::make_pair(frontier.begin(), frontier.end()); 
      viewer.finalize_molecule(); 
    }

  }//end namespace Modules

}//end namespace SBL

#endif
