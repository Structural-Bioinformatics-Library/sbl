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
// Author(s)     : Frédéric Cazals
//                 Tom Dreyfus
//                 Noel Malod-Dognin 
// Contact       : sbl-contact@inria.fr   
//                
//                
#ifndef _SPACE_FILLING_MODEL_SHELLING_DIAGRAM_COMPARISON_MODULE_HPP_
#define _SPACE_FILLING_MODEL_SHELLING_DIAGRAM_COMPARISON_MODULE_HPP_

/**
   \file Space_filling_model_shelling_diagram_comparison_module.hpp


   \brief Module comparing two input shelling forests using the ordered forest edit distance.

   <b>Namespace</b>: Modules\n

   <b>Dependency level</b>: 0\n

   <b>Dependency list</b>: None\n
 
   <b>External Dependency list</b> :
*/


#ifndef _SBL_MODULES_MODULE_BASE_HPP_
#include <SBL/Modules/Module_base.hpp>
#endif

//Forest Edit Distance

#ifndef _SBL_CADS_ORDERED_FOREST_EDIT_DISTANCE_HPP_
#include <SBL/CADS/Ordered_forest_edit_distance.hpp>
#endif

//Geometric Cost

#ifndef _SBL_CADS_PRODUCT_GRAPH_TRAITS_HPP_
#include <SBL/CADS/Product_graph_traits.hpp>
#endif

#ifndef _SBL_CADS_PRODUCT_GRAPH_BUILDER_HPP_
#include <SBL/CADS/Product_graph_builder.hpp>
#endif

#ifndef _SBL_CADS_MAXIMUM_CLIQUE_FINDER_HPP_
#include <SBL/CADS/Maximum_clique_finder.hpp>
#endif

//Output

#ifndef _BOOST_ARCHIVE_XML_IARCHIVE_HPP_
#define _BOOST_ARCHIVE_XML_IARCHIVE_HPP_
#include <boost/archive/xml_iarchive.hpp>
#endif

#ifndef _BOOST_ARCHIVE_XML_OARCHIVE_HPP_
#define _BOOST_ARCHIVE_XML_OARCHIVE_HPP_
#include <boost/archive/xml_oarchive.hpp>
#endif

#ifndef _BOOST_SERIALIZATION_NVP_HPP_
#define _BOOST_SERIALIZATION_NVP_HPP_
#include <boost/serialization/nvp.hpp>
#endif

#ifndef _BOOST_SERIALIZATION_LIST_HPP_
#define _BOOST_SERIALIZATION_LIST_HPP_
#include <boost/serialization/list.hpp>
#endif

#ifndef _SBL_GT_POINT_CLOUD_RIGID_REGISTRATION_3_HPP_
#include <SBL/GT/Point_cloud_rigid_registration_3.hpp>
#endif

namespace SBL
{

  namespace Modules
  {

    //List of classes
    template <class ModuleTraits> 
    class T_Space_filling_model_shelling_diagram_comparison_module;


    /**
       \sbl_add_package_internal_class{Space_filling_model_shelling_diagram_comparison,T_Space_filling_model_shelling_diagram_comparison_module,
       Module comparing two input shelling forests using the ordered forest edit distance,
       Module comparing two input shelling forests using the ordered forest edit distance
       \details It computes the ordered forest edit distance from the
       input source shelling forest to the input target shelling
       forest. It offers two modes of comparison:

       \li topological : only the number of particles in shells is used for comparing two shells.

       \li geometrical : pairwise distances between particles in a
       shell are also used for comparing the shells.

       The input shelling forests can be set using the methods
       SBL::Modules::T_Space_filling_model_shelling_diagram_comparison_module::get_source_atom_shelling_forest
       and
       SBL::Modules::T_Space_filling_model_shelling_diagram_comparison_module::get_target_atom_shelling_forest
       that return references to pointers over the input source and
       target shelling forests.
       
       The output is a edit script that lists unitary editions
       (deletion\, insertion and morphing) with their unitary cost for
       transforming the source shelling forest to the target shelling
       forest. Summing all the unitary costs give the total cost of
       the comparison. 

       The output edit script is accessible using the method
       SBL::Modules::T_Space_filling_model_shelling_diagram_comparison_module::get_edit_script
       that returns a reference over a container of unitary editions
       of type
       SBL::Modules::T_Space_filling_model_shelling_diagram_comparison_module::Edit_unit_path.
       
       
       \tparam ModuleTraits Traits class defining the types SBL::Modules::T_Space_filling_model_shelling_diagram_comparison_module::Particle_traits and SBL::Modules::T_Space_filling_model_shelling_diagram_comparison_module::Atom_shelling_forest.
       } 
    */
    template <class ModuleTraits>
    class T_Space_filling_model_shelling_diagram_comparison_module : public SBL::Modules::Module_base
    {

      //Types

    public:

      typedef SBL::Modules::T_Space_filling_model_shelling_diagram_comparison_module<ModuleTraits>      Self;

      typedef SBL::Modules::Module_base                                                                 Base;

      //! \name Traits Requirements
      //! @{

    public:

      //! \copydoc T_Space_filling_model_shelling_diagram_comparison_traits::Particle_traits
      typedef typename ModuleTraits::Particle_traits                                                    Particle_traits;

      //! \copydoc SBL::CADS::T_Cell_complex_shelling_diagram
      typedef typename ModuleTraits::Atom_shelling_forest                                               Atom_shelling_forest;

      //! @}
      //! \name Other Types
      //! @{

    private:

    //! \cond INTERNAL_PUBLIC_METHODS

      class Get_topological_cost;

      class Is_product_edge;

      class Get_geometric_cost;

      class Get_cost;

      class Is_less_shell;

      class Serialized_edit_unit_path;

      //! \endcond

      //! \copydoc SBL::CADS::T_Cell_complex_shelling_diagram::Shell
      typedef typename Atom_shelling_forest::Shell                                                Shell;

      //! \copydoc SBL::CADS::T_Cell_complex_shelling_diagram::Shells_iterator
      typedef typename Atom_shelling_forest::Shells_iterator                                      Shells_iterator;

      //! Representation of a particle .
      typedef typename Particle_traits::Particle_type                                             Particle;

      //! 3D Geometric kernel used for representing the particles (see \sbl_ref_package{ParticleModuleTraits}).
      typedef typename Particle_traits::Geometric_kernel                                          Input_kernel;

      //! Complete graph where vertices are particles, and edges are weighted by the distance between their incident particles.
      typedef boost::adjacency_list<boost::vecS, boost::vecS, boost::undirectedS, 
				    Particle, boost::property<boost::edge_weight_t, 
							      typename Input_kernel::FT> >        Distance_graph;

      //! \copydoc SBL::CADS::T_Vertex_product_graph_traits
      typedef SBL::CADS::T_Vertex_product_graph_traits<Distance_graph>                            Product_graph_traits;

      //! \copydoc SBL::CADS::T_Vertex_product_graph_traits::Product_graph
      typedef typename Product_graph_traits::Product_graph                                        Product_graph;

      //! \copydoc SBL::CADS::T_Vertex_product_graph_builder
      typedef SBL::CADS::T_Vertex_product_graph_builder<Product_graph_traits,
							SBL::CADS::Is_product_vertex_default,
							Is_product_edge>                          Product_graph_builder;

      //! \copydoc SBL::CADS::T_Maximum_clique_finder
      typedef SBL::CADS::T_Maximum_clique_finder<Product_graph>                                   Maximum_clique_finder;

    public:

      //! \copydoc SBL::CADS::T_Cell_complex_shelling_diagram::Graph
      typedef typename Atom_shelling_forest::Graph                                                Graph;

      //! \copydoc SBL::CADS::T_Ordered_forest_edit_distance
      typedef SBL::CADS::T_Ordered_forest_edit_distance<Graph, Get_cost, Is_less_shell>           Ordered_forest_edit_distance;

      //! \copydoc SBL::CADS::T_Ordered_forest_edit_distance::FT
      typedef typename Ordered_forest_edit_distance::FT                                           FT;

      //! \copydoc SBL::CADS::T_Ordered_forest_edit_distance::Edit_unit_path
      typedef typename Ordered_forest_edit_distance::Edit_unit_path                               Edit_unit_path;
    
      //! @}
      //! \name Attributes
      //! @{

    private:

      //! Input source atom shelling forest to compare.
      Atom_shelling_forest*       m_source;

      //! Input target atom shelling forest to compare.
      Atom_shelling_forest*       m_target;

      //! Output path from the source to the target.
      std::vector<Edit_unit_path> m_path;

      //! \cond INTERNAL_PUBLIC_METHODS
      
      //! @}
      //! \name Constructors / Destructors
      //! @{
    
    public:

      //! Constructs the module with default parameters, and no input / output..
      inline T_Space_filling_model_shelling_diagram_comparison_module(void);

      //! Constructs the module by cloning the parameters but not the input / output.
      inline T_Space_filling_model_shelling_diagram_comparison_module(const Self& other);

      //! \endcond

      //! @}
      //! \name Input Accessors
      //! @{
    
    public:

      //! Reference to a pointer to the input source atom shelling forest.
      inline Atom_shelling_forest*& get_source_atom_shelling_forest(void);

      //! Reference to a pointer to the input taret atom shelling forest.
      inline Atom_shelling_forest*& get_target_atom_shelling_forest(void);

      //! @}
      //! \name Output Accessors
      //! @{
    
    public:
      
      //! Const reference to the output edit script.
      inline const std::vector<Edit_unit_path>& get_edit_script(void)const;
      
      //! Reference to the output edit script.
      inline std::vector<Edit_unit_path>& get_edit_script(void);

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

      //! \copydoc SBL::Modules::Module_base::clone
      inline Self* clone(void)const;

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

    };//end class T_Space_filling_model_shelling_diagram_comparison_module

    //Implementation

    //! \cond INTERNAL_PUBLIC_METHODS

    //! \brief Simple less comparator between the shells of an atom shelling forest (requirement of SBL::CADS::T_Ordered_forest_edit_distance)
    //! \details It simply compares the number of cells in the shells.
    template<class ModuleTraits>
    class T_Space_filling_model_shelling_diagram_comparison_module<ModuleTraits>::
      Is_less_shell
    {

      //! \name Attributes
      //! @{

    private:

      //! Atom shelling forest containing the shells to compare.
      Atom_shelling_forest* m_asf;

      //! @}
      //! \name Constructors
      //! @{

    public:

      //! Constuctor initializing the atom shelling forest containing the shells to compare (should not be NULL).
      inline Is_less_shell(Atom_shelling_forest* asf = NULL) 
	: m_asf(asf)
      {
	assert(asf != NULL);
      }

      //! @}
      //! \name Operators
      //! @{

    public:

      //! Compare the number of cells in each shell.
      inline bool operator()(Shell u, Shell v)const
      {
	assert(this->m_asf != NULL);
	return this->m_asf->get_number_of_cells_in_shell(u) < this->m_asf->get_number_of_cells_in_shell(v);
      }

      //! @}

    };//end class Is_less_shell

    //! Topological cost that just compares the number of cells in shells of two atom shelling forests (see section \ref sec-compatch-spec-topo-cmp of user manual).
    template<class ModuleTraits>
    class T_Space_filling_model_shelling_diagram_comparison_module<ModuleTraits>::
      Get_topological_cost
    {

      //Types

    public:

      typedef Get_topological_cost Self;

      //! Cost type, that is an integer from the number of cells in a shell.
      typedef int FT;

      //! \name Operators
      //! @{

    public:

      //! Insertion / Deletion cost, that is the number of cells in a shell.
      FT operator()(Shell u, const Graph& G)const
      { 
	return G[u].get_number_of_cells();
      }

      //! Morphing cost, that is the difference of the number of cells in the shells.
      FT operator()(Shell u, Shell v, const Graph& G1, const Graph& G2)const
      { 
	if(G1[u].get_number_of_cells() < G2[v].get_number_of_cells())
	  return G2[v].get_number_of_cells() - G1[u].get_number_of_cells();
	else
	  return G1[u].get_number_of_cells() - G2[v].get_number_of_cells();
      }

      //! @}

    };//end class Get_topological_cost

    //! Predicate checking if two product vertices are linked by a product edge by comparing the distances between the pair of vertices of each product vertex.
    template<class ModuleTraits>
    class T_Space_filling_model_shelling_diagram_comparison_module<ModuleTraits>::
      Is_product_edge
    {

      //Types

    public:

      typedef Is_product_edge Self;

      //! \name Attributes
      //! @{

    public:

      //! Threshold under which two distances are considered equal.
      static typename Input_kernel::FT epsilon;

      //! @}
      //! \name Operators
      //! @{

    public:

      //! Check that the distance between particles (u1, v1) is equal to the distance between particles (u2, v2) with an epsilon error.
      template <class Element>
      inline bool operator()(Element u1, Element v1, Element u2, Element v2, const Distance_graph& G1, const Distance_graph& G2)const
      { 
	assert((u1 == v1 || boost::edge(u1, v1, G1).second) && (u2 == v2 || boost::edge(u2, v2, G2).second));
	assert(u1 != v1 || u2 != v2);
	typename Input_kernel::FT d1 = (u1 == v1) ? 0 : boost::get(boost::edge_weight, G1, boost::edge(u1, v1, G1).first);
	typename Input_kernel::FT d2 = (u2 == v2) ? 0 : boost::get(boost::edge_weight, G2, boost::edge(u2, v2, G2).first);
	return CGAL::abs(d2 - d1) <= Is_product_edge::epsilon;
      }   

      //! @} 

    };//end class Is_product_edge

    template<class ModuleTraits>
    typename T_Space_filling_model_shelling_diagram_comparison_module<ModuleTraits>::Input_kernel::FT
    T_Space_filling_model_shelling_diagram_comparison_module<ModuleTraits>::Is_product_edge::epsilon = 1;

    //! Geometric cost that compares the distances between particles within a shell with another shell (see section \ref sec-compatch-spec-geom-cmp of user manual).
    template<class ModuleTraits>
    class T_Space_filling_model_shelling_diagram_comparison_module<ModuleTraits>::
      Get_geometric_cost
    {

      //Types

    public:

      typedef Get_geometric_cost Self;

      //! Cost type, that is an integer from the number of cells in a shell.
      typedef int                FT;

      //! \name Attributes
      //! @{

    private:

      //! Builder for the vertex product graph.
      Product_graph_builder builder;

      //! @} 
      //! \name Operators
      //! @{

    public:

      //! Insertion / Deletion cost, that is the number of cells in a shell.
      FT operator()(Shell u, const Graph& G)const
      { 
	return G[u].get_number_of_cells();
      }

      //! Morphing cost, that is the size of a maximum clique of the vertex product graph of distance matrices of the input shells.
      template <class OutputIterator>
      FT operator()(Shell u, Shell v, const Graph& G1, const Graph& G2, typename Input_kernel::FT& lmsd, OutputIterator out)const
      { 
	//construct distances...
	Distance_graph D1;
	for(typename Atom_shelling_forest::Cells_of_shell_iterator it = G1[u].cells_begin(); it != G1[u].cells_end(); it++)
	  boost::add_vertex(*it, D1);
	for(typename boost::graph_traits<Distance_graph>::vertex_iterator it = boost::vertices(D1).first; it != boost::vertices(D1).second; it++)
	  for(typename boost::graph_traits<Distance_graph>::vertex_iterator jt = it; jt != boost::vertices(D1).second; jt++)
	    if(it != jt)
	      { 
		typename boost::graph_traits<Distance_graph>::edge_descriptor e = boost::add_edge(*it, *jt, D1).first;
		boost::put(boost::edge_weight, D1, e, this->get_distance(D1[*it], D1[*jt]));
	      }
      
	Distance_graph D2;
	for(typename Atom_shelling_forest::Cells_of_shell_iterator it = G2[v].cells_begin(); it != G2[v].cells_end(); it++)
	  boost::add_vertex(*it, D2);
	for(typename boost::graph_traits<Distance_graph>::vertex_iterator it = boost::vertices(D2).first; it != boost::vertices(D2).second; it++)
	  for(typename boost::graph_traits<Distance_graph>::vertex_iterator jt = it; jt != boost::vertices(D2).second; jt++)
	    if(it != jt)
	      { 
		typename boost::graph_traits<Distance_graph>::edge_descriptor e = boost::add_edge(*it, *jt, D2).first;
		boost::put(boost::edge_weight, D2, e, this->get_distance(D2[*it], D2[*jt]));
	      }

	//construct the product graph
	Product_graph P;
	builder(D1, D2, P);
      
	//compute a maximum clique
	std::vector<typename Maximum_clique_finder::Vertex> clique;
	Maximum_clique_finder finder;
	finder(P, std::back_inserter(clique));

	//computes the Lmsd from the clique
	std::vector<typename Input_kernel::Point_3> particles_1;
	std::vector<typename Input_kernel::Point_3> particles_2;
	for(unsigned i = 0; i < clique.size(); i++)
	  {
	    *out = std::make_pair(D1[P[clique[i]].element_1], D2[P[clique[i]].element_2]);
	    particles_1.push_back(typename Input_kernel::Point_3(D1[P[clique[i]].element_1].x(),
								 D1[P[clique[i]].element_1].y(),
								 D1[P[clique[i]].element_1].z()));
	    particles_2.push_back(typename Input_kernel::Point_3(D2[P[clique[i]].element_2].x(),
								 D2[P[clique[i]].element_2].y(),
								 D2[P[clique[i]].element_2].z()));
	  }
	SBL::GT::T_Point_cloud_rigid_registration_3<typename Input_kernel::FT> registration;
	std::vector<typename Input_kernel::Point_3> registered_particles_2;
	registration(particles_1, particles_2, std::back_inserter(registered_particles_2));
	
	lmsd = 0;
	
	for(unsigned i = 0; i < clique.size(); i++)
	  {
	    typename Input_kernel::FT xx =  particles_1[i].x() - registered_particles_2[i].x();
	    typename Input_kernel::FT yy =  particles_1[i].y() - registered_particles_2[i].y();
	    typename Input_kernel::FT zz =  particles_1[i].z() - registered_particles_2[i].z();
	    lmsd += xx*xx + yy*yy + zz*zz;
	  }
	
	//return the number of particles not common to D1 and D2
	assert(boost::num_vertices(D1) >= clique.size());
	assert(boost::num_vertices(D2) >= clique.size());
	return boost::num_vertices(D1) + boost::num_vertices(D2) - 2*clique.size();
      }

      //! Morphing cost, that is the size of a maximum clique of the vertex product graph of distance matrices of the input shells.
      FT operator()(Shell u, Shell v, const Graph& G1, const Graph& G2, typename Input_kernel::FT& lmsd)const
      {
	std::vector<std::pair<Particle, Particle> > matches;
	return Self::operator()(u, v, G1, G2, lmsd, std::back_inserter(matches));
      }

      //! Morphing cost, that is the size of a maximum clique of the vertex product graph of distance matrices of the input shells.
      FT operator()(Shell u, Shell v, const Graph& G1, const Graph& G2)const
      {
	typename Input_kernel::FT lmsd;
	return Self::operator()(u, v, G1, G2, lmsd);
      }

      //! @} 
      //! \name Accessors
      //! @{

    private:

      //! Euclidean distance between two particles.
      typename Input_kernel::FT get_squared_distance(const Particle& p1, const Particle& p2)const
      { 
	typename Input_kernel::FT x = p1.x() - p2.x();
	typename Input_kernel::FT y = p1.y() - p2.y();
	typename Input_kernel::FT z = p1.z() - p2.z();
	return x*x + y*y + z*z;
      }

      //! Euclidean distance between two particles.
      typename Input_kernel::FT get_distance(const Particle& p1, const Particle& p2)const
      {
	return CGAL::sqrt(this->get_squared_distance(p1, p2));
      }

    public:

      //! Set the threshold for considering two distances between two sets of two particles equal.
      static inline void set_equal_distance_threshold(double epsilon)
      {
	Is_product_edge::epsilon = epsilon;
      }

      //! Get the threshold for considering two distances between two sets of two particles equal.
      static inline const typename Input_kernel::FT& get_equal_distance_threshold(void)
      {
	return Is_product_edge::epsilon;
      }

      //! @} 
    
    };//end class  Get_geometric_cost

    //! Wrapper for the cost allowing to switch between topological and geometric cost (see section \ref sec-compatch-goals of user manual).
    template<class ModuleTraits>
    class T_Space_filling_model_shelling_diagram_comparison_module<ModuleTraits>::
      Get_cost
    {

      //Types

    public:

      typedef Get_cost Self;

      //! Cost type, that is an integer from the number of cells in a shell.
      typedef int      FT;

      //! \name Attributes
      //! @{

    public:


      //! Representation of the mode (t for topological and g for geometric)
      static char mode;

    private:

      //! Construct the topological cost in the algorithm.
      Get_topological_cost t_cost;

      //! Construct the geometric cost in the algorithm.
      Get_geometric_cost g_cost;

      //! @}
      //! \name Operators
      //! @{

    public:

      //! Inerstion / Deltion cost.
      FT operator()(Shell u, const Graph& G)const
      { 
	FT cost = 0;
	switch(Get_cost::mode)
	  { 
	  case 't': cost = t_cost(u, G);break;
	  case 'g': cost = g_cost(u, G);break;
	  default : assert(false);
	  }
	return cost;
      }

      //! Morphing cost from u to v.
      FT operator()(Shell u, Shell v, const Graph& G1, const Graph& G2)const
      { 
	FT cost = 0;
	switch(Get_cost::mode)
	  { 
	  case 't': cost = t_cost(u, v, G1, G2);break;
	  case 'g': cost = g_cost(u, v, G1, G2);break;
	  default : assert(false);
	  }
	return cost;
      }

      //! @}

    };//end class Get_cost

    template<class ModuleTraits>
    char T_Space_filling_model_shelling_diagram_comparison_module<ModuleTraits>::Get_cost::mode = 't';

    //! Serialized data structure for the Edit_unit_path.
    template<class ModuleTraits>
    class T_Space_filling_model_shelling_diagram_comparison_module<ModuleTraits>::
      Serialized_edit_unit_path
    {

      //! \name Attributes
      //! @{

    public:

      //! Source atom shelling forest.
      static const Atom_shelling_forest* m_forest_A;

      //! Target atom shelling forest.
      static const Atom_shelling_forest* m_forest_B;

    private:

      //! Edit unit path to be serialized.
      Edit_unit_path m_path;

      //! @}
      //! \name Constructors
      //! @{

    public:

      //! Constructor initializing the edit unit path to be serialized.
      inline Serialized_edit_unit_path(const Edit_unit_path& path)
	: m_path(path)
      {
      }

      //! @}
      //! \name Serialization
      //! @{

    public:

      //! Serialize in an archive the edit unit path.
      template<class Archive> 
      inline void serialize(Archive& ar, const unsigned version)
      {
	std::string type;
	switch(boost::get<0>(this->m_path))
	  {
	  case Ordered_forest_edit_distance::NULL_EDITION :
	    assert(false);
	    break;
	  case Ordered_forest_edit_distance::MORPHING : 
	    type = "morphing";
	    break;
	  case Ordered_forest_edit_distance::DELETION :
	    type = "deletion";
	    break;
	  case Ordered_forest_edit_distance::INSERTION :
	    type = "insertion"; 
	    break;
	  }

	ar & boost::serialization::make_nvp("type", type);
	if(boost::get<0>(this->m_path) != Ordered_forest_edit_distance::INSERTION)
	  {
	    std::list<Particle> particles_A(this->m_forest_A->cells_begin(boost::get<1>(this->m_path)), this->m_forest_A->cells_end(boost::get<1>(this->m_path)));
	    ar & boost::serialization::make_nvp("source", particles_A);
	  }
	if(boost::get<0>(this->m_path) != Ordered_forest_edit_distance::DELETION)
	  {
	    std::list<Particle> particles_B(this->m_forest_B->cells_begin(boost::get<2>(this->m_path)), this->m_forest_B->cells_end(boost::get<2>(this->m_path)));
	    ar & boost::serialization::make_nvp("target", particles_B);
	  }
	ar & boost::serialization::make_nvp("cost", boost::get<3>(this->m_path));
      }    

      //! @}

    };//end class Serialized_edit_unit_path

    template<class ModuleTraits>
    const typename T_Space_filling_model_shelling_diagram_comparison_module<ModuleTraits>::Atom_shelling_forest*
    T_Space_filling_model_shelling_diagram_comparison_module<ModuleTraits>::Serialized_edit_unit_path::m_forest_A = NULL;

    template<class ModuleTraits>
    const typename T_Space_filling_model_shelling_diagram_comparison_module<ModuleTraits>::Atom_shelling_forest*
    T_Space_filling_model_shelling_diagram_comparison_module<ModuleTraits>::Serialized_edit_unit_path::m_forest_B = NULL;
      
    template<class ModuleTraits>
    T_Space_filling_model_shelling_diagram_comparison_module<ModuleTraits>::
    T_Space_filling_model_shelling_diagram_comparison_module(void)
      : Base(),
	m_source(NULL),
	m_target(NULL)
    {
    }

    template<class ModuleTraits>
    T_Space_filling_model_shelling_diagram_comparison_module<ModuleTraits>::
    T_Space_filling_model_shelling_diagram_comparison_module(const Self& other)
      : Base(),
	m_source(NULL),
	m_target(NULL)
    {
    }

    //! \endcond

    template<class ModuleTraits>
    typename T_Space_filling_model_shelling_diagram_comparison_module<ModuleTraits>::Atom_shelling_forest*&
    T_Space_filling_model_shelling_diagram_comparison_module<ModuleTraits>::
    get_source_atom_shelling_forest(void)
    {
      return this->m_source;
    }

    template<class ModuleTraits>
    typename T_Space_filling_model_shelling_diagram_comparison_module<ModuleTraits>::Atom_shelling_forest*&
    T_Space_filling_model_shelling_diagram_comparison_module<ModuleTraits>::
    get_target_atom_shelling_forest(void)
    {
      return this->m_target;
    }

    template<class ModuleTraits>
    const std::vector<typename T_Space_filling_model_shelling_diagram_comparison_module<ModuleTraits>::Edit_unit_path>&
    T_Space_filling_model_shelling_diagram_comparison_module<ModuleTraits>::get_edit_script(void)const
    {
      return this->m_path;
    }

    template<class ModuleTraits>
    std::vector<typename T_Space_filling_model_shelling_diagram_comparison_module<ModuleTraits>::Edit_unit_path>&
    T_Space_filling_model_shelling_diagram_comparison_module<ModuleTraits>::get_edit_script(void)
    {
      return this->m_path;
    }

    template<class ModuleTraits>
    void
    T_Space_filling_model_shelling_diagram_comparison_module<ModuleTraits>::
    run(unsigned verbose, std::ostream& out)
    {
      this->m_path.clear();

      Ordered_forest_edit_distance ofed;
      ofed(this->m_source->get_graph(), this->m_target->get_graph(),  std::back_inserter(this->m_path), 
	   Get_cost(),
	   Is_less_shell(this->m_source), Is_less_shell(this->m_target));
      
    }

    template<class ModuleTraits>
    bool
    T_Space_filling_model_shelling_diagram_comparison_module<ModuleTraits>::
    is_runnable(void)const
    {
      return true;
    }

    template<class ModuleTraits>
    void
    T_Space_filling_model_shelling_diagram_comparison_module<ModuleTraits>::
    statistics(std::ostream& out)
    {
      FT cost = 0;
      unsigned nb_morph = 0;
      unsigned nb_ins = 0;
      unsigned nb_del = 0;
      for(unsigned i = 0; i < this->m_path.size(); i++)
	{
	  cost += boost::get<3>(this->m_path[i]);
	  switch(boost::get<0>(this->m_path[i]))
	    {
	    case Ordered_forest_edit_distance::MORPHING  : nb_morph++; break;
	    case Ordered_forest_edit_distance::INSERTION : nb_ins++; break;
	    case Ordered_forest_edit_distance::DELETION  : nb_del++; break;
	    default                                      : assert(false); break;
	    }
	}

      Ordered_forest_edit_distance ofed;
      Atom_shelling_forest empty_forest;
      FT cost_A = ofed(this->m_source->get_graph(), empty_forest.get_graph(), 
		       Get_cost(), 
		       Is_less_shell(this->m_source), Is_less_shell(&empty_forest));
      FT cost_B = ofed(this->m_target->get_graph(), empty_forest.get_graph(), 
		       Get_cost(), 
		       Is_less_shell(this->m_target), Is_less_shell(&empty_forest));

      out << "-- Dissimilarity Score: " << CGAL::to_double(cost) / CGAL::to_double(cost_A + cost_B) << std::endl;
      out << "-- Forest Edit Script: " << std::endl;
      out << "-- -- " << nb_morph << " matching" << std::endl;
      out << "-- -- " << nb_ins << " insertions" << std::endl;
      out << "-- -- " << nb_del << " deletions" << std::endl;

      if(Get_cost::mode == 'g')
	{
	  out << "-- (#particles in source, #particles in target, #aligned particles, lRMSD) per match:" << std::endl;
	  FT total_number_of_aligned_particles = 0;
	  FT total_number_of_cells_source = 0;
	  FT total_number_of_cells_target = 0;
	  std::vector<std::pair<Particle, Particle> > matches;
	  for(unsigned i = 0; i < this->m_path.size(); i++)
	    if(boost::get<0>(this->m_path[i]) == Ordered_forest_edit_distance::MORPHING)
	      {
		FT number_of_aligned_particles = (this->m_source->get_number_of_cells_in_shell(boost::get<1>(this->m_path[i])) + this->m_target->get_number_of_cells_in_shell(boost::get<2>(this->m_path[i])) - boost::get<3>(this->m_path[i]))/2;
		total_number_of_aligned_particles += number_of_aligned_particles;
		typename Input_kernel::FT lmsd = 0;
		Get_geometric_cost()(boost::get<1>(this->m_path[i]), boost::get<2>(this->m_path[i]), this->m_source->get_graph(), this->m_target->get_graph(), lmsd, std::back_inserter(matches));
		total_number_of_cells_source += this->m_source->get_number_of_cells_in_shell(boost::get<1>(this->m_path[i]));
		total_number_of_cells_target += this->m_target->get_number_of_cells_in_shell(boost::get<2>(this->m_path[i]));
		out << "-- -- (" << this->m_source->get_number_of_cells_in_shell(boost::get<1>(this->m_path[i])) << ", "
		    << this->m_target->get_number_of_cells_in_shell(boost::get<2>(this->m_path[i])) << ", "
		    << number_of_aligned_particles << ", " << CGAL::sqrt(lmsd/number_of_aligned_particles) << ")" << std::endl;
	      }
	    else if(boost::get<0>(this->m_path[i]) == Ordered_forest_edit_distance::DELETION)
	      {
		total_number_of_cells_source += this->m_source->get_number_of_cells_in_shell(boost::get<1>(this->m_path[i]));
	      }
	    else if(boost::get<0>(this->m_path[i]) == Ordered_forest_edit_distance::INSERTION)
	      {
		total_number_of_cells_target += this->m_target->get_number_of_cells_in_shell(boost::get<2>(this->m_path[i]));
	      }

	//computes the Lmsd from the clique
	  std::vector<typename Input_kernel::Point_3> particles_1;
	  std::vector<typename Input_kernel::Point_3> particles_2;
	  for(unsigned i = 0; i < matches.size(); i++)
	    {
	      particles_1.push_back(typename Input_kernel::Point_3(matches[i].first.x(),
								   matches[i].first.y(),
								   matches[i].first.z()));
	      particles_2.push_back(typename Input_kernel::Point_3(matches[i].second.x(),
								   matches[i].second.y(),
								   matches[i].second.z()));
	    }
	  SBL::GT::T_Point_cloud_rigid_registration_3<typename Input_kernel::FT> registration;
	  std::vector<typename Input_kernel::Point_3> registered_particles_2;
	  registration(particles_1, particles_2, std::back_inserter(registered_particles_2));
	
	  typename Input_kernel::FT total_lmsd = 0;	
	  for(unsigned i = 0; i < matches.size(); i++)
	    {
	      typename Input_kernel::FT xx =  particles_1[i].x() - registered_particles_2[i].x();
	      typename Input_kernel::FT yy =  particles_1[i].y() - registered_particles_2[i].y();
	      typename Input_kernel::FT zz =  particles_1[i].z() - registered_particles_2[i].z();
	      total_lmsd += xx*xx + yy*yy + zz*zz;
	    }
	  
	  out << "-- -- Total: (" << total_number_of_cells_source << ", "
	      << total_number_of_cells_target << ", "
	      << total_number_of_aligned_particles << ", " << CGAL::sqrt(total_lmsd/total_number_of_aligned_particles) << ")" << std::endl;
	}

    }

    template<class ModuleTraits>
    T_Space_filling_model_shelling_diagram_comparison_module<ModuleTraits>*
    T_Space_filling_model_shelling_diagram_comparison_module<ModuleTraits>::
    clone(void)const
    {
      return new Self(*this);
    }
      
    template<class ModuleTraits>
    std::string
    T_Space_filling_model_shelling_diagram_comparison_module<ModuleTraits>::
    get_name(void)const
    {
      return "Space_filling_model_shelling_diagram_comparison";
    }

    template<class ModuleTraits>
    boost::program_options::options_description
    T_Space_filling_model_shelling_diagram_comparison_module<ModuleTraits>::
    add_options(void)
    {    
      boost::program_options::options_description options("Atom Shelling Forests Comparison");
      options.add_options()
	("comparison-mode",boost::program_options::value<char>(&Get_cost::mode)->default_value('t'),"Mode for the cost calculation: t for topological (default) and g for geometric")
	("comparison-epsilon",boost::program_options::value<double>(&Is_product_edge::epsilon)->default_value(Get_geometric_cost::get_equal_distance_threshold(), "1"),"For geometric comparisons, error on the distance comparison");

      return options;
    }

    template<class ModuleTraits>
    bool
    T_Space_filling_model_shelling_diagram_comparison_module<ModuleTraits>::
    check_options(std::string& message)const
    {
      if(Get_cost::mode != 't' && Get_cost::mode != 'g')
	{
	  message = "Error: mode should be only t (topological) or g (geometric).";
	  return false;
	}
      if(Is_product_edge::epsilon <= 0)
	{
	  message = "Error: epsilon should be strictely positive.";
	  return false;
	}
      return true;
    }

    template<class ModuleTraits>
    std::string
    T_Space_filling_model_shelling_diagram_comparison_module<ModuleTraits>::
    get_output_prefix(void)const
    {
      return Base::get_output_prefix();
    }

    template<class ModuleTraits>
    void
    T_Space_filling_model_shelling_diagram_comparison_module<ModuleTraits>::
    report(const std::string& prefix)
    {
      std::string xml_file_name = prefix + "_forest_edit_script.xml";
      std::ofstream xml_out(xml_file_name.c_str());
      boost::archive::xml_oarchive* xml = new boost::archive::xml_oarchive(xml_out);
      Serialized_edit_unit_path::m_forest_A = this->m_source;
      Serialized_edit_unit_path::m_forest_B = this->m_target;
      std::list<Serialized_edit_unit_path> path;
      for(unsigned i = 0; i < this->m_path.size(); i++)
	path.push_back(this->m_path[i]);
      *xml << boost::serialization::make_nvp("forest_edit_script", path);
      delete xml;
      xml_out.close();



      //construct maps from vertices to their names in the dot graph
      std::map<Shell, unsigned> to_indices_A;
      std::map<Shell, unsigned> to_indices_B;
      unsigned i = 0;
      for(Shells_iterator it = this->m_source->shells_begin(); it != this->m_source->shells_end(); i++, it++)
	to_indices_A.insert(std::make_pair(*it, i));
      i = 0;
      for(Shells_iterator it = this->m_target->shells_begin(); it != this->m_target->shells_end(); i++, it++)
	to_indices_B.insert(std::make_pair(*it, i));

      std::string dot_file_name = prefix + "_forest_edit_matching.dot";
      std::ofstream out(dot_file_name.c_str());

      out << "digraph Matching {" << std::endl;
      out << "rankdir=TB" << std::endl;

      std::ostringstream oss_A;
      this->m_source->print(oss_A);
      std::istringstream iss_A(oss_A.str());
      std::string line;

      std::ostringstream oss_B;
      this->m_target->print(oss_B);
      std::istringstream iss_B(oss_B.str());
      out << "subgraph cluster_B {" << std::endl;
      out << "label=\"target\"" << std::endl;
      do
	{
	  std::getline(iss_B, line);
	  if(line.find("}") != std::string::npos)
	    continue;
	  if(line.find("V") != std::string::npos)
	    out << line << std::endl;
	}
      while(line.find("}") == std::string::npos);
      out << "}" << std::endl;
      
      out << "subgraph cluster_A {" << std::endl;
      out << "label=\"source\"" << std::endl;
      do
	{
	  std::getline(iss_A, line);
	  if(line.find("}") != std::string::npos)
	    continue;
	  if(line.find("V") != std::string::npos)
	    {
	      while(line.find_first_of("V") != std::string::npos)
		line = line.replace(line.find_first_of("V"), 1, "U");
	      out << line << std::endl;
	    }
	}
      while(line.find("}") == std::string::npos);
      out << "}" << std::endl;

      for(unsigned i = 0; i < this->m_path.size(); i++)
	if(boost::get<0>(this->m_path[i]) == Ordered_forest_edit_distance::MORPHING)
	  {
	    out << "U" << to_indices_A[boost::get<1>(this->m_path[i])] << " -> "
		<< "V" << to_indices_B[boost::get<2>(this->m_path[i])] 
		<< "[constraint=false, style=dashed, label=\""
		<< boost::get<3>(this->m_path[i]) << "\"]" << std::endl;
	  }
      
      out << "}" << std::endl;
      
      out.close();
    }


  }

}


#endif
