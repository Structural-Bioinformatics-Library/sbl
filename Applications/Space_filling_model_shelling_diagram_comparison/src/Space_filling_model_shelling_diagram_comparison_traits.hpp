#ifndef _SPACE_FILLING_MODEL_SHELLING_DIAGRAM_COMPARISON_TRAITS_HPP_
#define _SPACE_FILLING_MODEL_SHELLING_DIAGRAM_COMPARISON_TRAITS_HPP_

/**
   \file Space_filling_model_shelling_diagram_comparison_traits.hpp

   \brief Traits class defining the types for comparing the shelling diagrams of two binding patches.

   \author Tom Dreyfus

 */

//Shelling Diagram

#ifndef _SBL_CADS_CELL_COMPLEX_SHELLING_DIAGRAM_HPP_
#include <SBL/CADS/Cell_complex_shelling_diagram.hpp>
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

#ifndef _SBL_CADS_MAXIMAL_CLIQUE_FINDER_HPP_
#include <SBL/CADS/Maximal_clique_finder.hpp>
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

#ifndef _STL_IOSTREAM_
#define _STL_IOSTREAM_
#include <iostream>
#endif

#ifndef _STL_FSTREAM_
#define _STL_FSTREAM_
#include <fstream>
#endif

//List of classes
template <class ParticleTraits> struct T_Space_filling_model_shelling_diagram_comparison_traits;


/**
   \addPackageComponent{Space_filling_model_shelling_diagram_comparison, T_Space_filling_model_shelling_diagram_comparison_traits,
   Traits class defining the types for comparing the shelling diagrams of two binding patches.,

   \details The only input being the shelling diagrams\, this class is
   designed such that any shelling diagram whose cells are particles
   can be used. The definition of the particle used in the shelling
   diagrams as to be defined in the ParticleTraits class.

   \tparam ParticleTraits Traits class defining the base
   representation of a particle (see \refPackage{ParticleTraits}).
 }
*/
template <class ParticleTraits>
struct T_Space_filling_model_shelling_diagram_comparison_traits
{

  //Types

public:

  typedef T_Space_filling_model_shelling_diagram_comparison_traits<ParticleTraits>  Self;

  //! \name Atom Shelling Forest
  //! @{

public:

  //! Representation of a particle of the molecular structure (see \refPackage{ParticleTraits}).
  typedef typename ParticleTraits::Particle_base                    Particle;

  //! Representation of the shelling diagram of a binding patch (see \refPackage{Cell_complex_shelling_diagram}).
  typedef SBL::CADS::T_Cell_complex_shelling_diagram<Particle>      Atom_shelling_forest;

private:

  //! Representation of a shell of an atom shelling forest (see \refPackage{Cell_complex_shelling_diagram}).
  typedef typename Atom_shelling_forest::Shell                      Shell;

  //! Iterator over the shells of an atom shelling forest (see \refPackage{Cell_complex_shelling_diagram}).
  typedef typename Atom_shelling_forest::Shells_iterator            Shells_iterator;

  //! Underlaying graph of the atom shelling forest (see \refPackage{Cell_complex_shelling_diagram}).
  typedef typename Atom_shelling_forest::Base::Graph                Graph;

  //! @}
  //! \name Topological Comparison Cost
  //! @{

public:

  //! \cond INTERNAL_PUBLIC_METHODS
  struct Get_topological_cost;
  //! \endcond

  //! @}
  //! \name Geometric Comparison Cost
  //! @{

private:

  //! 3D Geometric kernel used for representing the particles (see \refPackage{ParticleTraits}).
  typedef typename ParticleTraits::Geometric_kernel                 Input_kernel;

  //! Complete graph where vertices are particles, and edges are weighted by the distance between the incident particles.
  typedef boost::adjacency_list<boost::vecS, boost::vecS, boost::undirectedS, 
				Particle, boost::property<boost::edge_weight_t, 
							  typename Input_kernel::FT> > Distance_graph;

  //! Traits class defining types for a vertex product graph of two distance graphes (see \refPackage{Product_graph}).
  typedef SBL::CADS::T_Vertex_product_graph_traits<Distance_graph>                     Product_graph_traits;

  //! Vertex product graph of two distance graphes (see \refPackage{Product_graph}).
  typedef typename Product_graph_traits::Product_graph                                 Product_graph;

  //! \cond INTERNAL_PUBLIC_METHODS
  struct Is_product_edge;
  //! \endcond 

  //! Builder for a vertex product graph of two distance graphes, using predicates for inserting product vertices and product edges (see \refPackage{Product_graph}).
  typedef SBL::CADS::T_Vertex_product_graph_builder<Product_graph_traits,
						    SBL::CADS::Is_product_vertex_default,
						    Is_product_edge>                          Product_graph_builder;

  //! Solver of maximal clique over a vertex product graph (see \refPackage{Maximal_clique_finder}).
  typedef SBL::CADS::T_Maximal_clique_finder<Product_graph>                                   Maximal_clique_finder;

public:

  //! \cond INTERNAL_PUBLIC_METHODS
  struct Get_geometric_cost;
  //! \endcond

  //! @}
  //! \name Tree Edit Distance
  //! @{

public:

  struct Get_cost;

  //! \cond INTERNAL_PUBLIC_METHODS
  struct Is_less_shell;
  //! \endcond

  //! Tree edit distance algorithm over the underlaying graphes of atom shelling forests (see \refPackage{Ordered_forest_edit_distance}).
  typedef SBL::CADS::T_Ordered_forest_edit_distance<Graph, Get_cost, Is_less_shell> Ordered_forest_edit_distance;

  //! Number type of the cost of the tree edit distance (see \refPackage{Ordered_forest_edit_distance}).
  typedef typename Ordered_forest_edit_distance::FT                                 FT;

  //! Data structure representing a single step in the output edition of the tree edit distance (see \refPackage{Ordered_forest_edit_distance}).
  typedef typename Ordered_forest_edit_distance::Edit_unit_path                     Edit_unit_path;


  //! \cond INTERNAL_PUBLIC_METHODS
  struct Serialized_edit_unit_path;
  //! \endcond

  //! @}
  
};//end struct T_Space_filling_model_shelling_diagram_comparison_traits

//Implementation

  //! \cond INTERNAL_PUBLIC_METHODS
//! \brief Simple less comparator between the shells of an atom shelling forest (requirement of SBL::CADS::T_Ordered_forest_edit_distance)
//! \details It simply compares the number of cells in the shells.
template<class ParticleTraits>
struct T_Space_filling_model_shelling_diagram_comparison_traits<ParticleTraits>::
  Is_less_shell
{

  //Types

public:

  typedef Is_less_shell Self;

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

};//end struct Is_less_shell

//! Topological cost that just compares the number of cells in shells of two atom shelling forests (see section \ref sec-compatch-spec-topo-cmp of user manual).
template<class ParticleTraits>
struct T_Space_filling_model_shelling_diagram_comparison_traits<ParticleTraits>::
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

};//end struct Get_topological_cost

//! Predicate checking if two product vertices are linked by a product edge by comparing the distances between the pair of vertices of each product vertex.
template<class ParticleTraits>
struct T_Space_filling_model_shelling_diagram_comparison_traits<ParticleTraits>::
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
    if(u1 == v1 || u2 == v2)
      return false;

    typename Input_kernel::FT d1 = (u1 == v1) ? 0 : boost::get(boost::edge_weight, G1, boost::edge(u1, v1, G1).first);
    typename Input_kernel::FT d2 = (u2 == v2) ? 0 : boost::get(boost::edge_weight, G2, boost::edge(u2, v2, G2).first);
    if(d1 < d2)
      return d2 - d1 <= Is_product_edge::epsilon;
    else
      return d1 - d2 <= Is_product_edge::epsilon;
  }   

  //! @} 

};//end struct Is_product_edge

template<class ParticleTraits>
typename T_Space_filling_model_shelling_diagram_comparison_traits<ParticleTraits>::Input_kernel::FT
T_Space_filling_model_shelling_diagram_comparison_traits<ParticleTraits>::Is_product_edge::epsilon = 0.00001;

//! Geometric cost that compares the distances between particles within a shell with another shell (see section \ref sec-compatch-spec-geom-cmp of user manual).
template<class ParticleTraits>
struct T_Space_filling_model_shelling_diagram_comparison_traits<ParticleTraits>::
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

  //! Morphing cost, that is the size of a maximal clique of the vertex product graph of distance matrices of the input shells.
  FT operator()(Shell u, Shell v, const Graph& G1, const Graph& G2)const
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
	    boost::put(boost::edge_weight, D1, e, this->get_distance(D2[*it], D2[*jt]));
	  }

    //construct the product graph
    Product_graph P;
    builder(D1, D2, P);
      
    //compute a maximal clique
    std::vector<typename Maximal_clique_finder::Vertex> clique;
    Maximal_clique_finder finder;
    finder(P, std::back_inserter(clique));

    //return the number of particles not common to D1 and D2
    assert(boost::num_vertices(D1) >= clique.size());
    assert(boost::num_vertices(D2) >= clique.size());
    return boost::num_vertices(D1) + boost::num_vertices(D2) - 2*clique.size();
  }

  //! @} 
  //! \name Accessors
  //! @{

private:

  //! Euclidean distance between two particles.
  typename Input_kernel::FT get_distance(const Particle& p1, const Particle& p2)const
  { 
    typename Input_kernel::FT x = p1.x() - p2.x();
    typename Input_kernel::FT y = p1.y() - p2.y();
    typename Input_kernel::FT z = p1.z() - p2.z();
    return CGAL::sqrt(x*x + y*y + z*z);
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
    
};//end struct  Get_geometric_cost
//! \endcond

//! Wrapper for the cost allowing to switch between topological and geometric cost (see section \ref sec-compatch-spec-problems of user manual).
template<class ParticleTraits>
struct T_Space_filling_model_shelling_diagram_comparison_traits<ParticleTraits>::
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
    switch(Get_cost::mode)
      { 
      case 't': return t_cost(u, G);
      case 'g': return g_cost(u, G);
      default : assert(false);
      }
  }

  //! Morphing cost from u to v.
  FT operator()(Shell u, Shell v, const Graph& G1, const Graph& G2)const
  { 
    switch(Get_cost::mode)
      { 
      case 't': return t_cost(u, v, G1, G2);
      case 'g': return g_cost(u, v, G1, G2);
      default : assert(false);
      }
  }

  //! @}

};//end struct Get_cost

template<class ParticleTraits>
char
T_Space_filling_model_shelling_diagram_comparison_traits<ParticleTraits>::Get_cost::mode = 't';

//! \cond INTERNAL_PUBLIC_METHODS
//! Serialized data structure for the Edit_unit_path.
template<class ParticleTraits>
struct T_Space_filling_model_shelling_diagram_comparison_traits<ParticleTraits>::
Serialized_edit_unit_path
{

  //Types

public:

  typedef Serialized_edit_unit_path Self;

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
    switch(this->m_path.get<0>())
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
    if(this->m_path.get<0>() != Ordered_forest_edit_distance::INSERTION)
      {
	std::list<Particle> particles_A(this->m_forest_A->cells_begin(this->m_path.get<1>()), this->m_forest_A->cells_end(this->m_path.get<1>()));
	ar & boost::serialization::make_nvp("source", particles_A);
      }
    if(this->m_path.get<0>() != Ordered_forest_edit_distance::DELETION)
      {
	std::list<Particle> particles_B(this->m_forest_B->cells_begin(this->m_path.get<2>()), this->m_forest_B->cells_end(this->m_path.get<2>()));
	ar & boost::serialization::make_nvp("target", particles_B);
      }
    ar & boost::serialization::make_nvp("cost", this->m_path.get<3>());
  }    

  //! @}

};//end struct Serialized_edit_unit_path

template<class ParticleTraits>
const typename T_Space_filling_model_shelling_diagram_comparison_traits<ParticleTraits>::Atom_shelling_forest*
T_Space_filling_model_shelling_diagram_comparison_traits<ParticleTraits>::Serialized_edit_unit_path::m_forest_A = NULL;

template<class ParticleTraits>
const typename T_Space_filling_model_shelling_diagram_comparison_traits<ParticleTraits>::Atom_shelling_forest*
T_Space_filling_model_shelling_diagram_comparison_traits<ParticleTraits>::Serialized_edit_unit_path::m_forest_B = NULL;
//! \endcond


#endif
