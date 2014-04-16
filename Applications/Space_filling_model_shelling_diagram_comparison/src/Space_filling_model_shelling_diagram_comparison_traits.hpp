#ifndef _SPACE_FILLING_MODEL_SHELLING_DIAGRAM_COMPARISON_TRAITS_HPP_
#define _SPACE_FILLING_MODEL_SHELLING_DIAGRAM_COMPARISON_TRAITS_HPP_

/**
\file Space_filling_model_shelling_diagram_comparison_traits.hpp

\brief Instantiations of the types in Core with types in Models for Space_filling_model_shelling_diagram_comparison.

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


//Statistics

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
\struct T_Space_filling_model_shelling_diagram_comparison_traits

\brief Instantiations of the types in Core with types in Models for Space_filling_model_shelling_diagram_comparison.

*/
template <class ParticleTraits>
struct T_Space_filling_model_shelling_diagram_comparison_traits
{

public:

  typedef T_Space_filling_model_shelling_diagram_comparison_traits<ParticleTraits>  Self;

  //Particles Definitions

public:

  typedef ParticleTraits                                             Particle_traits;

  typedef typename Particle_traits::Particle_base                    Particle;

  typedef typename Particle_traits::Molecular_system                 Molecular_system;

  typedef typename Particle_traits::Geometric_kernel                 Input_kernel;

  //Shelling Forest

public:

  typedef SBL::CADS::T_Cell_complex_shelling_diagram<Particle>            Atom_shelling_forest;

  //Comparison tools

public:

  typedef typename Atom_shelling_forest::Base::Graph                   Graph;

  typedef typename Atom_shelling_forest::Shells_iterator               Shells_iterator;

  typedef typename Atom_shelling_forest::Shell                         Shell;

  struct Is_lower_shell
  {
  private:
    Atom_shelling_forest* m_asf;
  public:
    inline Is_lower_shell(Atom_shelling_forest* asf = NULL) 
      : m_asf(asf)
    {
    }
    inline bool operator()(Shell u, Shell v)const
    {
      assert(this->m_asf != NULL);
      return this->m_asf->get_number_of_cells_in_shell(u) < this->m_asf->get_number_of_cells_in_shell(v);
    }
  };

  //Topological Comparison

public:

  struct Get_topological_cost
  {
    typedef int FT;

    FT operator()(Shell u, const Graph& G)const
    { 
      return G[u].get_number_of_cells();
    }

    FT operator()(Shell u, Shell v, const Graph& G1, const Graph& G2)const
    { 
      if(G1[u].get_number_of_cells() < G2[v].get_number_of_cells())
	return G2[v].get_number_of_cells() - G1[u].get_number_of_cells();
      else
	return G1[u].get_number_of_cells() - G2[v].get_number_of_cells();
    }
  };

  //Geometric Comparison

public:

  typedef boost::adjacency_list<boost::vecS, boost::vecS, boost::undirectedS, 
				Particle, boost::property<boost::edge_weight_t, 
							  typename Input_kernel::FT> > Distance_graph;

  typedef SBL::CADS::T_Vertex_product_graph_traits<Distance_graph>                     Product_graph_traits;

  typedef typename Product_graph_traits::Product_graph                                 Product_graph;

  struct Is_product_edge
  {
    static typename Input_kernel::FT epsilon;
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
  };

  typedef SBL::CADS::T_Vertex_product_graph_builder<Product_graph_traits,
						    SBL::CADS::Is_product_vertex_default,
						    Is_product_edge>                          Product_graph_builder;

  typedef SBL::CADS::T_Maximal_clique_finder<Product_graph>                                   Maximal_clique_finder;

  struct Get_geometric_cost
  {
    typedef int FT;
    Product_graph_builder builder;
    FT operator()(Shell u, const Graph& G)const
    { 
      return G[u].get_number_of_cells();
    }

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

    typename Input_kernel::FT get_distance(const Particle& p1, const Particle& p2)const
    { 
      typename Input_kernel::FT x = p1.x() - p2.x();
      typename Input_kernel::FT y = p1.y() - p2.y();
      typename Input_kernel::FT z = p1.z() - p2.z();
      return CGAL::sqrt(x*x + y*y + z*z);
    }
    
  };


  struct Get_cost
  {
    typedef int FT;
    static char mode;
    Get_topological_cost t_cost;
    Get_geometric_cost g_cost;
    FT operator()(Shell u, const Graph& G)const
    { 
      switch(Get_cost::mode)
	{ 
	case 't': return t_cost(u, G);
	case 'g': return g_cost(u, G);
	default : assert(false);
	}
    }

    FT operator()(Shell u, Shell v, const Graph& G1, const Graph& G2)const
    { 
      switch(Get_cost::mode)
	{ 
	case 't': return t_cost(u, v, G1, G2);
	case 'g': return g_cost(u, v, G1, G2);
	default : assert(false);
	}
    }
  };


  typedef SBL::CADS::T_Ordered_forest_edit_distance<Graph, Get_cost, Is_lower_shell> Ordered_forest_edit_distance;

  typedef typename Ordered_forest_edit_distance::FT                             FT;

  typedef typename Ordered_forest_edit_distance::Edit_unit_path                 Edit_unit_path;

  struct Serialized_edit_unit_path
  {
    static const Atom_shelling_forest* m_forest_A;
    static const Atom_shelling_forest* m_forest_B;
    Edit_unit_path m_path;
    inline Serialized_edit_unit_path(const Edit_unit_path& path)
      : m_path(path)
    {
    }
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
  };
  
};//end struct T_Space_filling_model_shelling_diagram_comparison_traits

template<class ParticleTraits>
char
T_Space_filling_model_shelling_diagram_comparison_traits<ParticleTraits>::Get_cost::mode = 't';
template<class ParticleTraits>
typename T_Space_filling_model_shelling_diagram_comparison_traits<ParticleTraits>::Input_kernel::FT
T_Space_filling_model_shelling_diagram_comparison_traits<ParticleTraits>::Is_product_edge::epsilon = 0.00001;
template<class ParticleTraits>
const typename T_Space_filling_model_shelling_diagram_comparison_traits<ParticleTraits>::Atom_shelling_forest*
T_Space_filling_model_shelling_diagram_comparison_traits<ParticleTraits>::Serialized_edit_unit_path::m_forest_A = NULL;
template<class ParticleTraits>
const typename T_Space_filling_model_shelling_diagram_comparison_traits<ParticleTraits>::Atom_shelling_forest*
T_Space_filling_model_shelling_diagram_comparison_traits<ParticleTraits>::Serialized_edit_unit_path::m_forest_B = NULL;

#endif
