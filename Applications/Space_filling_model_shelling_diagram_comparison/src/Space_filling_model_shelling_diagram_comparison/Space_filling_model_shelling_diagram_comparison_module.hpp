#ifndef _SPACE_FILLING_MODEL_SHELLING_DIAGRAM_COMPARISON_MODULE_HPP_
#define _SPACE_FILLING_MODEL_SHELLING_DIAGRAM_COMPARISON_MODULE_HPP_

/**
   \file Space_filling_model_shelling_diagram_comparison_module.hpp

   \brief Module for running the construction of the atom shelling trees of the binding patches of two partners forming a complex.

   \author Tom Dreyfus

*/


#define VERSION "0.1047-3.6-Ic-107"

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

namespace SBL
{

  namespace Modules
  {

    //List of classes
    template <class Traits> 
    class T_Space_filling_model_shelling_diagram_comparison_module;


    /**
       \addPackageComponent{Space_filling_model_shelling_diagram_comparison, T_Space_filling_model_shelling_diagram_comparison_module,
       Module for running the construction of the atom shelling trees of the binding patches of two input partners,

       } 
    */
    template <class Traits>
    class T_Space_filling_model_shelling_diagram_comparison_module : public SBL::Modules::Module_base
    {

    public:

      typedef SBL::Modules::T_Space_filling_model_shelling_diagram_comparison_module<Traits>      Self;

      typedef SBL::Modules::Module_base                                                           Base;

    private:

      typedef typename Traits::Atom_shelling_forest                                               Atom_shelling_forest;

      //! Representation of a shell of an atom shelling forest (see \refPackage{Cell_complex_shelling_diagram}).
      typedef typename Atom_shelling_forest::Shell                                                Shell;

      //! Iterator over the shells of an atom shelling forest (see \refPackage{Cell_complex_shelling_diagram}).
      typedef typename Atom_shelling_forest::Shells_iterator                                      Shells_iterator;

      //! Underlaying graph of the atom shelling forest (see \refPackage{Cell_complex_shelling_diagram}).
      typedef typename Atom_shelling_forest::Base::Graph                                          Graph;

      struct Get_topological_cost;

      typedef typename Traits::Particle_traits::Particle_base                                     Particle;

      //! 3D Geometric kernel used for representing the particles (see \refPackage{ParticleTraits}).
      typedef typename Traits::Particle_traits::Geometric_kernel                                  Input_kernel;

      //! Complete graph where vertices are particles, and edges are weighted by the distance between the incident particles.
      typedef boost::adjacency_list<boost::vecS, boost::vecS, boost::undirectedS, 
				    Particle, boost::property<boost::edge_weight_t, 
							      typename Input_kernel::FT> >        Distance_graph;

      //! Traits class defining types for a vertex product graph of two distance graphes (see \refPackage{Product_graph}).
      typedef SBL::CADS::T_Vertex_product_graph_traits<Distance_graph>                            Product_graph_traits;

      //! Vertex product graph of two distance graphes (see \refPackage{Product_graph}).
      typedef typename Product_graph_traits::Product_graph                                        Product_graph;

      struct Is_product_edge;

      //! Builder for a vertex product graph of two distance graphes, using predicates for inserting product vertices and product edges (see \refPackage{Product_graph}).
      typedef SBL::CADS::T_Vertex_product_graph_builder<Product_graph_traits,
							SBL::CADS::Is_product_vertex_default,
							Is_product_edge>                          Product_graph_builder;

      //! Solver of maximal clique over a vertex product graph (see \refPackage{Maximal_clique_finder}).
      typedef SBL::CADS::T_Maximal_clique_finder<Product_graph>                                   Maximal_clique_finder;

      struct Get_geometric_cost;

      struct Get_cost;

      struct Is_less_shell;

      //! Tree edit distance algorithm over the underlaying graphes of atom shelling forests (see \refPackage{Ordered_forest_edit_distance}).
      typedef SBL::CADS::T_Ordered_forest_edit_distance<Graph, Get_cost, Is_less_shell>           Ordered_forest_edit_distance;

      //! Number type of the cost of the tree edit distance (see \refPackage{Ordered_forest_edit_distance}).
      typedef typename Ordered_forest_edit_distance::FT                                           FT;

      //! Data structure representing a single step in the output edition of the tree edit distance (see \refPackage{Ordered_forest_edit_distance}).
      typedef typename Ordered_forest_edit_distance::Edit_unit_path                               Edit_unit_path;

      struct Serialized_edit_unit_path;
  
      //Attributes

    private:

      Atom_shelling_forest* m_source;

      Atom_shelling_forest* m_target;

      std::vector<Edit_unit_path> m_path;

      //Constructors

    public:

      inline T_Space_filling_model_shelling_diagram_comparison_module(void);

      inline T_Space_filling_model_shelling_diagram_comparison_module(const Self& other);

      //Accessors

    public:

      inline void set_source_atom_shelling_forest(Atom_shelling_forest& source);

      inline void set_target_atom_shelling_forest(Atom_shelling_forest& target);

      //Requirements

    public:

      inline void run(bool verbose, std::ostream& out);

      inline bool is_runnable(void)const;

      inline void statistics(std::ostream& out);

      inline Self* clone(void)const;

      inline bool check_options(std::string& message)const;

      inline void report(const std::string& prefix);

    };//end struct T_Space_filling_model_shelling_diagram_comparison_module

    //Implementation

    //! \brief Simple less comparator between the shells of an atom shelling forest (requirement of SBL::CADS::T_Ordered_forest_edit_distance)
    //! \details It simply compares the number of cells in the shells.
    template<class Traits>
    struct T_Space_filling_model_shelling_diagram_comparison_module<Traits>::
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

    };//end struct Is_less_shell

    //! Topological cost that just compares the number of cells in shells of two atom shelling forests (see section \ref sec-compatch-spec-topo-cmp of user manual).
    template<class Traits>
    struct T_Space_filling_model_shelling_diagram_comparison_module<Traits>::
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
    template<class Traits>
    struct T_Space_filling_model_shelling_diagram_comparison_module<Traits>::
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

    template<class Traits>
    typename T_Space_filling_model_shelling_diagram_comparison_module<Traits>::Input_kernel::FT
    T_Space_filling_model_shelling_diagram_comparison_module<Traits>::Is_product_edge::epsilon = 0.00001;

    //! Geometric cost that compares the distances between particles within a shell with another shell (see section \ref sec-compatch-spec-geom-cmp of user manual).
    template<class Traits>
    struct T_Space_filling_model_shelling_diagram_comparison_module<Traits>::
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

    //! Wrapper for the cost allowing to switch between topological and geometric cost (see section \ref sec-compatch-goals of user manual).
    template<class Traits>
    struct T_Space_filling_model_shelling_diagram_comparison_module<Traits>::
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

    template<class Traits>
    char T_Space_filling_model_shelling_diagram_comparison_module<Traits>::Get_cost::mode = 't';

    //! Serialized data structure for the Edit_unit_path.
    template<class Traits>
    struct T_Space_filling_model_shelling_diagram_comparison_module<Traits>::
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

    template<class Traits>
    const typename T_Space_filling_model_shelling_diagram_comparison_module<Traits>::Atom_shelling_forest*
    T_Space_filling_model_shelling_diagram_comparison_module<Traits>::Serialized_edit_unit_path::m_forest_A = NULL;

    template<class Traits>
    const typename T_Space_filling_model_shelling_diagram_comparison_module<Traits>::Atom_shelling_forest*
    T_Space_filling_model_shelling_diagram_comparison_module<Traits>::Serialized_edit_unit_path::m_forest_B = NULL;

    template<class Traits>
    T_Space_filling_model_shelling_diagram_comparison_module<Traits>::
    T_Space_filling_model_shelling_diagram_comparison_module(void)
      : Base("Atom Shelling Forests Comparison"),
	m_source(NULL),
	m_target(NULL)
    {
      Base::get_options()->add_options()
	("comparison-mode",boost::program_options::value<char>(&Get_cost::mode)->default_value('t'),"Mode for the cost calculation: t for topological (default) and g for geometric")
	("comparison-epsilon",boost::program_options::value<double>(&Is_product_edge::epsilon)->default_value(Get_geometric_cost::get_equal_distance_threshold()),"For geometric comparisons, error on the distance comparison");
    }

    template<class Traits>
    T_Space_filling_model_shelling_diagram_comparison_module<Traits>::
    T_Space_filling_model_shelling_diagram_comparison_module(const Self& other)
      : Base(),
	m_source(NULL),
	m_target(NULL)
    {
    }

    template<class Traits>
    void
    T_Space_filling_model_shelling_diagram_comparison_module<Traits>::
    set_source_atom_shelling_forest(Atom_shelling_forest& source)
    {
      this->m_source = &source;
    }

    template<class Traits>
    void
    T_Space_filling_model_shelling_diagram_comparison_module<Traits>::
    set_target_atom_shelling_forest(Atom_shelling_forest& target)
    {
      this->m_target = &target;
    }

    template<class Traits>
    void
    T_Space_filling_model_shelling_diagram_comparison_module<Traits>::
    run(bool verbose, std::ostream& out)
    {
      this->m_path.clear();

      Ordered_forest_edit_distance ofed;
      std::cout << boost::num_vertices(this->m_source->get_graph()) << std::endl;

      std::cout << "vertex index: " << this->m_source->get_graph()[*boost::vertices(this->m_source->get_graph()).first].get_vertex()->get_union_find_index() << std::endl;

      std::cout << boost::num_vertices(this->m_target->get_graph()) << std::endl;

      std::cout << "vertex index: " << this->m_target->get_graph()[*boost::vertices(this->m_target->get_graph()).first].get_vertex()->get_union_find_index() << std::endl;

      ofed(this->m_source->get_graph(), this->m_target->get_graph(),  std::back_inserter(this->m_path), 
	   Get_cost(),
	   Is_less_shell(this->m_source), Is_less_shell(this->m_target));
      
    }

    template<class Traits>
    bool
    T_Space_filling_model_shelling_diagram_comparison_module<Traits>::
    is_runnable(void)const
    {
      return this->m_source != NULL && this->m_target != NULL;
    }

    template<class Traits>
    void
    T_Space_filling_model_shelling_diagram_comparison_module<Traits>::
    statistics(std::ostream& out)
    {
      FT cost = 0;
      unsigned nb_morph = 0;
      unsigned nb_ins = 0;
      unsigned nb_del = 0;
      for(unsigned i = 0; i < this->m_path.size(); i++)
	{
	  cost += this->m_path[i].get<3>();
	  switch(this->m_path[i].get<0>())
	    {
	    case Ordered_forest_edit_distance::MORPHING  : nb_morph++; break;
	    case Ordered_forest_edit_distance::INSERTION : nb_ins++; break;
	    case Ordered_forest_edit_distance::DELETION : nb_del++; break;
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

    }

    template<class Traits>
    T_Space_filling_model_shelling_diagram_comparison_module<Traits>*
    T_Space_filling_model_shelling_diagram_comparison_module<Traits>::
    clone(void)const
    {
      return new Self(*this);
    }

    template<class Traits>
    bool
    T_Space_filling_model_shelling_diagram_comparison_module<Traits>::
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

    template<class Traits>
    void
    T_Space_filling_model_shelling_diagram_comparison_module<Traits>::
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
	if(this->m_path[i].get<0>() == Ordered_forest_edit_distance::MORPHING)
	  {
	    out << "U" << to_indices_A[this->m_path[i].get<1>()] << " -> "
		<< "V" << to_indices_B[this->m_path[i].get<2>()] 
		<< "[constraint=false, style=dashed, label=\""
		<< this->m_path[i].get<3>() << "\"]" << std::endl;
	  }
      
      out << "}" << std::endl;
      
      out.close();
    }


  }

}


#endif
