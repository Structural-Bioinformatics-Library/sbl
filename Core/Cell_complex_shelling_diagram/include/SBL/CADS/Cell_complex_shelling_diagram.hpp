#ifndef _SBL_CADS_CELL_COMPLEX_SHELLING_DIAGRAM_HPP_
#define _SBL_CADS_CELL_COMPLEX_SHELLING_DIAGRAM_HPP_

/**
   \file Cell_complex_shelling_diagram.hpp
   \brief Data structure representing the shelling order of a 2D cell complex.
   \author Tom Dreyfus
   \details
   <b>Namespace</b>: CADS\n

   <b>Dependency level</b>: 0\n
 
   <b>Dependency list</b> :

   \li SBL/CADS/Directed_acyclic_graph_with_layers.hpp
 
   <b>External Dependency list</b> : None
*/

#ifndef _BOOST_ITERATOR_TRANSFORM_ITERATOR_HPP_
#define _BOOST_ITERATOR_TRANSFORM_ITERATOR_HPP_
#include <boost/iterator/transform_iterator.hpp>
#endif

#ifndef BOOST_NO_HASH
#define BOOST_NO_HASH
#endif

#ifndef _BOOST_GRAPH_ADJACENCY_LIST_HPP_
#define _BOOST_GRAPH_ADJACENCY_LIST_HPP_
#include <boost/graph/adjacency_list.hpp>
#endif

#ifndef _BOOST_GRAPH_DIJKSTRA_SHORTEST_PATHS_HPP_
#define _BOOST_GRAPH_DIJKSTRA_SHORTEST_PATHS_HPP_
#include <boost/graph/dijkstra_shortest_paths.hpp>
#endif

#ifndef _SBL_CADS_DIRECTED_ACYCLIC_GRAPH_WITH_LAYERS_HPP_
#include <SBL/CADS/Directed_acyclic_graph_with_layers.hpp>
#endif

#ifndef _SBL_CADS_UNION_FIND_HPP_
#include <SBL/CADS/Union_find.hpp>
#endif

namespace SBL
{

  namespace CADS
  {

    //List of classes
    template <class Cell, class IsLowerCell>
    struct T_Shelling_diagram_vertex_property;
    template <class Cell, class IsLowerCell>
    class T_Cell_complex_shelling_diagram;


    /**
       \addPackageComponent{Cell_complex_shelling_diagram,
       \class T_Shelling_diagram_vertex_property
     
       \brief Info attached to a vertex of a T_Cell_complex_shelling_diagram.
       }
    */
    template <class Cell, class IsLowerCell>
    struct T_Shelling_diagram_vertex_property : public Directed_acyclic_graph_default_property
    {

      //Public Types

    public:

      typedef T_Shelling_diagram_vertex_property<Cell, IsLowerCell>  Self;

      struct Cell_for_union_find
      {
	IsLowerCell is_lower;
	Cell        cell;
	inline Cell_for_union_find(void): cell(){}
	inline Cell_for_union_find(Cell c): cell(c){}
	friend inline bool operator<(const Cell_for_union_find& c, const Cell_for_union_find& d)
	{return c.is_lower(c.cell, d.cell);}
      };

      typedef T_Union_find_contains_with_map<Cell_for_union_find>  Union_find;

      typedef typename Union_find::Vertex                          Union_find_vertex;

      struct Get_cell_from_union_find_vertex
      {
	typedef Cell result_type;
	inline result_type operator()(const Union_find_vertex* v)const
	{
	  return v->data().cell;
	}
      };

      typedef typename Union_find::Independent_set_iterator            Independent_set_iterator;

      typedef boost::transform_iterator<Get_cell_from_union_find_vertex, 
					Independent_set_iterator>      Cells_of_shell_iterator;

      friend T_Cell_complex_shelling_diagram<Cell, IsLowerCell>;


      //Attributes

    private:

      unsigned           m_order;

      const Union_find*  m_union_find;

      Union_find_vertex* m_vertex;

      bool               m_has_vertex;

      //Constructors

    public:

      inline T_Shelling_diagram_vertex_property(void);

      //Accessors

    public:

      inline bool has_vertex(void)const;

      inline Union_find_vertex* get_vertex(void)const;

      inline unsigned get_number_of_cells(void)const;

      inline Cells_of_shell_iterator cells_begin(void)const;

      inline Cells_of_shell_iterator cells_end(void)const;

      inline Cells_of_shell_iterator cells_begin(void);

      inline Cells_of_shell_iterator cells_end(void);

      inline std::string get_color(void)const;

      //Modifiers

    private:

      inline void set_shelling_order(unsigned order);

      inline void set_union_find(const Union_find& union_find);

      inline void set_vertex(void);

      inline void set_vertex(Union_find_vertex* vertex);

      //Output

    public:

      template <class OutputStream>
      friend inline OutputStream& operator<<(OutputStream& out, const Self& other)
      {
	if(other.has_vertex())
	  out << other.get_number_of_cells();
	else
	  out << "0";
	out << "\",shape=box,style=filled,fillcolor=\"" << other.get_color();
	return out;
      }

    };//end class T_Shelling_diagram_vertex_property


    /**
       \addPackageComponent{Cell_complex_shelling_diagram,
       \class T_Cell_complex_shelling_diagram
     
       \brief Diagram representing the shelling order of a cell complex.

       \details The CellComplex has some requirements for visiting the cells:

       \li given a cell\, visit the adjacent cells

       \li visit all the cells

       3 steps: 
     
       -- first\, defines the cell-complex
     
       -- second\, attributes the SO to each cell

       -- third\, construct the shelling diagram
     
       Idea: first\, find the borders of a patch\, i.e the 2-cells
       incident to a background cell
     
       second\, construct a boost graph such that: every border cells are
       glue on one node\, any other cell is represented by a node\, and
       two nodes are linked by an edge if the corresponding cells are
       adjacents.

       third\, run dijkstra from the border node: -- all cells in the
       border node have a SO of 0\, all other cells have a S0 equals to
       the distance to the border node.

       Now the SO is attributed\, we have to construt the SO diagram. To
       do so\, first run a union find algorithm for finding the connected
       components of cells with the same SO: for each pair of adjacent
       cells having the same SO\, union them.

       The SO diagram is initialized with a node for each c.c in union-find

       Do the following for each union-find c.c: 

       -- for each cell in a c.c.\, search for adjacent cells with the
       next SO: if there is no edge in the SO diagram\, ad an edge between
       the corresponding c.c.
     
     
       }
    */
    template <class Cell, class IsLowerCell = std::less<Cell> >
    class T_Cell_complex_shelling_diagram : 
      protected T_Directed_acyclic_graph_with_layers
    <T_Shelling_diagram_vertex_property<Cell, IsLowerCell> >
    {

      //Public Types

    public:

      typedef T_Cell_complex_shelling_diagram<Cell, IsLowerCell>             Self;

      typedef T_Shelling_diagram_vertex_property<Cell, IsLowerCell>     Shelling_diagram_vertex_property;

      typedef T_Directed_acyclic_graph_with_layers
      <Shelling_diagram_vertex_property>                                Base;

      typedef typename Base::Graph                                     Graph;

      typedef typename Base::Vertex                                   Shell;

      //Using dijkstra for computing shelling orders

    private:

      typedef boost::property<boost::vertex_index_t, int>             Vertex_properties;

      typedef boost::property
      <boost::edge_index_t, int, 
       boost::property<boost::edge_weight_t, int> >                   Edge_properties;

      typedef boost::adjacency_list<boost::vecS, 
				    boost::vecS, 
				    boost::undirectedS, 
				    Vertex_properties,
				    Edge_properties>                  Dual_graph;

      typedef boost::graph_traits<Dual_graph>::vertex_descriptor      Dual_vertex;

      typedef boost::graph_traits<Dual_graph>::edge_descriptor        Dual_edge;

      //Using Union-find for computing c.c of cells and incidence of c.c
      //in shelling order tree

    private:

      typedef typename Shelling_diagram_vertex_property::Union_find     Union_find;

      typedef typename Union_find::Vertex                             Union_find_vertex;

      typedef typename Union_find::Leaders_iterator                   Leaders_iterator;

      struct Is_lower_cell
      {
	inline bool operator()(const Union_find_vertex* u, const Union_find_vertex* v)const
	{
	  return u->data() < v->data();
	}
      };

      typedef std::map<Union_find_vertex*, unsigned, Is_lower_cell>   Union_find_to_shelling_order_map;


    public:

      typedef typename Base::Vertices_iterator                        Shells_iterator;

      typedef typename Base::Layer_iterator                           Shells_of_same_order_iterator;

      typedef typename Base::Children_iterator                        Next_shells_iterator;

      typedef typename Shelling_diagram_vertex_property::Cells_of_shell_iterator Cells_of_shell_iterator;


      typedef std::map<Union_find_vertex*, Shell, Is_lower_cell>       Union_find_to_shell_map;

    private:

      struct Is_smaller_shell
      {
	const Self* m_shelling_diagram;
	inline Is_smaller_shell(const Self* shelling_diagram) 
	  : m_shelling_diagram(shelling_diagram)
	{
	}
	inline bool operator()(Shell u, Shell v)const
	{
	  return
	    this->m_shelling_diagram->get_number_of_cells_in_shell(u) < 
	      this->m_shelling_diagram->get_number_of_cells_in_shell(v);
	}
      };

    

      //Attributes

    private:

      Union_find              m_union_find;

      Union_find_to_shell_map m_uf_to_shell_map;

      //Constructor

    public:

      inline T_Cell_complex_shelling_diagram(void);

      //Building

    private:

      template <class CellComplexTraits>
      inline bool is_at_boundary(typename CellComplexTraits::Cell_complex& complex, 
				 const CellComplexTraits& traits, Cell cell)const;

      //Set the shelling order associated to each vertex in the uf data
      //structure. Return true iff there is a boundary.
      template <class CellComplexTraits>
      inline bool build_shelling_orders(typename CellComplexTraits::Cell_complex& complex, 
					const CellComplexTraits& traits,
					Union_find_to_shelling_order_map& uf_to_shelling_order,
					bool no_boundary_shell);

      template <class CellComplexTraits, class OutputIterator>
      inline OutputIterator group_cells_and_find_connectivity(typename CellComplexTraits::Cell_complex& complex, 
							      const CellComplexTraits& traits,
							      Union_find_to_shelling_order_map& uf_to_shelling_order, 
							      OutputIterator out);


      //Editing

    public:

      inline void clear(void);

      //no_boundary_shell: allows to group each patch with no boundary into a shell
      //! Build this shelling diagram from the input cell-complex.
      template <class CellComplexTraits>
      inline void build(typename CellComplexTraits::Cell_complex& complex, bool no_boundary_shell = false, 
			const CellComplexTraits& traits = CellComplexTraits());

      template <class CellComplexShellingDiagram>
      inline void copy(const CellComplexShellingDiagram& other);

      template <class CellComplexShellingDiagram>
      inline void copy(const CellComplexShellingDiagram& other, 
		       typename CellComplexShellingDiagram::Shell s);

      inline void add_cell_to_shell(Cell cell, Shell& v);

      //remove a shell iff it is empty and it has no next shell.
      inline bool remove_last_empty_shell(Shell v);

      //remove all empty shells having no next shell. Note that if
      //there are successive empty shells, all of them are removed 
      inline void remove_empty_shells(void);
    

      //reorder by increasing size of cells all next shells of a given
      //shell.
      inline void reorder_next_shells(Shell v);
    
      //Specific Accessors

    public:

      inline const Graph& get_graph(void)const;

      inline bool is_over_shell_of(Shell s, Shell t)const;

      inline unsigned get_maximal_shelling_order(void)const;

      inline unsigned get_number_of_shelling_trees(void)const;

      inline unsigned get_number_of_shells(void)const;

      inline unsigned get_number_of_shells_of_same_order(unsigned i)const;

      inline unsigned get_shelling_order_of_shell(Shell v)const;

      inline unsigned get_number_of_cells_in_shell(Shell v)const;

      inline unsigned get_number_of_cells_under_shell(Shell v)const;

      inline unsigned get_number_of_cells_of_shelling_order(unsigned i)const;

      inline unsigned get_number_of_cells(void)const;

      inline std::pair<Shell, bool> get_shell_of_cell(Cell cell)const;

      inline unsigned get_shelling_order_of_cell(Cell cell)const;

      inline Shells_iterator shells_begin(void)const;

      inline Shells_iterator shells_end(void)const;

      inline Shells_of_same_order_iterator shells_of_same_order_begin(unsigned i)const;

      inline Shells_of_same_order_iterator shells_of_same_order_end(unsigned i)const;

      inline Next_shells_iterator next_shells_begin(Shell v)const;

      inline Next_shells_iterator next_shells_end(Shell v)const;

      inline Cells_of_shell_iterator cells_begin(Shell v)const;

      inline Cells_of_shell_iterator cells_end(Shell v)const;

      inline Cells_of_shell_iterator cells_begin(Shell v);

      inline Cells_of_shell_iterator cells_end(Shell v);

      inline std::string get_color_of_shell(Shell s)const;

      template <class OutputStream> inline void print(OutputStream& out)const;

      // Serialization

    public:
      
      friend class access;
      
      //! \brief Serialize in an archive this data structure.
      template<class Archive> inline void save(Archive& ar, const unsigned BOOST_PFTO int version)const;
      
      //! \brief Load an archive in this data structure.
      template<class Archive> inline void load(Archive& ar, const unsigned BOOST_PFTO int version);
            
      //! \brief Allow to save a data structure without requirement for loading it.
      BOOST_SERIALIZATION_SPLIT_MEMBER();

    };//end class T_Cell_complex_shelling_diagram

    //Implementation

    template <class Cell, class IsLowerCell>
    T_Shelling_diagram_vertex_property<Cell, IsLowerCell>::
    T_Shelling_diagram_vertex_property(void)
      : m_vertex(NULL),
	m_has_vertex(false),
	m_union_find(NULL)
    {
    }

    template <class Cell, class IsLowerCell>
    bool 
    T_Shelling_diagram_vertex_property<Cell, IsLowerCell>::
    has_vertex(void)const
    {
      return this->m_has_vertex;
    }

    template <class Cell, class IsLowerCell>
    typename T_Shelling_diagram_vertex_property<Cell, IsLowerCell>::Union_find_vertex*
    T_Shelling_diagram_vertex_property<Cell, IsLowerCell>::
    get_vertex(void)const
    {
      assert(this->has_vertex());
      assert(this->m_union_find != NULL);
      assert(this->m_union_find->const_find_set(this->m_vertex) == this->m_vertex);
      return this->m_vertex;
    }

    template <class Cell, class IsLowerCell>
    unsigned
    T_Shelling_diagram_vertex_property<Cell, IsLowerCell>::
    get_number_of_cells(void)const
    {
      assert(this->has_vertex());
      assert(this->m_union_find->const_find_set(this->m_vertex) == this->m_vertex);
      return this->m_union_find->get_size_of_independent_set(this->m_vertex);
    }

    template <class Cell, class IsLowerCell>
    typename T_Shelling_diagram_vertex_property<Cell, IsLowerCell>::Cells_of_shell_iterator
    T_Shelling_diagram_vertex_property<Cell, IsLowerCell>::
    cells_begin(void)const
    {
      if(this->has_vertex())
	return Cells_of_shell_iterator
	  (this->m_union_find->independent_set_begin(this->get_vertex()),
	   Get_cell_from_union_find_vertex());
      else
	return Cells_of_shell_iterator(Independent_set_iterator(), Get_cell_from_union_find_vertex());
    }

    template <class Cell, class IsLowerCell>
    typename T_Shelling_diagram_vertex_property<Cell, IsLowerCell>::Cells_of_shell_iterator
    T_Shelling_diagram_vertex_property<Cell, IsLowerCell>::
    cells_end(void)const
    {
      if(this->has_vertex())
	return Cells_of_shell_iterator
	  (this->m_union_find->independent_set_end(this->get_vertex()),
	   Get_cell_from_union_find_vertex());
      else
	return Cells_of_shell_iterator(Independent_set_iterator(), Get_cell_from_union_find_vertex());
    }

    template <class Cell, class IsLowerCell>
    typename T_Shelling_diagram_vertex_property<Cell, IsLowerCell>::Cells_of_shell_iterator
    T_Shelling_diagram_vertex_property<Cell, IsLowerCell>::
    cells_begin(void)
    {
      if(this->has_vertex())
	return Cells_of_shell_iterator
	  (this->m_union_find->independent_set_begin(this->get_vertex()),
	   Get_cell_from_union_find_vertex());
      else
	return Cells_of_shell_iterator(Independent_set_iterator(), Get_cell_from_union_find_vertex());
    }

    template <class Cell, class IsLowerCell>
    typename T_Shelling_diagram_vertex_property<Cell, IsLowerCell>::Cells_of_shell_iterator
    T_Shelling_diagram_vertex_property<Cell, IsLowerCell>::
    cells_end(void)
    {
      if(this->has_vertex())
	return Cells_of_shell_iterator
	  (this->m_union_find->independent_set_end(this->get_vertex()),
	   Get_cell_from_union_find_vertex());
      else
	return Cells_of_shell_iterator(Independent_set_iterator(), Get_cell_from_union_find_vertex());
    }

    template <class Cell, class IsLowerCell>
    std::string
    T_Shelling_diagram_vertex_property<Cell, IsLowerCell>::
    get_color(void)const
    {
      assert(this->m_order > 0);
      switch((this->m_order - 1) % 10)
	{
	case 0  : return "purple";break;
	case 1  : return "blue";break;
	case 2  : return "cyan";break;
	case 3  : return "green";break;
	case 4  : return "tan";break;
	case 5  : return "yellow";break;
	case 6  : return "orange";break;
	case 7  : return "red";break;
	case 8  : return "pink";break;
	case 9  : return "gray";break;
	}
      assert(false);
    }
    

    template <class Cell, class IsLowerCell>
    void
    T_Shelling_diagram_vertex_property<Cell, IsLowerCell>::
    set_vertex(void)
    {
      this->m_vertex = NULL;
      this->m_has_vertex = false;
    }

    template <class Cell, class IsLowerCell>
    void
    T_Shelling_diagram_vertex_property<Cell, IsLowerCell>::
    set_vertex(Union_find_vertex* vertex)
    {
      assert(vertex != NULL);
      this->m_has_vertex = true;
      this->m_vertex = vertex;
    }

    template <class Cell, class IsLowerCell>
    void
    T_Shelling_diagram_vertex_property<Cell, IsLowerCell>::
    set_shelling_order(unsigned order)
    {
      this->m_order = order;
    }

    template <class Cell, class IsLowerCell>
    void
    T_Shelling_diagram_vertex_property<Cell, IsLowerCell>::
    set_union_find(const Union_find& union_find)
    {
      this->m_union_find = &union_find;
    }

    template <class Cell, class IsLowerCell>
    T_Cell_complex_shelling_diagram<Cell, IsLowerCell>::
    T_Cell_complex_shelling_diagram(void)
      : Base(Base::MINIMAL_ROOT_ORIENTATION)
    {
    }

    template <class Cell, class IsLowerCell>
    template <class CellComplexTraits>
    bool
    T_Cell_complex_shelling_diagram<Cell, IsLowerCell>::
    is_at_boundary(typename CellComplexTraits::Cell_complex& complex, 
		   const CellComplexTraits& traits, Cell cell)const
    {
      return traits.is_at_boundary(complex, cell);
    }

    template <class Cell, class IsLowerCell>
    template <class CellComplexTraits>
    bool
    T_Cell_complex_shelling_diagram<Cell, IsLowerCell>::
    build_shelling_orders(typename CellComplexTraits::Cell_complex& complex, const CellComplexTraits& traits,
			  Union_find_to_shelling_order_map& uf_to_shelling_order,
			  bool no_boundary_shell)
    {
      //Construct the graph for computing the shelling order of each cell
      std::vector<Dual_vertex> union_find_to_G_vertex;
      std::map<Cell, unsigned, IsLowerCell> cell_to_index;
      Dual_graph G;

      //-- add vertices to G
      Dual_vertex border = boost::add_vertex(G);
      bool has_border = false;
      for(unsigned i = 0; i < this->m_union_find.get_number_of_vertices(); i++)
	if(this->is_at_boundary(complex, traits, this->m_union_find[i]->data().cell))
	  {
	    union_find_to_G_vertex.push_back(border);
	    cell_to_index.insert(std::make_pair(this->m_union_find[i]->data().cell, i));
	    has_border = true;
	  }
	else
	  {
	    Dual_vertex u = boost::add_vertex(G);
	    union_find_to_G_vertex.push_back(u);
	    cell_to_index.insert(std::make_pair(this->m_union_find[i]->data().cell, i));
	  }

      if(!has_border && no_boundary_shell)
	{
	  for(unsigned i = 0; i < this->m_union_find.get_number_of_vertices(); i++)
	    uf_to_shelling_order[this->m_union_find[i] ] = 1;
	  return true;
	}
      else if(!has_border && !no_boundary_shell)
	return false;

      //-- link vertices of G
      for(typename CellComplexTraits::Cell_boundaries_iterator 
	    it = traits.cell_boundaries_begin(complex);
	  it != traits.cell_boundaries_end(complex); it++)
	{
	  assert(cell_to_index.find((*it).first) != cell_to_index.end());
	  assert(cell_to_index.find((*it).second) != cell_to_index.end());
	  Dual_vertex u = union_find_to_G_vertex[cell_to_index[(*it).first] ];
	  Dual_vertex v = union_find_to_G_vertex[cell_to_index[(*it).second] ];
	  if(!boost::edge(u, v, G).second)
	    {
	      Dual_edge e = boost::add_edge(u, v, G).first;
	      boost::get(boost::edge_weight, G)[e] = 1;
	    }
	}


      //-- run dijkstra for computing the shelling orders
      std::vector<int> p;
      p.reserve(boost::num_vertices(G)); 
      p.resize(boost::num_vertices(G));
      std::vector<int> d;
      d.reserve(boost::num_vertices(G)); 
      d.resize(boost::num_vertices(G));
      boost::dijkstra_shortest_paths(G, border, 
				     boost::predecessor_map(boost::make_iterator_property_map(p.begin(), boost::get(boost::vertex_index, G))).
				     distance_map(boost::make_iterator_property_map(d.begin(), boost::get(boost::vertex_index, G))));

      //--set shelling order in Union-Find
      for(unsigned i = 0; i < this->m_union_find.get_number_of_vertices(); i++)
	if(union_find_to_G_vertex[i] == border ||
	   p[union_find_to_G_vertex[i] ] != union_find_to_G_vertex[i])
	  uf_to_shelling_order[this->m_union_find[i] ] = d[union_find_to_G_vertex[i] ] + 1;
      //G is not necessarily connected, but in such a case, there is
      //no associated shell to the not connected part (sicne there
      //is no border)
	else if(no_boundary_shell)
	  uf_to_shelling_order[this->m_union_find[i] ] = 1;
	else
	  uf_to_shelling_order[this->m_union_find[i] ] = 0;
	  

      std::set<unsigned> indices;
      std::set<Cell, IsLowerCell> cells;
      for(typename CellComplexTraits::Cell_boundaries_iterator
	    it = traits.cell_boundaries_begin(complex);
	  it != traits.cell_boundaries_end(complex); it++)
	{
	  Dual_vertex u = union_find_to_G_vertex[cell_to_index[(*it).first] ];
	  Dual_vertex v = union_find_to_G_vertex[cell_to_index[(*it).second] ];
	  if(u == border && v != border)
	    {
	      cells.insert((*it).second);
	      indices.insert(cell_to_index[(*it).second]);
	    }
	  if(u != border && v == border)
	    {
	      cells.insert((*it).first);
	      indices.insert(cell_to_index[(*it).first]);
	    }
	}

      return true;
    }

    template <class Cell, class IsLowerCell>
    template <class CellComplexTraits, class OutputIterator>
    OutputIterator
    T_Cell_complex_shelling_diagram<Cell, IsLowerCell>::
    group_cells_and_find_connectivity(typename CellComplexTraits::Cell_complex& complex, 
				      const CellComplexTraits& traits,
				      Union_find_to_shelling_order_map& uf_to_shelling_order,
				      OutputIterator out)
    {
      //Union-Find algorithm for grouping the C.C of adjacent cells
      //having the same shelling order. If the shelling orders are
      //consecutives, store the link as an edge.
      for(typename CellComplexTraits::Cell_boundaries_iterator
	    it =  traits.cell_boundaries_begin(complex);
	  it != traits.cell_boundaries_end(complex); it++)
	{
	  Union_find_vertex* u = this->m_union_find.find_vertex((*it).first);
	  assert(u != NULL);
	  Union_find_vertex* v = this->m_union_find.find_vertex((*it).second);
	  assert(v != NULL);
	  if(u == NULL or v == NULL)
	    std::cerr << "Null Pointer exception !!!" << std::endl;
	  unsigned so_u = uf_to_shelling_order[u];
	  unsigned so_v = uf_to_shelling_order[v];
	  if(so_u == so_v)
	    this->m_union_find.union_sets(u, v);
	  else if(so_u == so_v + 1)
	    {
	      *out = std::make_pair(u, v);
	      out++;
	    }
	  else if(so_u + 1 == so_v)
	    {
	      *out = std::make_pair(v, u);
	      out++;
	    }
	}

      return out;
    }

    template <class Cell, class IsLowerCell>
    template <class CellComplexTraits>
    void
    T_Cell_complex_shelling_diagram<Cell, IsLowerCell>::
    build(typename CellComplexTraits::Cell_complex& complex, bool no_boundary_shell, const CellComplexTraits& traits)
    {
      this->clear();

      Union_find_to_shelling_order_map uf_to_shelling_order;
      for(typename CellComplexTraits::Cells_iterator it = traits.cells_begin(complex); 
	  it != traits.cells_end(complex); it++)
	this->m_union_find.make_set(*it);

      if(this->m_union_find.get_number_of_vertices() == 0)
	return;

      bool b = this->build_shelling_orders(complex, traits, uf_to_shelling_order, no_boundary_shell);
      //there is no shell
      if(!b)
	return;
    
      std::vector<std::pair<Union_find_vertex*, Union_find_vertex*> > shelling_edges;
      this->group_cells_and_find_connectivity(complex, traits, uf_to_shelling_order, std::back_inserter(shelling_edges));
    
      //Sort the C.C. by increasing size of cells
      std::multimap<unsigned, Union_find_vertex*> size_to_leader;
      for(Leaders_iterator it = this->m_union_find.leaders_begin(); it != this->m_union_find.leaders_end(); it++)
	size_to_leader.insert(std::make_pair(this->m_union_find.get_size_of_independent_set(*it), *it));

      //Introduce these C.C as nodes of the shelling order graph
      for(typename std::multimap<unsigned, Union_find_vertex*>::iterator 
	    it = size_to_leader.begin(); it != size_to_leader.end(); it++)
	{
	  assert(uf_to_shelling_order.find((*it).second) != uf_to_shelling_order.end());
	  unsigned shelling_order = uf_to_shelling_order[(*it).second];
	  if(shelling_order == 0)
	    continue;
	  if(Base::get_number_of_layers() < shelling_order)
	    Base::increment_maximal_height(shelling_order - Base::get_number_of_layers());
	  Shell u = Base::add_vertex(shelling_order-1);
	  (*this)[u].set_union_find(this->m_union_find);
	  (*this)[u].set_vertex((*it).second);
	  (*this)[u].set_shelling_order(shelling_order);

	  assert(this->m_uf_to_shell_map.find((*it).second) == this->m_uf_to_shell_map.end());
	  this->m_uf_to_shell_map.insert(std::make_pair((*it).second, u));
	}
    
      for(unsigned i = 0; i < shelling_edges.size(); i++)
	{
	  typename Union_find_to_shell_map::const_iterator 
	    find_first = this->m_uf_to_shell_map.find(this->m_union_find.find_set(shelling_edges[i].first));
	  typename Union_find_to_shell_map::const_iterator 
	    find_second = this->m_uf_to_shell_map.find(this->m_union_find.find_set(shelling_edges[i].second));
	  assert((find_first != this->m_uf_to_shell_map.end()) ==
		 (find_second != this->m_uf_to_shell_map.end()));
	  if(find_first == this->m_uf_to_shell_map.end())
	    continue;
	  if(!Base::is_parent(find_second->second, find_first->second))
	    Base::add_edge(find_second->second, find_first->second);
	}
    
    }

    template <class Cell, class IsLowerCell>
    void
    T_Cell_complex_shelling_diagram<Cell, IsLowerCell>::
    clear(void)
    {
      Base::clear();
      this->m_union_find.clear();
      this->m_uf_to_shell_map.clear();
    }

    template <class Cell, class IsLowerCell>
    void
    T_Cell_complex_shelling_diagram<Cell, IsLowerCell>::
    add_cell_to_shell(Cell cell, Shell& s)
    {
      //add the cell to the shell
      Union_find_vertex* v = this->m_union_find.make_set(cell);
      if(!(*this)[s].has_vertex())
	{
	  (*this)[s].set_vertex(v);
	  this->m_uf_to_shell_map.insert(std::make_pair((*this)[s].get_vertex(), s)); 
	}
      else
	{
	  Union_find_vertex* u = this->m_union_find.find_set((*this)[s].get_vertex());
	  assert(this->m_uf_to_shell_map.find(u) != this->m_uf_to_shell_map.end());
	  this->m_union_find.union_sets(v, u);

	  if(this->m_union_find.find_set(v) != u)
	    {
	      this->m_uf_to_shell_map.erase(u); 
	      this->m_uf_to_shell_map.insert(std::make_pair(this->m_union_find.find_set(v), s)); 
	      (*this)[s].set_vertex(this->m_union_find.find_set(v));
	    }
	}

    }

    template <class Cell, class IsLowerCell>
    bool
    T_Cell_complex_shelling_diagram<Cell, IsLowerCell>::
    remove_last_empty_shell(Shell v)
    {
      if(this->get_number_of_cells_in_shell(v) > 0)
	return false;
      if(this->next_shells_begin(v) != this->next_shells_end(v))
	return false;

      Base::clear_vertex(v);
      Base::remove_vertex(v);

      return true;
    }

    template <class Cell, class IsLowerCell>
    void
    T_Cell_complex_shelling_diagram<Cell, IsLowerCell>::
    remove_empty_shells(void)
    {
      Shells_iterator it = this->shells_begin();
      Shells_iterator next;
      for(next = it; it != this->shells_end(); it = next) 
	{
	  ++next;
	  this->remove_last_empty_shell(*it);
	}
    }

    template <class Cell, class IsLowerCell>
    void
    T_Cell_complex_shelling_diagram<Cell, IsLowerCell>::
    reorder_next_shells(Shell v)
    {
      std::multiset<Shell, Is_smaller_shell> shells(this->next_shells_begin(v),
						    this->next_shells_end(v), Is_smaller_shell(this));
      for(typename std::multiset<Shell, Is_smaller_shell>::iterator
	    it = shells.begin(); it != shells.end(); it++)
	Base::remove_edge(v, *it);
      for(typename std::multiset<Shell, Is_smaller_shell>::iterator
	    it = shells.begin(); it != shells.end(); it++)
	Base::add_edge(v, *it);
    }

    template <class Cell, class IsLowerCell>
    template <class CellComplexShellingDiagram>
    void
    T_Cell_complex_shelling_diagram<Cell, IsLowerCell>::
    copy(const CellComplexShellingDiagram& other)
    {
      this->clear();
      Base::increment_maximal_height(other.get_maximal_shelling_order());

      std::map<typename CellComplexShellingDiagram::Shell, Shell> shells_map;
      for(typename CellComplexShellingDiagram::Shells_iterator it = other.shells_begin(); it != other.shells_end(); it++)
	{
	  Shell s = Base::add_vertex(other.get_shelling_order_of_shell(*it) - 1);
	  shells_map.insert(std::make_pair(*it, s));
	  (*this)[s].set_union_find(this->m_union_find);
	  (*this)[s].set_shelling_order(other.get_shelling_order_of_shell(*it));
	}


      for(typename CellComplexShellingDiagram::Shells_iterator it = other.shells_begin(); it != other.shells_end(); it++)
	for(typename CellComplexShellingDiagram::Next_shells_iterator 
	      jt = other.next_shells_begin(*it); jt != other.next_shells_end(*it); jt++)
	  Base::add_edge(shells_map[*it], shells_map[*jt]); 

    }

    template <class Cell, class IsLowerCell>
    template <class CellComplexShellingDiagram>
    void
    T_Cell_complex_shelling_diagram<Cell, IsLowerCell>::
    copy(const CellComplexShellingDiagram& other, typename CellComplexShellingDiagram::Shell s)
    {
      this->clear();
      Base::increment_maximal_height(other.get_maximal_shelling_order());

      std::list<typename CellComplexShellingDiagram::Shell> shells;
      for(typename CellComplexShellingDiagram::Shells_iterator it = other.shells_begin(); it != other.shells_end(); it++)
	if(other.is_over_shell_of(s, *it))
	  shells.push_back(*it);

      std::map<typename CellComplexShellingDiagram::Shell, Shell> shells_map;
      for(typename std::list<typename CellComplexShellingDiagram::Shell>::const_iterator 
	    it = shells.begin(); it != shells.end(); it++)
	{
	  Shell t = Base::add_vertex(other.get_shelling_order_of_shell(*it) - 1);
	  shells_map.insert(std::make_pair(*it, t));
	  (*this)[t].set_union_find(this->m_union_find);
	  (*this)[t].set_shelling_order(other.get_shelling_order_of_shell(*it));
	}


      for(typename std::list<typename CellComplexShellingDiagram::Shell>::const_iterator 
	    it = shells.begin(); it != shells.end(); it++)
	for(typename CellComplexShellingDiagram::Next_shells_iterator 
	      jt = other.next_shells_begin(*it); jt != other.next_shells_end(*it); jt++)
	  {
	    assert(shells_map.find(*it) != shells_map.end());
	    assert(shells_map.find(*jt) != shells_map.end());
	    Base::add_edge(shells_map[*it], shells_map[*jt]); 
	  } 

    }

    template <class Cell, class IsLowerCell>
    const typename T_Cell_complex_shelling_diagram<Cell, IsLowerCell>::Graph&
    T_Cell_complex_shelling_diagram<Cell, IsLowerCell>::
    get_graph(void)const
    {
      return Base::get_graph();
    }

    template <class Cell, class IsLowerCell>
    bool
    T_Cell_complex_shelling_diagram<Cell, IsLowerCell>::
    is_over_shell_of(Shell s, Shell t)const
    {
      return s == t || Base::is_ancestor(s, t);
    }

    template <class Cell, class IsLowerCell>
    unsigned
    T_Cell_complex_shelling_diagram<Cell, IsLowerCell>::
    get_maximal_shelling_order(void)const
    {
      return Base::get_number_of_layers();
    }

    template <class Cell, class IsLowerCell>
    unsigned
    T_Cell_complex_shelling_diagram<Cell, IsLowerCell>::
    get_number_of_shelling_trees(void)const
    {
      return this->get_number_of_shells_of_same_order(1);
    }

    template <class Cell, class IsLowerCell>
    unsigned
    T_Cell_complex_shelling_diagram<Cell, IsLowerCell>::
    get_number_of_shells(void)const
    {
      return Base::get_number_of_vertices();
    }

    template <class Cell, class IsLowerCell>
    unsigned
    T_Cell_complex_shelling_diagram<Cell, IsLowerCell>::
    get_number_of_shells_of_same_order(unsigned i)const
    {
      assert(i > 0);
      return Base::get_number_of_vertices(i - 1);
    }

    template <class Cell, class IsLowerCell>
    unsigned
    T_Cell_complex_shelling_diagram<Cell, IsLowerCell>::
    get_shelling_order_of_shell(Shell v)const
    {
      return Base::get_height(v) + 1;
    }

    template <class Cell, class IsLowerCell>
    unsigned
    T_Cell_complex_shelling_diagram<Cell, IsLowerCell>::
    get_number_of_cells_in_shell(Shell v)const
    {
      if((*this)[v].has_vertex())
	return this->m_union_find.get_size_of_independent_set((*this)[v].get_vertex());
      else
	return 0;
    }

    template <class Cell, class IsLowerCell>
    unsigned
    T_Cell_complex_shelling_diagram<Cell, IsLowerCell>::
    get_number_of_cells_under_shell(Shell v)const
    {
      std::set<Shell> shells;
      shells.insert(v);
      std::stack<Shell> remaining_shells;
      remaining_shells.push(v);
      while(!remaining_shells.empty())
	{
	  Shell s = remaining_shells.top();
	  remaining_shells.pop();
	  for(Next_shells_iterator it = this->next_shells_begin(s); it != this->next_shells_end(s); it++)
	    if(shells.find(*it) == shells.end())
	      {
		shells.insert(*it);
		remaining_shells.push(*it);
	      }
	}

      unsigned n = 0;
      for(typename std::set<Shell>::const_iterator it = shells.begin(); it != shells.end(); it++)
	n += this->get_number_of_cells_in_shell(*it);
      return n;
    }

    template <class Cell, class IsLowerCell>
    unsigned
    T_Cell_complex_shelling_diagram<Cell, IsLowerCell>::
    get_number_of_cells_of_shelling_order(unsigned i)const
    {
      if(i == 0)
	return 0;
      unsigned n = 0;
      for(typename Base::Layer_iterator it = Base::layer_begin(i - 1); it != Base::layer_end(i - 1); it++)
	n += this->get_number_of_cells_in_shell(*it);
      return n;
    }

    template <class Cell, class IsLowerCell>
    unsigned
    T_Cell_complex_shelling_diagram<Cell, IsLowerCell>::
    get_number_of_cells(void)const
    {
      unsigned n = 0;
      for(unsigned i = 1; i <= this->get_maximal_shelling_order(); i++ )
	n += this->get_number_of_cells_of_shelling_order(i);
      return n;
    }

    template <class Cell, class IsLowerCell>
    std::pair<typename T_Cell_complex_shelling_diagram<Cell, IsLowerCell>::Shell, bool>
    T_Cell_complex_shelling_diagram<Cell, IsLowerCell>::
    get_shell_of_cell(Cell cell)const
    {
      Union_find_vertex* v = this->m_union_find.find_vertex(cell);
      if(v == NULL)
	return std::make_pair(Shell(), false);
      else
	return std::make_pair(this->m_uf_to_shell_map.find(this->m_union_find.const_find_set(v))->second, true);
    }

    template <class Cell, class IsLowerCell>
    unsigned
    T_Cell_complex_shelling_diagram<Cell, IsLowerCell>::
    get_shelling_order_of_cell(Cell cell)const
    {
      std::pair<Shell, bool> p = this->get_shell_of_cell(cell);
      if(p.second)
	return this->get_shelling_order_of_shell(p.first);
      else
	return 0;
    }

    template <class Cell, class IsLowerCell>
    typename T_Cell_complex_shelling_diagram<Cell, IsLowerCell>::Shells_iterator
    T_Cell_complex_shelling_diagram<Cell, IsLowerCell>::
    shells_begin(void)const
    {
      return Base::vertices_begin();
    }

    template <class Cell, class IsLowerCell>
    typename T_Cell_complex_shelling_diagram<Cell, IsLowerCell>::Shells_iterator
    T_Cell_complex_shelling_diagram<Cell, IsLowerCell>::
    shells_end(void)const
    {
      return Base::vertices_end();
    }

    template <class Cell, class IsLowerCell>
    typename T_Cell_complex_shelling_diagram<Cell, IsLowerCell>::Shells_of_same_order_iterator
    T_Cell_complex_shelling_diagram<Cell, IsLowerCell>::
    shells_of_same_order_begin(unsigned i)const
    {
      assert(i > 0);
      return Base::layer_begin(i - 1);
    }

    template <class Cell, class IsLowerCell>
    typename T_Cell_complex_shelling_diagram<Cell, IsLowerCell>::Shells_of_same_order_iterator
    T_Cell_complex_shelling_diagram<Cell, IsLowerCell>::
    shells_of_same_order_end(unsigned i)const
    {
      assert(i > 0);
      return Base::layer_end(i - 1);
    }

    template <class Cell, class IsLowerCell>
    typename T_Cell_complex_shelling_diagram<Cell, IsLowerCell>::Next_shells_iterator
    T_Cell_complex_shelling_diagram<Cell, IsLowerCell>::
    next_shells_begin(Shell v)const
    {
      return Base::children_begin(v);
    }

    template <class Cell, class IsLowerCell>
    typename T_Cell_complex_shelling_diagram<Cell, IsLowerCell>::Next_shells_iterator
    T_Cell_complex_shelling_diagram<Cell, IsLowerCell>::
    next_shells_end(Shell v)const
    {
      return Base::children_end(v);
    }
  
    template <class Cell, class CellHandle>
    typename T_Cell_complex_shelling_diagram<Cell, CellHandle>::Cells_of_shell_iterator
    T_Cell_complex_shelling_diagram<Cell, CellHandle>::
    cells_begin(Shell v)const
    {
      return (*this)[v].cells_begin();
    }

    template <class Cell, class CellHandle>
    typename T_Cell_complex_shelling_diagram<Cell, CellHandle>::Cells_of_shell_iterator
    T_Cell_complex_shelling_diagram<Cell, CellHandle>::
    cells_end(Shell v)const
    {
      return (*this)[v].cells_end();
    }
  
    template <class Cell, class IsLowerCell>
    typename T_Cell_complex_shelling_diagram<Cell, IsLowerCell>::Cells_of_shell_iterator
    T_Cell_complex_shelling_diagram<Cell, IsLowerCell>::
    cells_begin(Shell v)
    {
      return (*this)[v].cells_begin();
    }

    template <class Cell, class IsLowerCell>
    typename T_Cell_complex_shelling_diagram<Cell, IsLowerCell>::Cells_of_shell_iterator
    T_Cell_complex_shelling_diagram<Cell, IsLowerCell>::
    cells_end(Shell v)
    {
      return (*this)[v].cells_end();
    }
  
    template <class Cell, class IsLowerCell>
    std::string 
    T_Cell_complex_shelling_diagram<Cell, IsLowerCell>::
    get_color_of_shell(Shell s)const
    {
      return (*this)[s].get_color();
    }
  
    template <class Cell, class IsLowerCell>
    template <class OutputStream>
    void 
    T_Cell_complex_shelling_diagram<Cell, IsLowerCell>::
    print(OutputStream& out)const
    {
      Base::print_in_dot_format(out, false);
    }

    template <class Cell, class IsLowerCell>
    template<class Archive>
    void
    T_Cell_complex_shelling_diagram<Cell, IsLowerCell>::
    save(Archive& ar, const unsigned BOOST_PFTO int version)const
    {
      ar << boost::serialization::make_nvp("shelling_diagram", *(const Base*)(this));
      for(Shells_iterator it = this->shells_begin(); it != this->shells_end(); it++)
	{
	  unsigned order = this->get_shelling_order_of_shell(*it);
	  std::list<Cell> cells;
	  for(Cells_of_shell_iterator 
		jt = this->cells_begin(*it); jt != this->cells_end(*it); jt++)
	    cells.push_back(*jt);
	  ar << boost::serialization::make_nvp("shelling_order_of_shell", order);
	  ar << boost::serialization::make_nvp("cells_of_shell", cells);
	}
      
    }

    template <class Cell, class IsLowerCell>
    template<class Archive>
    void
    T_Cell_complex_shelling_diagram<Cell, IsLowerCell>::
    load(Archive& ar, const unsigned BOOST_PFTO int version)
    {
      this->clear();
      ar >> boost::serialization::make_nvp("shelling_diagram", *(Base*)(this));
      for(Shells_iterator it = this->shells_begin(); it != this->shells_end(); it++)
	{
	  (*this)[*it].set_shelling_order(this->get_shelling_order_of_shell(*it));
	  (*this)[*it].set_union_find(this->m_union_find);
	  std::list<Cell> cells;
	  unsigned order;
	  ar >> boost::serialization::make_nvp("shelling_order_of_shell", order);
	  ar >> boost::serialization::make_nvp("cells_of_shell", cells);

	  typename std::list<Cell>::const_iterator jt = cells.begin();
	  assert(!cells.empty());
	  assert(this->m_union_find.find_vertex(cells.front()) == NULL);
	  Union_find_vertex* u = this->m_union_find.make_set(cells.front());
	  jt++;
	  for(; jt != cells.end(); jt++)
	    {
	      assert(this->m_union_find.find_vertex(*jt) == NULL);
	      Union_find_vertex* v = this->m_union_find.make_set(*jt);
	      this->m_union_find.union_sets(u, v);
	    }
	  (*this)[*it].set_vertex(this->m_union_find.find_set(u));
	  std::cout << "vertex index: " << get_graph()[*it].get_vertex()->get_union_find_index() << std::endl;
	}
    
    }

  }//end namespace CADS

}//end namespace SBL

#endif
