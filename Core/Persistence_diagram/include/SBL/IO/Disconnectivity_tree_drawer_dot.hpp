#ifndef _SBL_GT_DISCONNECTIVITY_TREE_DRAWER_DOT_HPP_
#define _SBL_GT_DISCONNECTIVITY_TREE_DRAWER_DOT_HPP_

/**
   \file Disconnectivity_tree_drawer_dot.hpp
   \brief Drawer of disconnectivity trees in dot file format.
   \author Tom Dreyfus
   \details
   <b>Namespace</b>: IO\n

   <b>Dependency level</b>: 0\n
 
   <b>Dependency list</b> : None

 
   <b>External Dependency list</b> : None
*/

#ifndef _STL_IOSTREAM_
#define _STL_IOSTREAM_
#include <iostream>
#endif

#ifndef _BOOST_GRAPH_GRAPHVIZ_HPP_
#define _BOOST_GRAPH_GRAPHVIZ_HPP_
#include <boost/graph/graphviz.hpp>
#endif

namespace SBL
{

  namespace IO
  {

    //List of classes
    class Disconnectivity_tree_drawer_dot;

    /**
       \addPackageComponent{Persistence_diagram,  Disconnectivity_tree_drawer_dot,

       Drawer of persistence diagrams in dot file format.,

       Drawer of persistence diagrams in dot file format.
       }
    */
    class Disconnectivity_tree_drawer_dot
    {

      //Types

    public:

      typedef Disconnectivity_tree_drawer_dot Self;  

      class Vertex_label_writer
      {
      public:
	template <class VertexOrEdge>
	inline void operator()(std::ostream& out, const VertexOrEdge& v) const 
	{
	  out << "[style=invis, height=0.001, fixedsize=true]";
	}
      };

      template <class Tree>
      class Edge_label_writer
      {
	const Tree& m_tree;
	double m_center;
	double m_scale;
      public:
	inline Edge_label_writer(const Tree& tree, double center, double scale)
	  : m_tree(tree),
	    m_center(center),
	    m_scale(scale)
	{
	}
	template <class VertexOrEdge>
	inline void operator()(std::ostream& out, const VertexOrEdge& e) const 
	{
	  double len = this->m_tree[boost::source(e, this->m_tree)];
	  len -= this->m_tree[boost::target(e, this->m_tree)];
	  if(len < 0)
	    len *= -1;

	  if(len > 0)
	    {
	      //+1 for avoiding lenght of 0
	      len = (len - this->m_center + 1)*this->m_scale;
	      out << "[samehead=1, sametail=1, arrowhead=none, minlen=" << floor(len)+1 << "]";
	    }
	  else
	    out << "[samehead=1, sametail=1, arrowhead=none, minlen=1]";
	}
      };

      class Graph_label_writer
      {
      public:
	inline void operator()(std::ostream& out) const 
	{
	  out << "ratio=\"fill\"\nsize=\"5,10\"\noutputorder=edgesfirst\n";
	}
      };


      //! \name Functor
      //! @{  

    public:

      template <class Tree>
      inline void operator()(Tree& tree, std::ostream& out)const;
        
      //! @}
      //! \name Internal Methods
      //! @{  

    private: 
     
      //! @}

    };//end class Disconnectivity_tree_drawer_dot

    template <class Tree>
    void Disconnectivity_tree_drawer_dot::
    operator()(Tree& tree, std::ostream& out)const
    {
      typename boost::vertex_bundle_type<Tree>::type min = 0;
      typename boost::vertex_bundle_type<Tree>::type max = 0;
      for(typename boost::graph_traits<Tree>::edge_iterator it = boost::edges(tree).first; it != boost::edges(tree).second; it++)
	if(it == boost::edges(tree).first)
	  {
	    if(tree[boost::source(*it, tree)] > tree[boost::target(*it, tree)])
	      {
		min = tree[boost::source(*it, tree)] - tree[boost::target(*it, tree)];
		max = tree[boost::source(*it, tree)] - tree[boost::target(*it, tree)];
	      }
	    else
	      {
		min = tree[boost::target(*it, tree)] - tree[boost::source(*it, tree)];
		max = tree[boost::target(*it, tree)] - tree[boost::source(*it, tree)];
	      }
	  }
	else if(tree[boost::source(*it, tree)] > tree[boost::target(*it, tree)])
	  {
	    if(min > tree[boost::source(*it, tree)] - tree[boost::target(*it, tree)])
	      min = tree[boost::source(*it, tree)] - tree[boost::target(*it, tree)];
	    if(max < tree[boost::source(*it, tree)] - tree[boost::target(*it, tree)])
	      max = tree[boost::source(*it, tree)] - tree[boost::target(*it, tree)];
	  }
	else if(tree[boost::source(*it, tree)] < tree[boost::target(*it, tree)])
	  {
	    if(min > tree[boost::target(*it, tree)] - tree[boost::source(*it, tree)])
	      min = tree[boost::target(*it, tree)] - tree[boost::source(*it, tree)];
	    if(max < tree[boost::target(*it, tree)] - tree[boost::source(*it, tree)])
	      max = tree[boost::target(*it, tree)] - tree[boost::source(*it, tree)];
	  }
      
      double scale = 40. / double(max - min);
      boost::write_graphviz(out, tree, Vertex_label_writer(), Edge_label_writer<Tree>(tree, min, scale), Graph_label_writer());
    }

  }//end namespace IO

}//end namespace SBL

#endif
