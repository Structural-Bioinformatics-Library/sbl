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

      template <class Tree>
      class Vertex_label_writer
      {
	const Tree& m_tree;
      public:
	inline Vertex_label_writer(const Tree& tree)
	  : m_tree(tree)
	{
	}
	template <class VertexOrEdge>
	inline void operator()(std::ostream& out, const VertexOrEdge& v) const 
	{
	  out << "[style=invis, height=0.0001, fixedsize=true]";
	}
      };

      template <class Tree>
      class Edge_label_writer
      {
	const Tree& m_tree;
      public:
	inline Edge_label_writer(const Tree& tree)
	  : m_tree(tree)
	{
	}
	template <class VertexOrEdge>
	inline void operator()(std::ostream& out, const VertexOrEdge& e) const 
	{
	  double len = this->m_tree[boost::source(e, this->m_tree)].first;
	  len -= this->m_tree[boost::target(e, this->m_tree)].first;
	  if(len < 0)
	    len *= -1;
	  if(len == 0)
	    len = 1;
	  out << "[samehead=1, sametail=1, arrowhead=none, minlen=" << len << "]";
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
      //here: scale for edge lengths: compute the maximal value, minimal value, and scale it in between 1 and 100 for example.
      assert(false);
      boost::write_graphviz(out, tree, Vertex_label_writer<Tree>(tree), Edge_label_writer<Tree>(tree));
    }

  }//end namespace IO

}//end namespace SBL

#endif
