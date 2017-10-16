#ifndef _SBL_CADS_SOLUTION_COMPUTERS_HPP_
#define _SBL_CADS_SOLUTION_COMPUTERS_HPP_


/**
   \file Solution_computers.hpp

   \brief A file to instantiate the various types of solution computers for
   the D Family Matching problem

   \author Frederic Cazals, Romain Tetley

   \details 

   <b>Namespace</b>: CADS\n

   <b>Dependency level</b>: 0\n

   <b>Dependency list</b>: None\n
 
   <b>External Dependency list</b> :

*/

#ifndef _SBL_CADS_SPANNING_TREE_GENERATORS_HPP_
#include <SBL/CADS/Spanning_tree_generators.hpp>
#endif

#ifndef _SBL_CADS_ALGORITHMS_HPP_
#include <SBL/CADS/Algorithms.hpp>
#endif

#ifndef _SBL_CADS_SOLUTION_SPACE_PROPERTY_COMPUTERS_HPP_
#include <SBL/CADS/Solution_space_property_computers.hpp>
#endif

#ifndef _SBL_CADS_SPANNING_TREE_SOLVER_HPP_
#include <SBL/CADS/Spanning_tree_solver.hpp>
#endif


namespace SBL
{
  namespace CADS
  {

    //List of classes

    template <class Graph>
    class T_MST_Solution_computer;

    template <class Graph>
    class T_RST_Solution_computer;

    template <class Graph>
    class T_MST_Solution_computer : public T_Spanning_tree_solver<Graph, Maximum_spanning_tree_property, T_Maximum_spanning_tree_generator<Graph>, T_Tree_solver<Graph> >
    {
    public:

      typedef T_MST_Solution_computer<Graph> Self;
  
      typedef T_Spanning_tree_solver<Graph, Maximum_spanning_tree_property, T_Maximum_spanning_tree_generator<Graph>, T_Tree_solver<Graph> > Base;

    public:

      T_MST_Solution_computer(Graph* g) : Base(g) {};

    };


    template <class Graph>
    class T_RST_Solution_computer : public T_Spanning_tree_solver<Graph, Random_spanning_tree_property, T_Random_spanning_tree_generator<Graph>, T_Tree_solver<Graph> >
    {
    public:
      
      typedef T_RST_Solution_computer<Graph> Self;
      
      typedef T_Spanning_tree_solver<Graph, Random_spanning_tree_property, T_Random_spanning_tree_generator<Graph>, T_Tree_solver<Graph> > Base;
      
    public:
      
      T_RST_Solution_computer(Graph* g) : Base(g) {};
    };
    
    
  }//end namespace CADS
}//end namespace SBL

#endif
