#ifndef _SOLUTION_COMPUTERS_HPP_
#define _SOLUTION_COMPUTERS_HPP_

#include "Spanning_tree_generators.hpp"
#include "Algorithms.hpp"
#include "Solution_space_property_computers.hpp"
#include "Spanning_tree_solver.hpp"

template <class Graph>
class T_MST_Solution_computer;

template <class Graph>
class T_Random_solution_computer;

template <class Graph>
class T_MST_Solution_computer : public T_Spanning_tree_solver<Graph, Maximum_spanning_tree_property, T_Maximum_spanning_tree_computer<Graph>, T_Tree_solver<Graph> >
{
public:

  typedef T_MST_Solution_computer<Graph> Self;
  
  typedef T_Spanning_tree_solver<Graph, Maximum_spanning_tree_property, T_Maximum_spanning_tree_computer<Graph>, T_Tree_solver<Graph> > Base;

public:

  T_MST_Solution_computer(Graph* g) : Base(g) {};

};


template <class Graph>
class T_Random_solution_computer : public T_Spanning_tree_solver<Graph, Random_spanning_tree_property, T_Random_spanning_tree_computer<Graph>, T_Tree_solver<Graph> >
{
public:

  typedef T_Random_solution_computer<Graph> Self;

  typedef T_Spanning_tree_solver<Graph, Random_spanning_tree_property, T_Random_spanning_tree_computer<Graph>, T_Tree_solver<Graph> > Base;

public:

  T_Random_solution_computer(Graph* g) : Base(g) {};
  
};


#endif
