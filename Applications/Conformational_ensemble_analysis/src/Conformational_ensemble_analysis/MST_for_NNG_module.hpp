#include <SBL/Modules/Module_base.hpp>
#include <SBL/CSB/Least_RMSD_cartesian.hpp>
#include <SBL/CADS/ANN_metric_space_proximity_tree.hpp>
#include <SBL/CADS/ANN_meta.hpp>
#include <fstream>
#include <iostream>
#include <CGAL/Cartesian_d.h> 
#include <boost/graph/adjacency_list.hpp>
#include <boost/graph/connected_components.hpp>
#include <boost/graph/kruskal_min_spanning_tree.hpp>

// Defining a simple module requires three steps:
// -- First, define required types and in particular the Module_input class
// -- Second, defint the internal and output types
// -- Third, re-implement the required functions, which are virtual in the base class

// In the sequel, we provide a module computing the factorial of an integer


template<class Traits>
class T_MST_for_NNG_module: public SBL::Modules::Module_base
{
public:

  // First, define required types
  typedef SBL::Modules::Module_base Base;

  
  
  //Input base for this module: declares the inputs 
  // NB: the number whose factorial will be computed is an attribute
  class MST_for_NNG_input : public Base::Module_input
  {
  public:

    typename Traits::Graph* G;

    MST_for_NNG_input(void) : G(NULL){}


  };
  typedef MST_for_NNG_input  Module_input;


  // Second, define the internal and output types
  typedef typename Traits::Conformation         Point_d;
  typedef typename Traits::Graph                Graph;
  
  typedef typename boost::graph_traits<Graph>::vertex_descriptor                                                           Vertex;
  typedef typename boost::graph_traits<Graph>::edge_descriptor                                                             Edge;

  typedef SBL::CSB::T_Least_RMSD_cartesian<Point_d> Distance_base;
  
  struct Distance : Distance_base
  {
  typedef Vertex Point;
    Graph* graph_ptr;
  inline Distance(Graph* graph = NULL)
    : graph_ptr(graph)
    {
      //assert(graph != NULL);
    }
  inline typename Distance_base::FT operator()(Vertex p, Vertex q)const
  {
    std::vector<typename Distance_base::FT> coords;
    
    for(unsigned i = 0; i < (*this->graph_ptr)[p].dimension(); i++)
      coords.push_back(-(*this->graph_ptr)[p][i]);
    
    Point_d mp(coords.size(), coords.begin(), coords.end());

    typename Distance_base::FT dist_pq =  Distance_base::operator()((*this->graph_ptr)[p], (*this->graph_ptr)[q]);
    typename Distance_base::FT dist_mpq = Distance_base::operator()(mp, (*this->graph_ptr)[q]);
    typename Distance_base::FT dist = std::min(dist_pq, dist_mpq);

    return dist;
  }
};
  struct Is_less_edge
{
  Graph* graph_ptr;
  inline Is_less_edge(Graph* graph = NULL)
    : graph_ptr(graph)
  {
    assert(graph != NULL);
  }
  inline bool operator()(const Edge& e, const Edge& f)const
  {
    return boost::get(boost::edge_weight, *this->graph_ptr, e) < boost::get(boost::edge_weight, *this->graph_ptr, f);
  } 

  };
  
  //Output type: the spanning tree of the nng

  
  std::multiset<Edge, Is_less_edge> spanning_tree;

  Graph*                            m_G;

  // Third, re-implement the required functions, which are virtual in the base class

  //Construction by initializing the Base class: there is no argument given to
  //the constructor of the base class, meaning that there is no command line option associated to this module
  T_MST_for_NNG_module(void)  : Base()
  {
  }

  //Reimplement the run method of the base class: the input argument has to be cast to the input type of this module.
  void run(typename Base::Module_input& input, bool verbose, std::ostream& out)
  {
    this->m_G = ((Module_input&)input).G;
    boost::kruskal_minimum_spanning_tree(*this->m_G, std::inserter(spanning_tree, spanning_tree.begin()));
    
  }


  //Reimplement the statistics method of the base class
  void statistics(std::ostream& out)
  {
    typename std::multiset<Edge, Is_less_edge>::const_iterator  it = spanning_tree.begin();
    std::advance(it, spanning_tree.size()/2);
    out<< "Largest LRMSD over edges of the MST is: " << boost::get(boost::edge_weight, *this->m_G, *spanning_tree.rbegin()) << std::endl;
    out << "Smallest LRMSD over edges of the MST is: " << boost::get(boost::edge_weight, *this->m_G, *spanning_tree.begin()) << std::endl;
    out<< "Median LRMSD over edges of the MST is: " << boost::get(boost::edge_weight, *this->m_G, *it) << std::endl;
  }

};//end T_MST_for_NNG_module
