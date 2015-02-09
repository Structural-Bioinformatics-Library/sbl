#include <CGAL/Cartesian_d.h>
#include <SBL/CADS/Tomato.hpp>
//#include <SBL/CADS/Persistence_diagram_builder.hpp>

typedef CGAL::Cartesian_d<double> K;

class EL_sample : public K::Point_d
{

private:

  K::FT    m_energy;

  unsigned m_index;

public:

  inline void set_energy(const K::FT& energy)
  {
    this->m_energy = energy;
  }

  inline const K::FT& get_energy(void)const
  {
    return this->m_energy;
  }

  inline void set_ii(unsigned index)
  {
    this->m_index = index;
  }

  inline unsigned get_ii(void)const
  {
    return this->m_index;
  }

};

typedef EL_sample*                                                                            EL_sample_ptr;
typedef boost::adjacency_list<boost::vecS, boost::vecS, boost::undirectedS, EL_sample_ptr>    Graph;
typedef boost::graph_traits<Graph>::vertex_descriptor                                         Vertex;

class Get_height
{
public:
  inline const K::FT& operator()(EL_sample_ptr sample)const
  {
    return sample->get_energy();
  }  
  inline const K::FT& operator()(Vertex u, const Graph& G)const
  {
    return G[u]->get_energy();
  }  
};

class Get_approximated_gradient
{
public:
  inline Vertex operator()(Vertex u, const Graph& G)const
  {
    std::vector<Vertex> adjacent_vertices(boost::adjacent_vertices(u, G).first,
					  boost::adjacent_vertices(u, G).second);
    Vertex v = u;
    for(unsigned i = 0; i < adjacent_vertices.size(); i++)
      {
	if(Get_height()(u, G) < Get_height()(adjacent_vertices[i], G))
	  continue;
	if(Get_height()(adjacent_vertices[i], G) < Get_height()(v, G))
	  v = adjacent_vertices[i];
      }
    return v;
  }  
};


typedef SBL::CADS::T_Tomato<Graph, Get_height, Get_approximated_gradient>                     Tomato;
typedef Tomato::Intervals                                                                     Intervals;

int main()
{
  Graph G;
  K::FT persistence_delta = 0;
  Intervals intervals;


  Tomato tomato(G, persistence_delta, intervals);
  tomato.rerun(persistence_delta);
}
