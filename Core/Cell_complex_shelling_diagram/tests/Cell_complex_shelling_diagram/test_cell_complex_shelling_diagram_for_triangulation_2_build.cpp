#include <iostream>
#include <fstream>

#include <CGAL/Exact_predicates_inexact_constructions_kernel.h>
#include <CGAL/Delaunay_triangulation_2.h>

#include <SBL/CADS/Cell_complex_shelling_diagram.hpp>
#include <boost/iterator/counting_iterator.hpp>
#include <boost/iterator/transform_iterator.hpp>
#include <boost/iterator/filter_iterator.hpp>

//Instantiation of the 2D Delaunay triangulation with CGAL
typedef CGAL::Exact_predicates_inexact_constructions_kernel K;
typedef CGAL::Delaunay_triangulation_2<K>                   Triangulation;

class Cell_complex_2_traits
{
public:
  typedef Triangulation                                                    Cell_complex;

  typedef Triangulation::Vertex_handle                                     Cell_handle;

  class Get_cell_handle_from_iterator
  {
  public:
    typedef Cell_handle result_type;
    inline result_type operator()(const Triangulation::Finite_vertices_iterator& it)const{return it;}
  };

  //Iterate over finite Cell_handle.
    typedef boost::transform_iterator
    <Get_cell_handle_from_iterator,
     boost::counting_iterator<Triangulation::Finite_vertices_iterator> >   Cells_iterator;

  //Iterate only over facets between finite Cell_handle.
  class Is_cell_boundary
  {
  public:
    const Cell_complex* m_complex;
    inline Is_cell_boundary(const Cell_complex* complex = NULL) : m_complex(complex) {}
    inline bool operator()(const Triangulation::Edge& edge)const
    {return !this->m_complex->is_infinite(edge.first->vertex((edge.second + 1) % 3)) && !this->m_complex->is_infinite(edge.first->vertex((edge.second + 2) % 3));}
  };
  typedef boost::filter_iterator<Is_cell_boundary,
				 Triangulation::Finite_edges_iterator>     Cell_boundaries_iterator_base;
  //Iterate over pairs of Cell_handle rather than facets.
  class Get_cell_boundary_from_edge
  {
  public:
    typedef std::pair<Cell_handle, Cell_handle> result_type;
    inline result_type operator()(const Triangulation::Edge& edge)const
    {return std::make_pair(edge.first->vertex((edge.second + 1) % 3), edge.first->vertex((edge.second + 2) % 3));}
  };
  typedef boost::transform_iterator
  <Get_cell_boundary_from_edge, Cell_boundaries_iterator_base>                       Cell_boundaries_iterator;

  static inline bool is_at_boundary(const Cell_complex& complex, Cell_handle cell){
    Cell_complex::Vertex_circulator it = complex.incident_vertices(cell);
    Cell_complex::Vertex_circulator end = it;
    do
      {
	if(complex.is_infinite(it))
	  return true;
	it++;
      }
    while(it != end);
    return false;
  }
  static inline Cells_iterator cells_begin(const Cell_complex& complex)
  {return Cells_iterator(boost::make_counting_iterator(complex.finite_vertices_begin()), Get_cell_handle_from_iterator());}
  static inline Cells_iterator cells_end(const Cell_complex& complex)
  {return Cells_iterator(boost::make_counting_iterator(complex.finite_vertices_end()), Get_cell_handle_from_iterator());}
  static inline Cell_boundaries_iterator cell_boundaries_begin(const Cell_complex& complex)
  {return Cell_boundaries_iterator(boost::make_filter_iterator(Is_cell_boundary(&complex), complex.finite_edges_begin(), complex.finite_edges_end()),
				   Get_cell_boundary_from_edge());}
  static inline Cell_boundaries_iterator cell_boundaries_end(const Cell_complex& complex)
  {return Cell_boundaries_iterator(boost::make_filter_iterator(Is_cell_boundary(&complex), complex.finite_edges_end(), complex.finite_edges_end()),
				   Get_cell_boundary_from_edge());}
};

typedef SBL::CADS::T_Cell_complex_shelling_diagram<Cell_complex_2_traits::Cell_handle> Shelling_diagram;

int main(int argc, char *argv[])
{
  if(argc < 2) return -1;
  std::ifstream in(argv[1]);
  Cell_complex_2_traits::Cell_complex complex;
  while(!in.eof())
    {
      K::Point_2 p;
      in >> p;
      if(!in.eof())
	complex.insert(p);
    }
  in.close();

  Shelling_diagram sheller;
  sheller.build<Cell_complex_2_traits>(complex);
  std::cout << "Maximal shelling order: " << sheller.get_maximal_shelling_order() << std::endl;
  std::cout << "Number of (shells, cells) per order:";
  for(unsigned i = 1; i <= sheller.get_maximal_shelling_order(); i++)
    std::cout << " (" << sheller.get_number_of_shells_of_same_order(i) << ", " << sheller.get_number_of_cells_of_shelling_order(i) << ")";
  std::cout << std::endl;

  std::ofstream out("shelling.dot");
  sheller.print(out);
  out.close();

  return 0;
}
