#include <iostream>
#include <fstream>

#include <CGAL/Exact_predicates_inexact_constructions_kernel.h>
#include <CGAL/Regular_triangulation_euclidean_traits_3.h>
#include <CGAL/Regular_triangulation_3.h>

#include <SBL/CADS/Cell_complex_shelling_diagram.hpp>
#include <boost/iterator/counting_iterator.hpp>
#include <boost/iterator/transform_iterator.hpp>
#include <boost/iterator/filter_iterator.hpp>

//Computes the shelling diagram of the cell complex where cells are
//dual of finite vertices of a triangulation, and boundaries of cells
//are defined by the dual of edges of this triangulation.

//Instantiation of the 3D regulartriangulation with CGAL
typedef CGAL::Exact_predicates_inexact_constructions_kernel                K;
typedef CGAL::Regular_triangulation_euclidean_traits_3<K>                  RTraits;
typedef CGAL::Triangulation_vertex_base_3<RTraits>                         Vb;
typedef CGAL::Regular_triangulation_cell_base_3<RTraits>                   Cb;
typedef CGAL::Triangulation_data_structure_3<Vb, Cb>                       Tds;
typedef CGAL::Regular_triangulation_3<RTraits, Tds>                        Regular_triangulation_3;

struct Cell_complex_2_traits
{
  typedef Regular_triangulation_3                                                     Cell_complex;

  typedef Regular_triangulation_3::Vertex_handle                                      Cell_handle;

  struct Get_cell_handle_from_iterator
  {
    typedef Cell_handle result_type;
    inline result_type operator()(const Regular_triangulation_3::Finite_vertices_iterator& it)const{return it;}
  };

  //Iterate over finite Cell_handle.
    typedef boost::transform_iterator
    <Get_cell_handle_from_iterator,
     boost::counting_iterator<Regular_triangulation_3::Finite_vertices_iterator> >    Cells_iterator;

  //Iterate only over facets between finite Cell_handle.
  struct Is_cell_boundary
  {
    const Cell_complex* m_complex;
    inline Is_cell_boundary(const Cell_complex* complex = NULL) : m_complex(complex) {}
    inline bool operator()(const Regular_triangulation_3::Edge& edge)const
    {return !this->m_complex->is_infinite(edge.first->vertex(edge.second)) && !this->m_complex->is_infinite(edge.first->vertex(edge.third));}
  };
  typedef boost::filter_iterator<Is_cell_boundary,
				 Regular_triangulation_3::Finite_edges_iterator>     Cell_boundaries_iterator_base;
  //Iterate over pairs of Cell_handle rather than facets.
  struct Get_cell_boundary_from_edge
  {
    typedef std::pair<Cell_handle, Cell_handle> result_type;
    inline result_type operator()(const Regular_triangulation_3::Edge& edge)const
    {return std::make_pair(edge.first->vertex(edge.second), edge.first->vertex(edge.third));}
  };
  typedef boost::transform_iterator
  <Get_cell_boundary_from_edge, Cell_boundaries_iterator_base>                       Cell_boundaries_iterator;

  static inline bool is_at_boundary(const Cell_complex& complex, Cell_handle cell){
    std::vector<Cell_handle> vertices; complex.adjacent_vertices(cell, std::back_inserter(vertices));
    for(unsigned i = 0; i < vertices.size(); i++)
      if(complex.is_infinite(vertices[i]))
	return true;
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
      CGAL::Weighted_point<K::Point_3, K::FT> wp;
      in >> wp;
      if(!in.eof())
	complex.insert(wp);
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
