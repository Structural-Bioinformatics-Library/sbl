#include <iostream>
#include <fstream>

#include <CGAL/Exact_predicates_inexact_constructions_kernel.h>
#include <CGAL/Regular_triangulation_euclidean_traits_3.h>
#include <CGAL/Regular_triangulation_3.h>
#include <CGAL/Alpha_shape_3.h>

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
typedef CGAL::Alpha_shape_vertex_base_3<RTraits>                           Vb;
typedef CGAL::Alpha_shape_cell_base_3<RTraits>                             Cb;
typedef CGAL::Triangulation_data_structure_3<Vb, Cb>                       Tds;
typedef CGAL::Regular_triangulation_3<RTraits, Tds>                        Regular_triangulation_3;
typedef CGAL::Alpha_shape_3<Regular_triangulation_3>                       Alpha_complex;

class Cell_complex_2_traits
{
public:
  //The complex is a sub-complex of the alpha-complex.
  typedef Alpha_complex                                                     Cell_complex;

  //Cells of the complex will be the vertices.
  typedef Alpha_complex::Vertex_handle                                      Cell_handle;

  //Access to the handle from the iterator
  class Get_vertex_handle_from_iterator
  {
  public:
    typedef Alpha_complex::Vertex_handle result_type;
    inline result_type operator()(const Alpha_complex::Finite_vertices_iterator& it)const{return it;}
  };
  //Iterate over pairs of Cell_handle rather than edges.
  class Get_vertices_pair_from_edge
  {
  public:
    typedef std::pair<Alpha_complex::Vertex_handle, Alpha_complex::Vertex_handle> result_type;
    inline result_type operator()(const Alpha_complex::Edge& edge)const
    {return std::make_pair(edge.first->vertex(edge.second), edge.first->vertex(edge.third));}
  };
  //Check that a vertex is not exterior
  class Is_cell_of_complex
  {
  public:
    const Alpha_complex* m_A;
    inline Is_cell_of_complex(const Alpha_complex* A = NULL) : m_A(A) {}
    inline bool operator()(Alpha_complex::Vertex_handle v)const
    {return this->m_A->classify(v) != Alpha_complex::EXTERIOR;}
  };
  //Check that an edge is not exterior and is in between two finite vertices.
  class Is_cell_boundary_of_complex
  {
  public:
    const Alpha_complex* m_A;
    inline Is_cell_boundary_of_complex(const Alpha_complex* A = NULL) : m_A(A) {}
    inline bool operator()(const Alpha_complex::Edge& edge)const
    {return this->m_A->classify(edge) != Alpha_complex::EXTERIOR &&
	!this->m_A->is_infinite(edge.first->vertex(edge.second)) && !this->m_A->is_infinite(edge.first->vertex(edge.third));}
  };

  //Iterate over finite Vertex_handle in the alpha-complex.
  typedef boost::transform_iterator
  <Get_vertex_handle_from_iterator, boost::counting_iterator<Alpha_complex::Finite_vertices_iterator> > Cells_iterator_base;
  typedef boost::filter_iterator<Is_cell_of_complex,  Cells_iterator_base>                              Cells_iterator;

  typedef boost::filter_iterator<Is_cell_boundary_of_complex,
				 Alpha_complex::Finite_edges_iterator>                                Cell_boundaries_iterator_base;
  typedef boost::transform_iterator
  <Get_vertices_pair_from_edge, Cell_boundaries_iterator_base>                                        Cell_boundaries_iterator;

  static inline bool is_at_boundary(const Alpha_complex& A, Alpha_complex::Vertex_handle v){return A.classify(v) != Alpha_complex::INTERIOR;}
  static inline Cells_iterator cells_begin(const Alpha_complex& A)
  {return Cells_iterator(Is_cell_of_complex(&A),
			 boost::make_transform_iterator(boost::make_counting_iterator(A.finite_vertices_begin()), Get_vertex_handle_from_iterator()),
			 boost::make_transform_iterator(boost::make_counting_iterator(A.finite_vertices_end()), Get_vertex_handle_from_iterator()));}
  static inline Cells_iterator cells_end(const Alpha_complex& A)
  {return Cells_iterator(Is_cell_of_complex(&A),
			 boost::make_transform_iterator(boost::make_counting_iterator(A.finite_vertices_end()), Get_vertex_handle_from_iterator()),
			 boost::make_transform_iterator(boost::make_counting_iterator(A.finite_vertices_end()), Get_vertex_handle_from_iterator()));}
  static inline Cell_boundaries_iterator cell_boundaries_begin(const Alpha_complex& A)
  {return Cell_boundaries_iterator(boost::make_filter_iterator(Is_cell_boundary_of_complex(&A), A.finite_edges_begin(), A.finite_edges_end()),
				   Get_vertices_pair_from_edge());}
  static inline Cell_boundaries_iterator cell_boundaries_end(const Alpha_complex& A)
  {return Cell_boundaries_iterator(boost::make_filter_iterator(Is_cell_boundary_of_complex(&A), A.finite_edges_end(), A.finite_edges_end()),
				   Get_vertices_pair_from_edge());}
};

typedef SBL::CADS::T_Cell_complex_shelling_diagram<Alpha_complex::Vertex_handle> Shelling_diagram;

int main(int argc, char *argv[])
{
  if(argc < 2) return -1;

  std::ifstream in(argv[1]);
  Regular_triangulation_3 T;
  while(!in.eof())
    {
      CGAL::Weighted_point<K::Point_3, K::FT> wp;
      in >> wp;
      if(!in.eof())
	T.insert(wp);
    }
  in.close();

  K::FT alpha = 0;
  if(argc > 2)
    alpha = atof(argv[2]);
  Cell_complex_2_traits::Cell_complex complex(T, alpha);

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
