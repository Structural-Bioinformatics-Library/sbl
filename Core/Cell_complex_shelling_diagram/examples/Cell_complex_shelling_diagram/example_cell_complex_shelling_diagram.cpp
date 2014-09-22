#include <iostream>

#include <CGAL/Exact_predicates_inexact_constructions_kernel.h>
#include <CGAL/Regular_triangulation_euclidean_traits_3.h>
#include <CGAL/Regular_triangulation_3.h>

#include <SBL/CADS/Cell_complex_shelling_diagram.hpp>
#include <boost/iterators/transform_iterator.hpp>

//Instantiation of the 3D regulartriangulation with CGAL
typedef CGAL::Exact_predicates_inexact_constructions_kernel                K;
typedef CGAL::Regular_triangulation_euclidean_traits_3<K>                  RTraits;
typedef CGAL::Triangulation_data_structure_3<>                             Tds;
typedef CGAL::Regular_triangulation_3<RTraits, Tds>                        Regular_triangulation_3;

struct Cell_complex_2_traits
{
  typedef Regular_triangulation_3::Cell_handle            Cell_handle;

  typedef Regular_triangulation_3                         Cell_complex;

  typedef Regular_triangulation_3::Finite_cells_iterator  Cells_iterator;

  struct Get_cell_boundary_from_facet
  {
    inline std::pair<Cell_handle, Cell_handle> operator()(const Regular_triangulation_3::Facet& facet)const{
      return std::make_pair(facet.first, facet.first->neighbor(facet.second));}
  };
  typedef boost::transform_iterator<Get_cell_boundary_from_facet,
				    Regular_triangulation_3::Finite_cells_iterator>  Cell_boundaries_iterator;

  static inline bool is_at_boundary(const Cell_complex& complex, Cell_handle cell)
  {for(unsigned i = 0; i < 4; i++) if(complex.is_infinite(cell->neighbor(i))) return true; return false;}
  static inline Cells_iterator cells_begin(const Cell_complex& complex){return complex.finite_cells_begin();}
  static inline Cells_iterator cells_end(const Cell_complex& complex){return complex.finite_cells_end();}
  static inline Cell_boundaries_iterator cell_boundaries_begin(const Cell_complex& complex)
  {return Cell_boundaries_iterator(complex.finite_facets_begin(), Get_cell_boundary_from_facet());}
  static inline Cell_boundaries_iterator cell_boundaries_end(const Cell_complex& complex)
  {return Cell_boundaries_iterator(complex.finite_facets_end(), Get_cell_boundary_from_facet());}
};

typedef CADS::T_Cell_complex_shelling_diagram<Cell_complex_2_traits::Cell_handle> Shelling_diagram;

int main(void)
{
  Cell_complex_2_traits::Cell_complex complex;
  Shelling_diagram forest;
  forest.build<Cell_complex_2_traits>(complex);
  std::cout << "Maximal shelling order: " << forest.get_maximal_shelling_order() << std::endl;
  std::cout << "Number of shells per order:";
  for(unsigned i = 1; i <= forest.get_maximal_shelling_order(); i++)
    std::cout << " " << forest.get_number_of_shells_of_order(i);
  std::cout << std::endl;

  return 0;
}
