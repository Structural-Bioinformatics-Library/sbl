#include <iostream>
#include <fstream>

#include <CGAL/Exact_predicates_inexact_constructions_kernel.h>
#include <CGAL/Delaunay_triangulation_2.h>

#include <SBL/CADS/Cell_complex_shelling_diagram.hpp>
#include <boost/iterator/counting_iterator.hpp>
#include <boost/iterator/transform_iterator.hpp>
#include <boost/iterator/filter_iterator.hpp>

#include <SBL/IO/Cell_complex_shelling_diagram_serialize.hpp>
#include <boost/archive/xml_oarchive.hpp>

//Instantiation of the 2D Delaunay triangulation with CGAL
typedef CGAL::Exact_predicates_inexact_constructions_kernel K;
typedef CGAL::Delaunay_triangulation_2<K>                   Triangulation;

class Cell_complex_2_traits
{
public:
  typedef Triangulation                                                    Cell_complex;

  //! Wrapper of Vertex_handle for serialization
  class Cell_handle
  {
  public:
    Triangulation::Vertex_handle m_v;
    inline Cell_handle(void){}
    inline Cell_handle(const Cell_handle& c) : m_v(c.m_v) {}
    inline Cell_handle(Triangulation::Vertex_handle v) : m_v(v) {}
    Triangulation::Vertex_handle operator*(){return this->m_v;}
    friend class access;
    template <class Archive> inline void serialize(Archive& ar, const unsigned BOOST_PFTO int version)
    {
      double x = CGAL::to_double(this->m_v->point().x());
      double y = CGAL::to_double(this->m_v->point().y());
      ar & boost::serialization::make_nvp("x", x);
      ar & boost::serialization::make_nvp("y", y);
    }
    friend inline bool operator<(Cell_handle c1, Cell_handle c2){return *c1 < *c2;}
  };

  class Get_cell_handle_from_iterator
  {
  public:
    typedef Cell_handle result_type;
    inline result_type operator()(const Triangulation::Finite_vertices_iterator& it)const{return Triangulation::Vertex_handle(it);}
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
    Cell_complex::Vertex_circulator it = complex.incident_vertices(*cell);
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
  if (argc < 2) {
    return -1;
  }

  std::ifstream in(argv[1]);

  if (!in.is_open()) {
    std::cerr << "Error: Failed to open input file " << argv[1] << std::endl;
    return 1;
  }

  Cell_complex_2_traits::Cell_complex complex;
  while (!in.eof()) {
    K::Point_2 p;
    in >> p;
    if(!in.eof()) {
      complex.insert(p);
    }
  }
  in.close();

  Shelling_diagram sheller;
  sheller.build<Cell_complex_2_traits>(complex);

  // Build
  std::cout << "Maximal shelling order: " << sheller.get_maximal_shelling_order() << std::endl;
  std::cout << "Number of (shells, cells) per order:";
  for(unsigned i = 1; i <= sheller.get_maximal_shelling_order(); i++)
    std::cout << " (" << sheller.get_number_of_shells_of_same_order(i) << ", " << sheller.get_number_of_cells_of_shelling_order(i) << ")";
  std::cout << std::endl;

  std::ofstream out("shelling.dot");
  sheller.print(out);
  out.close();

  // Copy
  Shelling_diagram sheller_copy;
  sheller_copy.copy(sheller);

  // Serialize
  std::ofstream xml_out("sheller.xml");
  boost::archive::xml_oarchive* oar = new boost::archive::xml_oarchive(xml_out);
  *oar & boost::serialization::make_nvp("sheller", sheller);
  delete oar;
  xml_out.close();

  return 0;
}
