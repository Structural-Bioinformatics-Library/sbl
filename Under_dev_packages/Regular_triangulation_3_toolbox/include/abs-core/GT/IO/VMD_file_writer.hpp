#ifndef _UTILS_VMD_FILE_WRITER_HPP_
#define _UTILS_VMD_FILE_WRITER_HPP_

//! \file VMD_file_writer.hpp
//!
//! \brief Provides methods for writing a vmd file.
//!
//! \details Dependency level: 0

#ifndef _STL_ASSERT_H_
#define _STL_ASSERT_H_
#include <assert.h>
#endif

#ifndef _STL_IOSTREAM_
#define _STL_IOSTREAM_
#include <iostream>
#endif

#ifndef _STL_FSTREAM_
#define _STL_FSTREAM_
#include <fstream>
#endif

#ifndef _CGAL_UTILITY_H_
#define _CGAL_UTILITY_H_
#include <CGAL/utility.h>
#endif

namespace Utils{

  //List of classes
  class VMD_file_writer;

  //! \brief Writer for VMD files
  class VMD_file_writer
  {

    //! \name Public Types
    //! @{

  public:

    typedef VMD_file_writer                  Self;

    typedef std::vector<std::string>         String_vector;

    //! @}
    //! \name Attributes
    //! @{
      
  private:

    std::ostream& m_stream;

    double        m_point_radius;

    unsigned      m_sphere_resolution;

    double        m_cylinder_radius;

    double        m_infinite_factor;

    String_vector m_molecule_type_names;

    //! @}
    //! \name Constructors
    //! @{
      
  public:

    inline VMD_file_writer(std::ostream& stream);

    //! @}
    //! \name Accessors
    //! @{

  public:

    inline double get_point_radius(void)const;

    inline unsigned get_sphere_resolution(void)const;

    inline double get_cylinder_radius(void)const;

    inline double get_infinite_factor(void)const;

    inline unsigned get_number_of_molecule_type_names(void)const;

    //! @}
    //! \name Modifiers
    //! @{

  public:

    inline void set_point_radius(double point_radius);

    inline void set_sphere_resolution(unsigned sphere_resolution);

    inline void set_cylinder_radius(double cylinder_radius);

    inline void set_infinite_factor(double infinite_factor);

    inline unsigned add_molecule_type(const std::string& mol_name, 
				      const std::string& color, bool is_transparent, 
				      bool mol_off = true);

    //! @}
    //! \name Primitive Output
    //! @{

  private:

    template <class Point, class FT>
    inline void write_weighted_point(const Point& point, const FT& weight, 
				     const std::string& mol_name);

    template <class Point>
    inline void write_segment(const Point& source, const Point& target, 
			      const std::string& mol_name);

    template <class Ray>
    inline void write_ray(const Ray& ray, const std::string& mol_name);

    template <class Point>
    inline void write_triangle(const Point& p_1, const Point& p_2, const Point& p_3, 
			       const std::string& mol_name);

    //! @}
    //! \name Composed Output
    //! @{

  public:

    template <class Point, class FT>
    inline void write_weighted_point(const Point& point, const FT& weight, unsigned mol_id);

    template <class Point, class FT>
    inline void write_weighted_point(const Point& point, const FT& weight);

    template <class WeightedPoint>
    inline void write_weighted_point(const WeightedPoint& weighted_point, 
				     const std::string& mol_name);

    template <class WeightedPoint>
    inline void write_weighted_point(const WeightedPoint& weighted_point, unsigned mol_id);

    template <class WeightedPoint>
    inline void write_weighted_point(const WeightedPoint& weighted_point);

    template <class Point, class FT>
    inline void write_sphere(const Point& point, const FT& square_radius, 
			     const std::string& mol_name);

    template <class Point, class FT>
    inline void write_sphere(const Point& point, const FT& square_radius, unsigned mol_id);

    template <class Point, class FT>
    inline void write_sphere(const Point& point, const FT& square_radius);

    template <class Sphere>
    inline void write_sphere(const Sphere& sphere, const std::string& mol_name);

    template <class Sphere>
    inline void write_sphere(const Sphere& sphere, unsigned mol_id);

    template <class Sphere>
    inline void write_sphere(const Sphere& sphere);

    template <class Point>
    inline void write_point(const Point& point, const std::string& mol_name);

    template <class Point>
    inline void write_point(const Point& point, unsigned mol_id);

    template <class Point>
    inline void write_point(const Point& point);

    template <class VertexHandle>
    inline void write_vertex_handle(const VertexHandle& vh, const std::string& mol_name);

    template <class VertexHandle>
    inline void write_vertex_handle(const VertexHandle& vh, unsigned mol_id);

    template <class VertexHandle>
    inline void write_vertex_handle(const VertexHandle& vh);

    template <class WeightedVertexHandle>
    inline void write_weighted_vertex_handle(const WeightedVertexHandle& wvh,
					     const std::string& mol_name);

    template <class WeightedVertexHandle>
    inline void write_weighted_vertex_handle(const WeightedVertexHandle& wvh, unsigned mol_id);

    template <class WeightedVertexHandle>
    inline void write_weighted_vertex_handle(WeightedVertexHandle wvh);

    template <class InputIterator>
    inline void write_weighted_vertex_handles(InputIterator begin, InputIterator end,
					      const std::string& mol_name);

    template <class InputIterator>
    inline void write_weighted_vertex_handles(InputIterator begin, InputIterator end,
					      unsigned mol_id);

    template <class InputIterator>
    inline void write_weighted_vertex_handles(InputIterator begin, InputIterator end);

    template <class Point>
    inline void write_segment(const Point& source, const Point& target, 
			      unsigned mol_id);

    template <class Point>
    inline void write_segment(const Point& source, const Point& target);

    template <class Ray>
    inline void write_ray(const Ray& ray, unsigned mol_id);

    template <class Ray>
    inline void write_ray(const Ray& ray);

    template <class RegularTriangulationEdge>
    inline void write_regular_triangulation_edge(const RegularTriangulationEdge& edge,
						 const std::string& mol_name);

    template <class RegularTriangulationEdge>
    inline void write_regular_triangulation_edge(const RegularTriangulationEdge& edge,
						 unsigned mol_id);

    template <class RegularTriangulationEdge>
    inline void write_regular_triangulation_edge(const RegularTriangulationEdge& edge);

    template <class Facet, class Triangulation>
    inline void write_Voronoi_edge(const Facet& facet,
				   const Triangulation& T,
				   const std::string& mol_name);

    template <class Facet, class Triangulation>
    inline void write_Voronoi_edge(const Facet& facet,
				   const Triangulation& T,
				   unsigned mol_id);

    template <class Facet, class Triangulation>
    inline void write_Voronoi_edge(const Facet& facet,
				   const Triangulation& T);

    template <class InputIterator, class Triangulation>
    inline void write_Voronoi_edges(InputIterator begin, InputIterator end,
				    const Triangulation& T,
				    const std::string& mol_name);

    template <class InputIterator, class Triangulation>
    inline void write_Voronoi_edges(InputIterator begin, InputIterator end,
				    const Triangulation& T,
				    unsigned mol_id);

    template <class InputIterator, class Triangulation>
    inline void write_Voronoi_edges(InputIterator begin, InputIterator end,
				    const Triangulation& T);

    template <class Point>
    inline void write_triangle(const Point& p_1, const Point& p_2, const Point& p_3, 
			       unsigned mol_id);

    template <class Point>
    inline void write_triangle(const Point& p_1, const Point& p_2, const Point& p_3);

    template <class Triangulation, class Edge>
    inline void write_Voronoi_face(const Edge& edge,
				   const Triangulation& T,
				   const std::string& mol_name);

    template <class Triangulation, class Edge>
    inline void write_Voronoi_face(const Edge& edge,
				   const Triangulation& T,
				   unsigned mol_id);

    template <class Triangulation, class Edge>
    inline void write_Voronoi_face(const Edge& edge,
				   const Triangulation& T);

    template <class Triangulation, class InputIterator>
    inline void write_Voronoi_faces(InputIterator begin, InputIterator end,
				    const Triangulation& T,
				    const std::string& mol_name);

    template <class Triangulation, class InputIterator>
    inline void write_Voronoi_faces(InputIterator begin, InputIterator end,
				    const Triangulation& T,
				    unsigned mol_id);

    template <class Triangulation, class InputIterator>
    inline void write_Voronoi_faces(InputIterator begin, InputIterator end,
				    const Triangulation& T);

    //! @}

  };//end class VMD_file_writer

    //Implementation

  VMD_file_writer::
  VMD_file_writer(std::ostream& stream)
    : m_stream(stream),
      m_point_radius(0.06),
      m_sphere_resolution(20),
      m_cylinder_radius(0.05),
      m_infinite_factor(1000.)
  {
  }

  double
  VMD_file_writer::get_point_radius(void)const
  {
    return this->m_point_radius;
  }

  unsigned
  VMD_file_writer::get_sphere_resolution(void)const
  {
    return this->m_sphere_resolution;
  }

  double
  VMD_file_writer::get_cylinder_radius(void)const
  {
    return this->m_cylinder_radius;
  }

  double
  VMD_file_writer::get_infinite_factor(void)const
  {
    return this->m_infinite_factor;
  }

  unsigned
  VMD_file_writer::get_number_of_molecule_type_names(void)const
  {
    return this->m_molecule_type_names.size();
  }

  void 
  VMD_file_writer::set_point_radius(double point_radius)
  {
    assert(point_radius > 0);
    this->m_point_radius = point_radius;
  }

  void 
  VMD_file_writer::set_sphere_resolution(unsigned sphere_resolution)
  {
    assert(sphere_resolution > 3);
    this->m_sphere_resolution = sphere_resolution;
  }

  void 
  VMD_file_writer::set_cylinder_radius(double cylinder_radius)
  {
    assert(cylinder_radius > 0);
    this->m_cylinder_radius = cylinder_radius;
  }

  void 
  VMD_file_writer::set_infinite_factor(double infinite_factor)
  {
    assert(infinite_factor > 1);
    this->m_infinite_factor = infinite_factor;
  }

  unsigned 
  VMD_file_writer::
  add_molecule_type(const std::string& mol_name, 
		    const std::string& color, bool is_transparent, bool mol_off)
  {
    std::ostringstream oss;
    oss << "vmd" << this->get_number_of_molecule_type_names();
    this->m_molecule_type_names.push_back(oss.str());

    this->m_stream << std::endl << "mol new" << std::endl;
    this->m_stream << "mol delrep 0 top" << std::endl;
    this->m_stream << "mol rename top {" << mol_name << "}" << std::endl;
    this->m_stream << "set " << this->m_molecule_type_names.back() << " [molinfo top]" << std::endl;
    this->m_stream << "set molid(" << this->get_number_of_molecule_type_names() - 1
		   << ") $" << this->m_molecule_type_names.back() << std::endl;
    this->m_stream << "graphics $" << this->m_molecule_type_names.back()  << " color " << color << std::endl;
    if(is_transparent) 
      this->m_stream << "graphics top material Transparent" << std::endl;
    if(mol_off) 
      this->m_stream << "mol off $" << this->m_molecule_type_names.back() << std::endl;
    this->m_stream <<  std::endl;

    return this->get_number_of_molecule_type_names() - 1;
  }

  template <class Point, class FT>
  void 
  VMD_file_writer::
  write_weighted_point(const Point& point, const FT& weight, const std::string& mol_name)
  {
    assert(point.dimension() == 3);

    this->m_stream << "mol top $" << mol_name << std::endl;
    this->m_stream << "graphics top sphere { "
		   << CGAL::to_double(point.x()) << " "
		   << CGAL::to_double(point.y()) << " "
		   << CGAL::to_double(point.z()) << " "
		   << " } radius "  << CGAL::to_double(weight)
		   << " resolution " << this->get_sphere_resolution() << std::endl;
  }

  template <class Point>
  void 
  VMD_file_writer::
  write_segment(const Point& source, const Point& target, const std::string& mol_name)
  {
    assert(source.dimension() == 3 &&
	   target.dimension() == 3);

    this->m_stream << "mol top $" << mol_name << std::endl;
    this->m_stream << "graphics top cylinder { "
		   << CGAL::to_double(source.x()) << " "
		   << CGAL::to_double(source.y()) << " "
		   << CGAL::to_double(source.z()) << "} {"
		   << CGAL::to_double(target.x()) << " "
		   << CGAL::to_double(target.y()) << " "
		   << CGAL::to_double(target.z())
		   << "} radius "  << this->get_cylinder_radius() << std::endl;
  }

  template <class Ray>
  void 
  VMD_file_writer::
  write_ray(const Ray& ray, const std::string& mol_name)
  {
    assert(ray.dimension() == 3);

    this->m_stream << "mol top $" << mol_name << std::endl;
    this->m_stream << "graphics top cylinder { "
		   << CGAL::to_double(ray.source().x()) << " "
		   << CGAL::to_double(ray.source().y()) << " "
		   << CGAL::to_double(ray.source().z()) << "} {"
		   << CGAL::to_double(ray.to_vector().x()*this->get_infinite_factor()) << " "
		   << CGAL::to_double(ray.to_vector().y()*this->get_infinite_factor()) << " "
		   << CGAL::to_double(ray.to_vector().z()*this->get_infinite_factor())
		   << "} radius "  << this->get_cylinder_radius() << std::endl;
  }

  template <class Point>
  void 
  VMD_file_writer::
  write_triangle(const Point& p_1, const Point& p_2, const Point& p_3, 
		 const std::string& mol_name)
  {
    assert(p_1.dimension() == 3 &&
	   p_2.dimension() == 3 &&
	   p_3.dimension() == 3);

    this->m_stream << "mol top $" << mol_name << std::endl;
    this->m_stream << "graphics top triangle {"
		   << CGAL::to_double(p_1.x()) << " "
		   << CGAL::to_double(p_1.y()) << " "
		   << CGAL::to_double(p_1.z()) << "} {"
		   << CGAL::to_double(p_2.x()) << " "
		   << CGAL::to_double(p_2.y()) << " "
		   << CGAL::to_double(p_2.z()) << "} {"
		   << CGAL::to_double(p_3.x()) << " "
		   << CGAL::to_double(p_3.y()) << " "
		   << CGAL::to_double(p_3.z()) << "}" << std::endl;
  }

  template <class Point, class FT>
  void 
  VMD_file_writer::
  write_weighted_point(const Point& point, const FT& weight, unsigned mol_id)
  {
    assert(mol_id < this->get_number_of_molecule_type_names());
    this->write_weighted_point(point, weight, this->m_molecule_type_names[mol_id]);
  }

  template <class Point, class FT>
  void 
  VMD_file_writer::
  write_weighted_point(const Point& point, const FT& weight)
  {
    assert(!this->m_molecule_type_names.empty());
    this->write_weighted_point(point, weight, this->m_molecule_type_names.back());
  }

  template <class WeightedPoint>
  void 
  VMD_file_writer::
  write_weighted_point(const WeightedPoint& weighted_point, const std::string& mol_name)
  {
    this->write_weighted_point(weighted_point.point(), weighted_point.weight(), mol_name);
  }

  template <class WeightedPoint>
  void 
  VMD_file_writer::
  write_weighted_point(const WeightedPoint& weighted_point, unsigned mol_id)
  {
    this->write_weighted_point(weighted_point.point(), weighted_point.weight(), mol_id);
  }

  template <class WeightedPoint>
  void 
  VMD_file_writer::
  write_weighted_point(const WeightedPoint& weighted_point)
  {
    this->write_weighted_point(weighted_point.point(), weighted_point.weight());
  }

  template <class Point, class FT>
  void 
  VMD_file_writer::
  write_sphere(const Point& point, const FT& square_radius, const std::string& mol_name)
  {
    this->write_weighted_point(point, CGAL::sqrt(CGAL::to_double(square_radius)), mol_name);
  }

  template <class Point, class FT>
  void 
  VMD_file_writer::
  write_sphere(const Point& point, const FT& square_radius, unsigned mol_id)
  {
    this->write_weighted_point(point, CGAL::sqrt(CGAL::to_double(square_radius)), mol_id);
  }

  template <class Point, class FT>
  void 
  VMD_file_writer::
  write_sphere(const Point& point, const FT& square_radius)
  {
    this->write_weighted_point(point, CGAL::sqrt(CGAL::to_double(square_radius)));
  }

  template <class Sphere>
  void 
  VMD_file_writer::
  write_sphere(const Sphere& sphere, const std::string& mol_name)
  {
    this->write_sphere(sphere.center(), sphere.square_radius(), mol_name);
  }

  template <class Sphere>
  void 
  VMD_file_writer::
  write_sphere(const Sphere& sphere, unsigned mol_id)
  {
    this->write_sphere(sphere.center(), sphere.square_radius(), mol_id);
  }

  template <class Sphere>
  void 
  VMD_file_writer::
  write_sphere(const Sphere& sphere)
  {
    this->write_sphere(sphere.center(), sphere.square_radius());
  }

  template <class Point>
  void 
  VMD_file_writer::
  write_point(const Point& point, const std::string& mol_name)
  {
    this->write_weighted_point(point, 0., mol_name);
  }

  template <class Point>
  void 
  VMD_file_writer::
  write_point(const Point& point, unsigned mol_id)
  {
    this->write_weighted_point(point, 0., mol_id);
  }

  template <class Point>
  void 
  VMD_file_writer::
  write_point(const Point& point)
  {
    this->write_weighted_point(point, 0.);
  }

  template <class VertexHandle>
  void 
  VMD_file_writer::
  write_vertex_handle(const VertexHandle& vh, const std::string& mol_name)
  {
    this->write_point(vh->point(), mol_name);
  }

  template <class VertexHandle>
  void 
  VMD_file_writer::
  write_vertex_handle(const VertexHandle& vh, unsigned mol_id)
  {
    this->write_point(vh->point(), mol_id);
  }

  template <class VertexHandle>
  void 
  VMD_file_writer::
  write_vertex_handle(const VertexHandle& vh)
  {
    this->write_point(vh->point());
  }

  template <class WeightedVertexHandle>
  void 
  VMD_file_writer::
  write_weighted_vertex_handle(const WeightedVertexHandle& wvh, const std::string& mol_name)
  {
    this->write_sphere(wvh->point().point(), wvh->point().weight(), mol_name);
  }

  template <class WeightedVertexHandle>
  void 
  VMD_file_writer::
  write_weighted_vertex_handle(const WeightedVertexHandle& wvh, unsigned mol_id)
  {
    this->write_sphere(wvh->point().point(), wvh->point().weight(), mol_id);
  }

  template <class WeightedVertexHandle>
  void 
  VMD_file_writer::
  write_weighted_vertex_handle(WeightedVertexHandle wvh)
  {
    this->write_sphere(wvh->point().point(), wvh->point().weight());
  }

  template <class InputIterator>
  void 
  VMD_file_writer::
  write_weighted_vertex_handles(InputIterator begin, InputIterator end,
				const std::string& mol_name)
  {
    for(InputIterator it = begin; it != end; it++)
      this->write_weighted_vertex_handle(*it, mol_name);
  }

  template <class InputIterator>
  void 
  VMD_file_writer::
  write_weighted_vertex_handles(InputIterator begin, InputIterator end,
				unsigned mol_id)
  {
    for(InputIterator it = begin; it != end; it++)
      this->write_weighted_vertex_handle(*it, mol_id);
  }

  template <class InputIterator>
  void 
  VMD_file_writer::
  write_weighted_vertex_handles(InputIterator begin, InputIterator end)
  {
    for(InputIterator it = begin; it != end; it++)
      this->write_weighted_vertex_handle(*it);
  }

  template <class Point>
  void 
  VMD_file_writer::
  write_segment(const Point& source, const Point& target, unsigned mol_id)
  {
    assert(mol_id < this->get_number_of_molecule_type_names());
    this->write_segment(source, target, this->m_molecule_type_names[mol_id]);
  }

  template <class Point>
  void 
  VMD_file_writer::
  write_segment(const Point& source, const Point& target)
  {
    assert(!this->m_molecule_type_names.empty());
    this->write_segment(source, target, this->m_molecule_type_names.back());
  }

  template <class Ray>
  void 
  VMD_file_writer::
  write_ray(const Ray& ray, unsigned mol_id)
  {
    assert(mol_id < this->get_number_of_molecule_type_names());
    this->write_ray(ray, this->m_molecule_type_names[mol_id]);
  }

  template <class Ray>
  void 
  VMD_file_writer::
  write_ray(const Ray& ray)
  {
    assert(!this->m_molecule_type_names.empty());
    this->write_ray(ray, this->m_molecule_type_names.back());
  }
    
  template <class RegularTriangulationEdge>
  void 
  VMD_file_writer::
  write_regular_triangulation_edge(const RegularTriangulationEdge& edge,
				   const std::string& mol_name)
  {
    this->write_segment(edge.first->vertex(edge.second)->point().point(),
			edge.first->vertex(edge.third)->point().point(),
			mol_name);
  }
    
  template <class RegularTriangulationEdge>
  void 
  VMD_file_writer::
  write_regular_triangulation_edge(const RegularTriangulationEdge& edge,
				   unsigned mol_id)
  {
    this->write_segment(edge.first->vertex(edge.second)->point().point(),
			edge.first->vertex(edge.third)->point().point(),
			mol_id);
  }
    
  template <class RegularTriangulationEdge>
  void 
  VMD_file_writer::
  write_regular_triangulation_edge(const RegularTriangulationEdge& edge)
  {
    this->write_segment(edge.first->vertex(edge.second)->point().point(),
			edge.first->vertex(edge.third)->point().point());
  }

  template <class Facet, class Triangulation>
  void 
  VMD_file_writer::
  write_Voronoi_edge(const Facet& facet,
		     const Triangulation& T,
		     const std::string& mol_name)
  {
    if(!T.is_infinite(facet))
      this->write_segment(T.dual(facet.first),
			  T.dual(facet.first->neighbor(facet.second)),
			  mol_name);
    // else
    // 	this->write_ray(CGAL::object_cast<typename Triangulation::Ray>(T.dual(facet)), mol_name);
  }
    
  template <class Facet, class Triangulation>
  void 
  VMD_file_writer::
  write_Voronoi_edge(const Facet& facet,
		     const Triangulation& T,
		     unsigned mol_id)
  {
    assert(mol_id < this->get_number_of_molecule_type_names());
    this->write_Voronoi_edge(facet, T, this->m_molecule_type_names[mol_id]);
  }
    
  template <class Facet, class Triangulation>
  void 
  VMD_file_writer::
  write_Voronoi_edge(const Facet& facet,
		     const Triangulation& T)
  {
    assert(!this->m_molecule_type_names.empty());
    this->write_Voronoi_edge(facet, T, this->m_molecule_type_names.back());
  }

  template <class InputIterator, class Triangulation>
  void 
  VMD_file_writer::
  write_Voronoi_edges(InputIterator begin, InputIterator end,
		      const Triangulation& T,
		      const std::string& mol_name)
  {
    for(InputIterator it = begin; it != end; it++)
      this->write_Voronoi_edge(*it, T, mol_name);
  }

  template <class InputIterator, class Triangulation>
  void 
  VMD_file_writer::
  write_Voronoi_edges(InputIterator begin, InputIterator end,
		      const Triangulation& T,
		      unsigned mol_id)
  {
    for(InputIterator it = begin; it != end; it++)
      this->write_Voronoi_edge(*it, T, mol_id);
  }

  template <class InputIterator, class Triangulation>
  void 
  VMD_file_writer::
  write_Voronoi_edges(InputIterator begin, InputIterator end,
		      const Triangulation& T)
  {
    for(InputIterator it = begin; it != end; it++)
      this->write_Voronoi_edge(*it, T);
  }

  template <class Point>
  void 
  VMD_file_writer::
  write_triangle(const Point& p_1, const Point& p_2, const Point& p_3, 
		 unsigned mol_id)
  {
    assert(mol_id < this->get_number_of_molecule_type_names());
    this->write_triangle(p_1, p_2, p_3, this->m_molecule_type_names[mol_id]);
  }

  template <class Point>
  void 
  VMD_file_writer::
  write_triangle(const Point& p_1, const Point& p_2, const Point& p_3)
  {
    assert(!this->m_molecule_type_names.empty());
    this->write_triangle(p_1, p_2, p_3, this->m_molecule_type_names.back());
  }
    
  template <class Triangulation, class Edge>
  void 
  VMD_file_writer::
  write_Voronoi_face(const Edge& edge, const Triangulation& T,
		     const std::string& mol_name)
  {
    typename Triangulation::Cell_circulator begin = T.incident_cells(edge);
    typename Triangulation::Cell_circulator end = begin;
    do
      {
	typename Triangulation::Cell_circulator c_1 = begin;
	c_1++;
	typename Triangulation::Cell_circulator c_2 = c_1;
	c_2++;
	this->write_triangle(T.dual(end),T.dual(c_1), T.dual(c_2),
			     mol_name);
	begin++;
      }
    while(begin != end);
      
    this->m_stream << std::endl;

  }
    
  template <class Triangulation, class Edge>
  void 
  VMD_file_writer::
  write_Voronoi_face(const Edge& edge, const Triangulation& T,
		     unsigned mol_id)
  {
    assert(mol_id < this->get_number_of_molecule_type_names());
    this->write_Voronoi_face(edge, T, this->m_molecule_type_names[mol_id]);
  }
    
  template <class Triangulation, class Edge>
  void 
  VMD_file_writer::
  write_Voronoi_face(const Edge& edge, const Triangulation& T)
  {
    assert(!this->m_molecule_type_names.empty());
    this->write_Voronoi_face(edge, T, this->m_molecule_type_names.back());
  }
    
  template <class Triangulation, class InputIterator>
  void 
  VMD_file_writer::
  write_Voronoi_faces(InputIterator begin, InputIterator end,
		      const Triangulation& T,
		      const std::string& mol_name)
  {
    for(InputIterator it = begin; it != end; it++)
      this->write_Voronoi_face<Triangulation>(*it, T, mol_name);
  }
    
  template <class Triangulation, class InputIterator>
  void 
  VMD_file_writer::
  write_Voronoi_faces(InputIterator begin, InputIterator end, 
		      const Triangulation& T,
		      unsigned mol_id)
  {
    assert(mol_id < this->get_number_of_molecule_type_names());
    this->write_Voronoi_faces(begin, end, T, this->m_molecule_type_names[mol_id]);
  }
    
  template <class Triangulation, class InputIterator>
  void 
  VMD_file_writer::
  write_Voronoi_faces(InputIterator begin, InputIterator end, 
		      const Triangulation& T)
  {
    assert(!this->m_molecule_type_names.empty());
    this->write_Voronoi_faces(begin, end, T, this->m_molecule_type_names.back());
  }

};//end namespace Utils

#endif
