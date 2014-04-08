#ifndef _SBL_GT_IO_DELAUNAY_TRIANGULATION_3_WITH_VMD_OUTPUT_HPP_
#define _SBL_GT_IO_DELAUNAY_TRIANGULATION_3_WITH_VMD_OUTPUT_HPP_

/** \file Delaunay_triangulation_3_with_VMD_output.hpp
   \brief Enriched 3D Delaunay_Triangulation with VMD output.
   \author Tom Dreyfus
   \details 
   <b>Namespace</b>: GT\n

   <b>Dependency level</b>: 2\n

   <b>Dependency list</b>:

   \li ABS-core/GT/Delaunay_triangulation_extension_3.hpp
 
   <b>External Dependency list</b> : 

   \li CGAL
*/

#ifndef _STL_STRING_
#define _STL_STRING_
#include <string>
#endif

#ifndef _STL_IOSTREAM_
#define _STL_IOSTREAM_
#include <iostream>
#endif

#ifndef _CGAL_UTILITY_H_
#define _CGAL_UTILITY_H_
#include <CGAL/utility.h>
#endif

#ifndef _SBL_GT_DELAUNAY_TRIANGULATION_EXTENSION_3_HPP__
#include <SBL/GT/Delaunay_triangulation_extension_3.hpp>
#endif

namespace SBL
{

  namespace GT
  {

    //List of classes
    template <class DelaunayTriangulation3>  class T_Delaunay_triangulation_3_with_VMD_output;
    
    /**
       \addPackageComponent{Triangulations_extensions_3,
     
       \class T_Delaunay_triangulation_3_with_VMD_output
     
       \brief Traits class defining VMD output for the simplices of a 3D Delaunay Triangulation of CGAL.

       \tparam DelaunayTriangulation3 A Model of the 3D Triangulation from the CGAL Library.
       }
    */
    template <class DelaunayTriangulation3>
    class T_Delaunay_triangulation_3_with_VMD_output : 
      public DelaunayTriangulation3
    {

      //Types
      
    public:

      typedef T_Delaunay_triangulation_3_with_VMD_output
      <DelaunayTriangulation3>                            Self;

      typedef DelaunayTriangulation3                      Base;

      typedef typename Base::Vertex_handle               Vertex_handle;

      typedef typename Base::Edge                        Edge;

      typedef typename Base::Facet                       Facet;

      typedef typename Base::Cell_handle                 Cell_handle;

    private:

      typedef T_Delaunay_triangulation_extension_3<Self>  Extension;

      typedef typename Extension::Get_dual_of_edge       Get_dual_of_edge;

      typedef typename Extension::Get_dual_of_facet      Get_dual_of_facet;

      //! \name Attributes
      //! @{ 

    private:
    
      double            m_vmd_vertex_radius;
    
      unsigned          m_vmd_vertex_resolution;

      double            m_vmd_edge_radius;
    
      double            m_vmd_Voronoi_vertex_radius;
    
      unsigned          m_vmd_Voronoi_vertex_resolution;
    
      double            m_vmd_Voronoi_edge_radius;

      unsigned          m_vmd_Voronoi_edge_infinite_factor;

      Get_dual_of_edge  m_get_dual_of_edge;

      Get_dual_of_facet m_get_dual_of_facet;

      //! @}
      //! \name Constructors
      //! @{

    public:

      inline T_Delaunay_triangulation_3_with_VMD_output(void);

      template <class InputIterator>
      inline T_Delaunay_triangulation_3_with_VMD_output(InputIterator begin, InputIterator end);

      //! @}
      //! \name Settings
      //! @{

    public:

      inline void set_vmd_vertex_radius(double Voronoi_vertex_radius);

      inline void set_vmd_vertex_resolution(unsigned vertex_resolution);

      inline void set_vmd_edge_radius(double edge_radius);

      inline void set_vmd_Voronoi_vertex_radius(double Voronoi_vertex_radius);

      inline void set_vmd_Voronoi_vertex_resolution(unsigned Voronoi_vertex_resolution);

      inline void set_vmd_Voronoi_edge_radius(double edge_radius);

      inline void set_vmd_Voronoi_edge_infinite_factor(unsigned Voronoi_edge_infinite_factor);

      //! @}
      //! \name VMD
      //! @{

    public:

      inline std::ostream& print_VMD_vertex(Vertex_handle v, std::ostream& out)const;

      template <class InputIterator>
      inline std::ostream& print_VMD_vertices(InputIterator begin, InputIterator end,
					      std::ostream& out)const;

      inline std::ostream& print_VMD_vertices(std::ostream& out)const;

      inline std::ostream& print_VMD_edge(const Edge& e, std::ostream& out)const;

      template <class InputIterator>
      inline std::ostream& print_VMD_edges(InputIterator begin, InputIterator end,
					   std::ostream& out)const;

      inline std::ostream& print_VMD_edges(std::ostream& out)const;

      inline std::ostream& print_VMD_facet(const Facet& f, std::ostream& out)const;

      template <class InputIterator>
      inline std::ostream& print_VMD_facets(InputIterator begin, InputIterator end,
					    std::ostream& out)const;

      inline std::ostream& print_VMD_facets(std::ostream& out)const;

      inline std::ostream& print_VMD_Voronoi_vertex(Cell_handle c, std::ostream& out)const;

      template <class InputIterator>
      inline std::ostream& print_VMD_Voronoi_vertices(InputIterator begin, InputIterator end,
						      std::ostream& out)const;
    
      inline std::ostream& print_VMD_Voronoi_vertices(std::ostream& out)const;
    
      inline std::ostream& print_VMD_Voronoi_edge(const Facet& f, std::ostream& out)const;
    
      template <class InputIterator>
      inline std::ostream& print_VMD_Voronoi_edges(InputIterator begin, InputIterator end,
						   std::ostream& out)const;
    
      inline std::ostream& print_VMD_Voronoi_edges(std::ostream& out)const;
    
      inline std::ostream& print_VMD_Voronoi_facet(const Edge& e, std::ostream& out)const;
    
      template <class InputIterator>
      inline std::ostream& print_VMD_Voronoi_facets(InputIterator begin, InputIterator end,
						    std::ostream& out)const;
    
      inline std::ostream& print_VMD_Voronoi_facets(std::ostream& out)const;

      //! @}

    };//end struct T_Delaunay_triangulation_3_with_VMD_output

    //Implementation

    template<class DelaunayTriangulation3>
    T_Delaunay_triangulation_3_with_VMD_output<DelaunayTriangulation3>::
    T_Delaunay_triangulation_3_with_VMD_output(void)
      : Base(),
	m_vmd_vertex_radius(0.05),
	m_vmd_vertex_resolution(20),
	m_vmd_edge_radius(0.05),
	m_vmd_Voronoi_vertex_radius(0.05),
	m_vmd_Voronoi_vertex_resolution(20),
	m_vmd_Voronoi_edge_radius(0.05),
	m_vmd_Voronoi_edge_infinite_factor(2),
	m_get_dual_of_edge(*this),
	m_get_dual_of_facet(*this)
      
    {
    }

    template<class DelaunayTriangulation3>
    template <class InputIterator>
    T_Delaunay_triangulation_3_with_VMD_output<DelaunayTriangulation3>::
    T_Delaunay_triangulation_3_with_VMD_output(InputIterator begin, InputIterator end)
      : Base(begin, end),
	m_vmd_vertex_radius(0.05),
	m_vmd_vertex_resolution(20),
	m_vmd_edge_radius(0.05),
	m_vmd_Voronoi_vertex_radius(0.05),
	m_vmd_Voronoi_vertex_resolution(20),
	m_vmd_Voronoi_edge_radius(0.05),
	m_vmd_Voronoi_edge_infinite_factor(2),
	m_get_dual_of_edge(*this),
	m_get_dual_of_facet(*this)
    {
    }

    template<class DelaunayTriangulation3>
    void
    T_Delaunay_triangulation_3_with_VMD_output<DelaunayTriangulation3>::
    set_vmd_vertex_radius(double vertex_radius)
    {
      this->m_vmd_vertex_radius = vertex_radius;
    }

    template<class DelaunayTriangulation3>
    void
    T_Delaunay_triangulation_3_with_VMD_output<DelaunayTriangulation3>::
    set_vmd_vertex_resolution(unsigned vertex_resolution)
    {
      this->m_vmd_vertex_resolution = vertex_resolution;
    }

    template<class DelaunayTriangulation3>
    void
    T_Delaunay_triangulation_3_with_VMD_output<DelaunayTriangulation3>::
    set_vmd_edge_radius(double edge_radius)
    {
      this->m_vmd_edge_radius = edge_radius;
    }

    template<class DelaunayTriangulation3>
    void
    T_Delaunay_triangulation_3_with_VMD_output<DelaunayTriangulation3>::
    set_vmd_Voronoi_vertex_radius(double Voronoi_vertex_radius)
    {
      this->m_vmd_Voronoi_vertex_radius = Voronoi_vertex_radius;
    }

    template<class DelaunayTriangulation3>
    void
    T_Delaunay_triangulation_3_with_VMD_output<DelaunayTriangulation3>::
    set_vmd_Voronoi_vertex_resolution(unsigned Voronoi_vertex_resolution)
    {
      this->m_vmd_Voronoi_vertex_resolution = Voronoi_vertex_resolution;
    }

    template<class DelaunayTriangulation3>
    void
    T_Delaunay_triangulation_3_with_VMD_output<DelaunayTriangulation3>::
    set_vmd_Voronoi_edge_radius(double Voronoi_edge_radius)
    {
      this->m_vmd_Voronoi_edge_radius = Voronoi_edge_radius;
    }

    template<class DelaunayTriangulation3>
    void
    T_Delaunay_triangulation_3_with_VMD_output<DelaunayTriangulation3>::
    set_vmd_Voronoi_edge_infinite_factor(unsigned Voronoi_edge_infinite_factor)
    {
      this->m_vmd_Voronoi_edge_infinite_factor = Voronoi_edge_infinite_factor;
    }

    template<class DelaunayTriangulation3>
    std::ostream& 
    T_Delaunay_triangulation_3_with_VMD_output<DelaunayTriangulation3>::
    print_VMD_vertex(Vertex_handle v, std::ostream& out)const
    {
      double x = CGAL::to_double(v->point().x());
      double y = CGAL::to_double(v->point().y());
      double z = CGAL::to_double(v->point().z());
      out << "graphics top sphere {" << x << " " << y << " " << z 
	  << "} radius " << this->m_vmd_vertex_radius
	  << " resolution " << this->m_vmd_vertex_resolution << std::endl;
      return out;
    }

    template<class DelaunayTriangulation3>
    template<class InputIterator>
    std::ostream& 
    T_Delaunay_triangulation_3_with_VMD_output<DelaunayTriangulation3>::
    print_VMD_vertices(InputIterator begin, InputIterator end, std::ostream& out)const
    {
      for(InputIterator it = begin; it != end; it++)
	this->print_VMD_vertex(*it, out);
      return out;
    }

    template<class DelaunayTriangulation3>
    std::ostream& 
    T_Delaunay_triangulation_3_with_VMD_output<DelaunayTriangulation3>::
    print_VMD_vertices(std::ostream& out)const
    {
      for(typename Base::Finite_vertices_iterator it = Base::finite_vertices_begin();
	  it != Base::finite_vertices_end(); it++)
	this->print_VMD_vertex(it, out);
      return out;
    }

    template<class DelaunayTriangulation3>
    std::ostream& 
    T_Delaunay_triangulation_3_with_VMD_output<DelaunayTriangulation3>::
    print_VMD_edge(const Edge& e, std::ostream& out)const
    {
      Vertex_handle v1 = e.first->vertex(e.second);
      Vertex_handle v2 = e.first->vertex(e.third);
      double x1 = CGAL::to_double(v1->point().x());
      double x2 = CGAL::to_double(v2->point().x());
      double y1 = CGAL::to_double(v1->point().y());
      double y2 = CGAL::to_double(v2->point().y());
      double z1 = CGAL::to_double(v1->point().z());
      double z2 = CGAL::to_double(v2->point().z());
      out << "graphics top cylinder {" 
	  << x1 << " " << y1 << " " << z1 << "} {" 
	  << x2 << " " << y2 << " " << z2 
	  << "} radius " << this->m_vmd_edge_radius << std::endl;
      return out;
    }

    template<class DelaunayTriangulation3>
    template<class InputIterator>
    std::ostream& 
    T_Delaunay_triangulation_3_with_VMD_output<DelaunayTriangulation3>::
    print_VMD_edges(InputIterator begin, InputIterator end, std::ostream& out)const
    {
      for(InputIterator it = begin; it != end; it++)
	this->print_VMD_edge(*it, out);
      return out;
    }

    template<class DelaunayTriangulation3>
    std::ostream& 
    T_Delaunay_triangulation_3_with_VMD_output<DelaunayTriangulation3>::
    print_VMD_edges(std::ostream& out)const
    {
      return this->print_VMD_edges(Base::finite_edges_begin(), Base::finite_edges_end(), out);
    }

    template<class DelaunayTriangulation3>
    std::ostream& 
    T_Delaunay_triangulation_3_with_VMD_output<DelaunayTriangulation3>::
    print_VMD_facet(const Facet& f, std::ostream& out)const
    {
      Vertex_handle v1 = f.first->vertex((f.second + 1) % 4);
      Vertex_handle v2 = f.first->vertex((f.second + 2) % 4);
      Vertex_handle v3 = f.first->vertex((f.second + 3) % 4);
      double x1 = CGAL::to_double(v1->point().x());
      double x2 = CGAL::to_double(v2->point().x());
      double x3 = CGAL::to_double(v3->point().x());
      double y1 = CGAL::to_double(v1->point().y());
      double y2 = CGAL::to_double(v2->point().y());
      double y3 = CGAL::to_double(v3->point().y());
      double z1 = CGAL::to_double(v1->point().z());
      double z2 = CGAL::to_double(v2->point().z());
      double z3 = CGAL::to_double(v3->point().z());
      out << "graphics top triangle {" 
	  << x1 << " " << y1 << " " << z1 << "} {" 
	  << x2 << " " << y2 << " " << z2 << "} {" 
	  << x3 << " " << y3 << " " << z3 << "}"  << std::endl;
      return out;
    }

    template<class DelaunayTriangulation3>
    template<class InputIterator>
    std::ostream& 
    T_Delaunay_triangulation_3_with_VMD_output<DelaunayTriangulation3>::
    print_VMD_facets(InputIterator begin, InputIterator end, std::ostream& out)const
    {
      for(InputIterator it = begin; it != end; it++)
	this->print_VMD_facet(*it, out);
      return out;
    }

    template<class DelaunayTriangulation3>
    std::ostream& 
    T_Delaunay_triangulation_3_with_VMD_output<DelaunayTriangulation3>::
    print_VMD_facets(std::ostream& out)const
    {
      return this->print_VMD_facets(Base::finite_facets_begin(), Base::finite_facets_end(), out);
    }

    template<class DelaunayTriangulation3>
    std::ostream& 
    T_Delaunay_triangulation_3_with_VMD_output<DelaunayTriangulation3>::
    print_VMD_Voronoi_vertex(Cell_handle c, std::ostream& out)const
    {
      double x = CGAL::to_double(Base::dual(c).x());
      double y = CGAL::to_double(Base::dual(c).y());
      double z = CGAL::to_double(Base::dual(c).z());
      out << "graphics top sphere {" << x << " " << y << " " << z 
	  << "} radius " << this->m_vmd_Voronoi_vertex_radius
	  << " resolution " << this->m_vmd_Voronoi_vertex_resolution << std::endl;
      return out;
    }

    template<class DelaunayTriangulation3>
    template <class InputIterator>
    std::ostream& 
    T_Delaunay_triangulation_3_with_VMD_output<DelaunayTriangulation3>::
    print_VMD_Voronoi_vertices(InputIterator begin, InputIterator end,
			       std::ostream& out)const
    {
      for(InputIterator it = begin; it != end; it++)
	this->print_VMD_Voronoi_vertex(*it, out);
      return out;
    }

    template<class DelaunayTriangulation3>
    std::ostream& 
    T_Delaunay_triangulation_3_with_VMD_output<DelaunayTriangulation3>::
    print_VMD_Voronoi_vertices(std::ostream& out)const
    {
      for(typename Base::Finite_cells_iterator it = Base::finite_cells_begin();
	  it != Base::finite_cells_end(); it++)
	this->print_VMD_Voronoi_vertex(it, out);
      return out;
    }
    
    template<class DelaunayTriangulation3>
    std::ostream& 
    T_Delaunay_triangulation_3_with_VMD_output<DelaunayTriangulation3>::
    print_VMD_Voronoi_edge(const Facet& f, std::ostream& out)const
    {
      bool is_infinite;
      typename Get_dual_of_facet::Dual_type D = this->m_get_dual_of_facet(f, is_infinite);
      double x1, y1, z1, x2, y2, z2;

      if(is_infinite)
	{
	  x1 = CGAL::to_double(D.ray.source().x());
	  y1 = CGAL::to_double(D.ray.source().y());
	  z1 = CGAL::to_double(D.ray.source().z());
	  x2 = CGAL::to_double(D.ray.source().x()) + 
	    CGAL::to_double(D.ray.to_vector().x())*this->m_vmd_Voronoi_edge_infinite_factor;
	  y2 = CGAL::to_double(D.ray.source().y()) + 
	    CGAL::to_double(D.ray.to_vector().y())*this->m_vmd_Voronoi_edge_infinite_factor;
	  z2 = CGAL::to_double(D.ray.source().z()) + 
	    CGAL::to_double(D.ray.to_vector().z())*this->m_vmd_Voronoi_edge_infinite_factor;
	}
      else
	{
	  x1 = CGAL::to_double(D.segment.source().x());
	  y1 = CGAL::to_double(D.segment.source().y());
	  z1 = CGAL::to_double(D.segment.source().z());
	  x2 = CGAL::to_double(D.segment.target().x());
	  y2 = CGAL::to_double(D.segment.target().y());
	  z2 = CGAL::to_double(D.segment.target().z());
	}
      out << "graphics top cylinder {" 
	  << x1 << " " << y1 << " " << z1 << "} {" 
	  << x2 << " " << y2 << " " << z2 
	  << "} radius " << this->m_vmd_Voronoi_edge_radius << std::endl;
      return out;
    }
    
    template<class DelaunayTriangulation3>
    template <class InputIterator>
    std::ostream& 
    T_Delaunay_triangulation_3_with_VMD_output<DelaunayTriangulation3>::
    print_VMD_Voronoi_edges(InputIterator begin, InputIterator end,
			    std::ostream& out)const
    {
      for(InputIterator it = begin; it != end; it++)
	this->print_VMD_Voronoi_edge(*it, out);
      return out;
    }
    

    template<class DelaunayTriangulation3>
    std::ostream& 
    T_Delaunay_triangulation_3_with_VMD_output<DelaunayTriangulation3>::
    print_VMD_Voronoi_edges(std::ostream& out)const
    {
      return this->print_VMD_Voronoi_edges(Base::finite_facets_begin(), Base::finite_facets_end(), out);
    }
    

    template<class DelaunayTriangulation3>
    std::ostream& 
    T_Delaunay_triangulation_3_with_VMD_output<DelaunayTriangulation3>::
    print_VMD_Voronoi_facet(const Edge& e, std::ostream& out)const
    {
      std::list<typename Extension::Point_3> lpoints;
      bool is_infinite;
      this->m_get_dual_of_edge(e, is_infinite, std::back_inserter(lpoints));

      if(is_infinite)
	{
	  typename std::list<typename Extension::Point_3>::iterator pos = lpoints.begin();
	  pos++;
	  typename DelaunayTriangulation3::Cell_circulator it = this->incident_cells(e);
	  it++;
	  typename DelaunayTriangulation3::Cell_circulator end = this->incident_cells(e);
	  if(it == end)
	    return out;

	  do
	    {
	      if(!this->is_infinite(it))
		{
		  it++;
		  pos++;
		  continue;
		}
	    
	      typename DelaunayTriangulation3::Cell_circulator 
		cell = it; cell--;
	      if(this->is_infinite(cell))
		std::advance(cell, 2);
	    
	      bool is_infinite_f;
	      typename Get_dual_of_facet::Dual_type 
		D = this->m_get_dual_of_facet(Facet(cell, cell->index(it)), is_infinite_f);
	      assert(is_infinite_f);

	      pos = lpoints.insert(pos,
				   typename Extension::Point_3
				   (D.ray.source().x() + D.ray.to_vector().x()*
				    this->m_vmd_Voronoi_edge_infinite_factor,
				    D.ray.source().y() + D.ray.to_vector().y()*
				    this->m_vmd_Voronoi_edge_infinite_factor,
				    D.ray.source().z() + D.ray.to_vector().z()*
				    this->m_vmd_Voronoi_edge_infinite_factor));
	    
	      it++;
	      pos++;
	    }
	  while(it != end);
	}//end inserting infinite points

      std::vector<typename Extension::Point_3> points(lpoints.begin(), lpoints.end());
      for(unsigned i = 2; i < points.size(); i++)
	{
	  double x1 = CGAL::to_double(points[0].x());
	  double x2 = CGAL::to_double(points[i-1].x());
	  double x3 = CGAL::to_double(points[i].x());
	  double y1 = CGAL::to_double(points[0].y());
	  double y2 = CGAL::to_double(points[i-1].y());
	  double y3 = CGAL::to_double(points[i].y());
	  double z1 = CGAL::to_double(points[0].z());
	  double z2 = CGAL::to_double(points[i-1].z());
	  double z3 = CGAL::to_double(points[i].z());
	  out << "graphics top triangle {" 
	      << x1 << " " << y1 << " " << z1 << "} {" 
	      << x2 << " " << y2 << " " << z2 << "} {" 
	      << x3 << " " << y3 << " " << z3 << "}"  << std::endl;
	}

      return out;
    }
    
    
    template<class DelaunayTriangulation3>
    template <class InputIterator>
    std::ostream& 
    T_Delaunay_triangulation_3_with_VMD_output<DelaunayTriangulation3>::
    print_VMD_Voronoi_facets(InputIterator begin, InputIterator end,
			     std::ostream& out)const
    {
      for(InputIterator it = begin; it != end; it++)
	this->print_VMD_Voronoi_facet(*it, out);
      return out;
    }
  
    template<class DelaunayTriangulation3>
    std::ostream& 
    T_Delaunay_triangulation_3_with_VMD_output<DelaunayTriangulation3>::
    print_VMD_Voronoi_facets(std::ostream& out)const
    {
      return this->print_VMD_Voronoi_facets(Base::finite_edges_begin(), Base::finite_edges_end(), out);
    }


  }//end namespace GT

}//end namespace SBL



#endif
