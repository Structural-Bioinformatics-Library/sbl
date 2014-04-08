#ifndef _SBL_GT_IO_TRIANGULATION_3_WITH_VMD_OUTPUT_HPP_
#define _SBL_GT_IO_TRIANGULATION_3_WITH_VMD_OUTPUT_HPP_

/** \file Triangulation_3_with_VMD_output.hpp
   \brief Enriched 3D Triangulation with VMD output.
   \author Tom Dreyfus
   \details 
   <b>Namespace</b>: GT\n

   <b>Dependency level</b>: 0\n

   <b>Dependency list</b>: None\n
 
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

namespace SBL
{

  namespace GT
  {

    //List of classes
    template <class Triangulation3>  class T_Triangulation_3_with_VMD_output;
    
    /**
       \addPackageComponent{Triangulations_extensions_3,
     
       \class T_Triangulation_3_with_VMD_output
     
       \brief Traits class defining VMD output for the simplices of a 3D Triangulation of CGAL.

       \tparam Triangulation3 A Model of the 3D Triangulation from the CGAL Library.
       }
    */
    template <class Triangulation3>
    class T_Triangulation_3_with_VMD_output : 
      public Triangulation3
    {

      //Types
      
    public:

      typedef T_Triangulation_3_with_VMD_output
      <Triangulation3>                                   Self;

      typedef Triangulation3                             Base;

      typedef typename Base::Vertex_handle               Vertex_handle;

      typedef typename Base::Edge                        Edge;

      typedef typename Base::Facet                       Facet;

      //! \name Attributes
      //! @{ 

    private:

      double   m_vmd_vertex_radius;
    
      unsigned m_vmd_vertex_resolution;

      double   m_vmd_edge_radius;

      //! @}
      //! \name Constructors
      //! @{

    public:

      inline T_Triangulation_3_with_VMD_output(void);

      template <class InputIterator>
      inline T_Triangulation_3_with_VMD_output(InputIterator begin, InputIterator end);

      //! @}
      //! \name Settings
      //! @{

    public:

      inline void set_vmd_vertex_radius(double vertex_radius);

      inline void set_vmd_vertex_resolution(unsigned vertex_resolution);

      inline void set_vmd_edge_radius(double edge_radius);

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

      //! @}

    };//end struct T_Triangulation_3_with_VMD_output

    //Implementation

    template<class Triangulation3>
    T_Triangulation_3_with_VMD_output<Triangulation3>::
    T_Triangulation_3_with_VMD_output(void)
      : Base(),
	m_vmd_vertex_radius(0.05),
	m_vmd_vertex_resolution(20),
	m_vmd_edge_radius(0.05)
    {
    }

    template<class Triangulation3>
    template <class InputIterator>
    T_Triangulation_3_with_VMD_output<Triangulation3>::
    T_Triangulation_3_with_VMD_output(InputIterator begin, InputIterator end)
      : Base(begin, end),
	m_vmd_vertex_radius(0.05),
	m_vmd_vertex_resolution(20),
	m_vmd_edge_radius(0.05)
    {
    }

    template<class Triangulation3>
    void
    T_Triangulation_3_with_VMD_output<Triangulation3>::
    set_vmd_vertex_radius(double vertex_radius)
    {
      this->m_vmd_vertex_radius = vertex_radius;
    }

    template<class Triangulation3>
    void
    T_Triangulation_3_with_VMD_output<Triangulation3>::
    set_vmd_vertex_resolution(unsigned vertex_resolution)
    {
      this->m_vmd_vertex_resolution = vertex_resolution;
    }

    template<class Triangulation3>
    void
    T_Triangulation_3_with_VMD_output<Triangulation3>::
    set_vmd_edge_radius(double edge_radius)
    {
      this->m_vmd_edge_radius = edge_radius;
    }

    template<class Triangulation3>
    std::ostream& 
    T_Triangulation_3_with_VMD_output<Triangulation3>::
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

    template<class Triangulation3>
    template<class InputIterator>
    std::ostream& 
    T_Triangulation_3_with_VMD_output<Triangulation3>::
    print_VMD_vertices(InputIterator begin, InputIterator end, std::ostream& out)const
    {
      for(InputIterator it = begin; it != end; it++)
	this->print_VMD_vertex(*it, out);
      return out;
    }

    template<class Triangulation3>
    std::ostream& 
    T_Triangulation_3_with_VMD_output<Triangulation3>::
    print_VMD_vertices(std::ostream& out)const
    {
      for(typename Base::Finite_vertices_iterator it = Base::finite_vertices_begin();
	  it != Base::finite_vertices_end(); it++)
	this->print_VMD_vertex(it, out);
      return out;
    }

    template<class Triangulation3>
    std::ostream& 
    T_Triangulation_3_with_VMD_output<Triangulation3>::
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

    template<class Triangulation3>
    template<class InputIterator>
    std::ostream& 
    T_Triangulation_3_with_VMD_output<Triangulation3>::
    print_VMD_edges(InputIterator begin, InputIterator end, std::ostream& out)const
    {
      for(InputIterator it = begin; it != end; it++)
	this->print_VMD_edge(*it, out);
      return out;
    }

    template<class Triangulation3>
    std::ostream& 
    T_Triangulation_3_with_VMD_output<Triangulation3>::
    print_VMD_edges(std::ostream& out)const
    {
      return this->print_VMD_edges(Base::finite_edges_begin(), Base::finite_edges_end(), out);
    }

    template<class Triangulation3>
    std::ostream& 
    T_Triangulation_3_with_VMD_output<Triangulation3>::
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

    template<class Triangulation3>
    template<class InputIterator>
    std::ostream& 
    T_Triangulation_3_with_VMD_output<Triangulation3>::
    print_VMD_facets(InputIterator begin, InputIterator end, std::ostream& out)const
    {
      for(InputIterator it = begin; it != end; it++)
	this->print_VMD_facet(*it, out);
      return out;
    }

    template<class Triangulation3>
    std::ostream& 
    T_Triangulation_3_with_VMD_output<Triangulation3>::
    print_VMD_facets(std::ostream& out)const
    {
      return this->print_VMD_facets(Base::finite_facets_begin(), Base::finite_facets_end(), out);
    }

  }//end namespace GT

}//end namespace SBL



#endif
