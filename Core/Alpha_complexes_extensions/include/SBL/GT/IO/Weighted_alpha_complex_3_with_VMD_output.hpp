#ifndef _SBL_GT_IO_WEIGHTED_ALPHA_COMPLEX_3_WITH_VMD_OUTPUT_HPP_
#define _SBL_GT_IO_WEIGHTED_ALPHA_COMPLEX_3_WITH_VMD_OUTPUT_HPP_

/** \file Weighted_alpha_complex_3_with_VMD_output.hpp
   \brief Enriched 3D Weighted alpha-complex with VMD output.
   \author Tom Dreyfus
   \details 
   <b>Namespace</b>: GT\n

   <b>Dependency level</b>: 4\n

   <b>Dependency list</b>:

   \li ABS-core/GT/Weighted_alpha_complex_extension_3.hpp
 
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

#ifndef _SBL_GT_WEIGHTED_ALPHA_COMPLEX_EXTENSION_3_HPP__
#include <SBL/GT/Weighted_alpha_complex_extension_3.hpp>
#endif

namespace SBL
{

  namespace GT
  {

    //List of classes
    template <class WeightedAlphaComplex3>  class T_Weighted_alpha_complex_3_with_VMD_output;
    
    /**
       \addPackageComponent{Alpha_complexes_extensions,
     
       \class T_Weighted_alpha_complex_3_with_VMD_output
     
       \brief Traits class defining VMD output for the simplices of a 3D Weighted alpha-complex of CGAL.

       \tparam WeightedAlphaComplex3 A Model of the 3D Weighted alpha-complex from the CGAL Library.
       }
    */
    template <class WeightedAlphaComplex3>
    class T_Weighted_alpha_complex_3_with_VMD_output : 
      public WeightedAlphaComplex3
    {

      //Types
      
    public:

      typedef T_Weighted_alpha_complex_3_with_VMD_output
      <WeightedAlphaComplex3>                            Self;

      typedef WeightedAlphaComplex3                      Base;

      typedef typename Base::Vertex_handle               Vertex_handle;

      typedef typename Base::Edge                        Edge;

      typedef typename Base::Facet                       Facet;

      typedef typename Base::Cell_handle                 Cell_handle;

      typedef typename Base::Classification_type         Classification_type;

      typedef typename Base::FT                          FT;

      typedef typename Base::Triangulation               Triangulation;

    private:

      typedef T_Delaunay_triangulation_extension_3<Self> Extension;

      typedef typename Extension::Get_dual_of_edge       Get_dual_of_edge;

      typedef typename Extension::Get_dual_of_facet      Get_dual_of_facet;

      //! \name Attributes
      //! @{ 

    private:
    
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

      inline T_Weighted_alpha_complex_3_with_VMD_output(const FT& alpha = 0.);

      inline T_Weighted_alpha_complex_3_with_VMD_output(Triangulation& T, const FT& alpha = 0.);

      template <class InputIterator>
      inline T_Weighted_alpha_complex_3_with_VMD_output(InputIterator begin, InputIterator end, 
							const FT& alpha = 0.);

      //! @}
      //! \name Settings
      //! @{

    public:

      inline void set_vmd_vertex_resolution(unsigned vertex_resolution);

      inline void set_vmd_edge_radius(double edge_radius);

      inline void set_vmd_Voronoi_vertex_radius(double Voronoi_vertex_radius);

      inline void set_vmd_Voronoi_vertex_resolution(unsigned Voronoi_vertex_resolution);

      inline void set_vmd_Voronoi_edge_radius(double Voronoi_edge_radius);

      inline void set_vmd_Voronoi_edge_infinite_factor(unsigned Voronoi_edge_infinite_factor);

      //! @}
      //! \name VMD
      //! @{

    public:

      inline std::ostream& print_VMD_vertex(Vertex_handle v, std::ostream& out)const;

      inline std::ostream& print_VMD_vertex(Vertex_handle v, Classification_type classification, std::ostream& out)const;

      template <class AlphaValue>
      inline std::ostream& print_VMD_vertex(Vertex_handle v, const AlphaValue& alpha, std::ostream& out)const;

      template <class InputIterator>
      inline std::ostream& print_VMD_vertices(InputIterator begin, InputIterator end,
					      Classification_type classification, std::ostream& out)const;

      template <class InputIterator>
      inline std::ostream& print_VMD_vertices(InputIterator begin, InputIterator end,
					      std::ostream& out)const;

      template <class InputIterator, class AlphaValue>
      inline std::ostream& print_VMD_vertices(InputIterator begin, InputIterator end,
					      const AlphaValue& alpha, std::ostream& out)const;

      inline std::ostream& print_VMD_vertices(std::ostream& out)const;

      inline std::ostream& print_VMD_vertices(Classification_type classification, std::ostream& out)const;

      template <class AlphaValue>
      inline std::ostream& print_VMD_vertices(const AlphaValue& alpha, std::ostream& out)const;

      inline std::ostream& print_VMD_edge(const Edge& e, std::ostream& out)const;

      inline std::ostream& print_VMD_edge(const Edge& e, Classification_type classification, std::ostream& out)const;

      template <class AlphaValue>
      inline std::ostream& print_VMD_edge(const Edge& e, const AlphaValue& alpha, std::ostream& out)const;

      template <class InputIterator>
      inline std::ostream& print_VMD_edges(InputIterator begin, InputIterator end,
					   std::ostream& out)const;

      template <class InputIterator>
      inline std::ostream& print_VMD_edges(InputIterator begin, InputIterator end,
					   Classification_type classification, std::ostream& out)const;

      template <class InputIterator, class AlphaValue>
      inline std::ostream& print_VMD_edges(InputIterator begin, InputIterator end,
					   const AlphaValue& alpha, std::ostream& out)const;

      inline std::ostream& print_VMD_edges(std::ostream& out)const;

      inline std::ostream& print_VMD_edges(Classification_type classification, std::ostream& out)const;

      template <class AlphaValue>
      inline std::ostream& print_VMD_edges(const AlphaValue& alpha, std::ostream& out)const;

      inline std::ostream& print_VMD_facet(const Facet& f, std::ostream& out)const;

      inline std::ostream& print_VMD_facet(const Facet& f, Classification_type classification, std::ostream& out)const;

      template <class AlphaValue>
      inline std::ostream& print_VMD_facet(const Facet& f, const AlphaValue& alpha, std::ostream& out)const;

      template <class InputIterator>
      inline std::ostream& print_VMD_facets(InputIterator begin, InputIterator end,
					    std::ostream& out)const;

      template <class InputIterator>
      inline std::ostream& print_VMD_facets(InputIterator begin, InputIterator end,
					    Classification_type classification, std::ostream& out)const;


      template <class InputIterator, class AlphaValue>
      inline std::ostream& print_VMD_facets(InputIterator begin, InputIterator end,
					    const AlphaValue& alpha, std::ostream& out)const;

      inline std::ostream& print_VMD_facets(std::ostream& out)const;

      inline std::ostream& print_VMD_facets(Classification_type classification, std::ostream& out)const;

      template <class AlphaValue>
      inline std::ostream& print_VMD_facets(const AlphaValue& alpha, std::ostream& out)const;

      inline std::ostream& print_VMD_Voronoi_vertex(Cell_handle c, std::ostream& out)const;

      inline std::ostream& print_VMD_Voronoi_vertex(Cell_handle c, Classification_type classification, std::ostream& out)const;

      template <class AlphaValue>
      inline std::ostream& print_VMD_Voronoi_vertex(Cell_handle c, const AlphaValue& alpha, std::ostream& out)const;

      template <class InputIterator>
      inline std::ostream& print_VMD_Voronoi_vertices(InputIterator begin, InputIterator end,
						      std::ostream& out)const;

      template <class InputIterator>
      inline std::ostream& print_VMD_Voronoi_vertices(InputIterator begin, InputIterator end,
						      Classification_type classification, std::ostream& out)const;

      template <class InputIterator, class AlphaValue>
      inline std::ostream& print_VMD_Voronoi_vertices(InputIterator begin, InputIterator end,
						      const AlphaValue& alpha, std::ostream& out)const;
    
      inline std::ostream& print_VMD_Voronoi_vertices(std::ostream& out)const;
    
      inline std::ostream& print_VMD_Voronoi_vertices(Classification_type classification, std::ostream& out)const;
    
      template <class AlphaValue>
      inline std::ostream& print_VMD_Voronoi_vertices(const AlphaValue& alpha, std::ostream& out)const;
    
      inline std::ostream& print_VMD_Voronoi_edge(const Facet& f, std::ostream& out)const;
    
      inline std::ostream& print_VMD_Voronoi_edge(const Facet& f, Classification_type classification, std::ostream& out)const;
    
      template <class AlphaValue>
      inline std::ostream& print_VMD_Voronoi_edge(const Facet& f, const AlphaValue& alpha, std::ostream& out)const;
    
      template <class InputIterator>
      inline std::ostream& print_VMD_Voronoi_edges(InputIterator begin, InputIterator end,
						   std::ostream& out)const;
    
      template <class InputIterator>
      inline std::ostream& print_VMD_Voronoi_edges(InputIterator begin, InputIterator end,
						   Classification_type classification, std::ostream& out)const;
    
      template <class InputIterator, class AlphaValue>
      inline std::ostream& print_VMD_Voronoi_edges(InputIterator begin, InputIterator end,
						   const AlphaValue& alpha, std::ostream& out)const;
    
      inline std::ostream& print_VMD_Voronoi_edges(std::ostream& out)const;
    
      inline std::ostream& print_VMD_Voronoi_edges(Classification_type classification, std::ostream& out)const;
    
      template <class AlphaValue>
      inline std::ostream& print_VMD_Voronoi_edges(const AlphaValue& alpha, std::ostream& out)const;
    
      inline std::ostream& print_VMD_Voronoi_facet(const Edge& e, std::ostream& out)const;
    
      inline std::ostream& print_VMD_Voronoi_facet(const Edge& e, Classification_type classification, std::ostream& out)const;
    
      template <class AlphaValue>
      inline std::ostream& print_VMD_Voronoi_facet(const Edge& e, const AlphaValue& alpha, std::ostream& out)const;
    
      template <class InputIterator>
      inline std::ostream& print_VMD_Voronoi_facets(InputIterator begin, InputIterator end,
						    std::ostream& out)const;
    
      template <class InputIterator>
      inline std::ostream& print_VMD_Voronoi_facets(InputIterator begin, InputIterator end,
						    Classification_type classification, std::ostream& out)const;
    
      template <class InputIterator, class AlphaValue>
      inline std::ostream& print_VMD_Voronoi_facets(InputIterator begin, InputIterator end,
						    const AlphaValue& alpha, std::ostream& out)const;
    
      inline std::ostream& print_VMD_Voronoi_facets(std::ostream& out)const;
    
      inline std::ostream& print_VMD_Voronoi_facets(Classification_type classification, std::ostream& out)const;
    
      template <class AlphaValue>
      inline std::ostream& print_VMD_Voronoi_facets(const AlphaValue& alpha, std::ostream& out)const;

      //! @}

    };//end struct T_Weighted_alpha_complex_3_with_VMD_output

    //Implementation

    template<class WeightedAlphaComplex3>
    T_Weighted_alpha_complex_3_with_VMD_output<WeightedAlphaComplex3>::
    T_Weighted_alpha_complex_3_with_VMD_output(const FT& alpha)
      : Base(alpha),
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

    template<class WeightedAlphaComplex3>
    T_Weighted_alpha_complex_3_with_VMD_output<WeightedAlphaComplex3>::
    T_Weighted_alpha_complex_3_with_VMD_output(Triangulation& T, const FT& alpha)
      : Base(T, alpha),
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

    template<class WeightedAlphaComplex3>
    template <class InputIterator>
    T_Weighted_alpha_complex_3_with_VMD_output<WeightedAlphaComplex3>::
    T_Weighted_alpha_complex_3_with_VMD_output(InputIterator begin, InputIterator end, const FT& alpha)
      : Base(begin, end, alpha),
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

    template<class WeightedAlphaComplex3>
    void
    T_Weighted_alpha_complex_3_with_VMD_output<WeightedAlphaComplex3>::
    set_vmd_vertex_resolution(unsigned vertex_resolution)
    {
      this->m_vmd_vertex_resolution = vertex_resolution;
    }

    template<class WeightedAlphaComplex3>
    void
    T_Weighted_alpha_complex_3_with_VMD_output<WeightedAlphaComplex3>::
    set_vmd_edge_radius(double edge_radius)
    {
      this->m_vmd_edge_radius = edge_radius;
    }

    template<class WeightedAlphaComplex3>
    void
    T_Weighted_alpha_complex_3_with_VMD_output<WeightedAlphaComplex3>::
    set_vmd_Voronoi_vertex_radius(double Voronoi_vertex_radius)
    {
      this->m_vmd_Voronoi_vertex_radius = Voronoi_vertex_radius;
    }

    template<class WeightedAlphaComplex3>
    void
    T_Weighted_alpha_complex_3_with_VMD_output<WeightedAlphaComplex3>::
    set_vmd_Voronoi_vertex_resolution(unsigned Voronoi_vertex_resolution)
    {
      this->m_vmd_Voronoi_vertex_resolution = Voronoi_vertex_resolution;
    }

    template<class WeightedAlphaComplex3>
    void
    T_Weighted_alpha_complex_3_with_VMD_output<WeightedAlphaComplex3>::
    set_vmd_Voronoi_edge_radius(double Voronoi_edge_radius)
    {
      this->m_vmd_Voronoi_edge_radius = Voronoi_edge_radius;
    }

    template<class WeightedAlphaComplex3>
    void
    T_Weighted_alpha_complex_3_with_VMD_output<WeightedAlphaComplex3>::
    set_vmd_Voronoi_edge_infinite_factor(unsigned Voronoi_edge_infinite_factor)
    {
      this->m_vmd_Voronoi_edge_infinite_factor = Voronoi_edge_infinite_factor;
    }

    template<class WeightedAlphaComplex3>
    std::ostream& 
    T_Weighted_alpha_complex_3_with_VMD_output<WeightedAlphaComplex3>::
    print_VMD_vertex(Vertex_handle v, std::ostream& out)const
    {
      assert(!Base::is_infinite(v));
      if(Base::classify(v) == Base::EXTERIOR)
	return out;

      double x = CGAL::to_double(v->point().point().x());
      double y = CGAL::to_double(v->point().point().y());
      double z = CGAL::to_double(v->point().point().z());
      double w = CGAL::sqrt(CGAL::to_double(v->point().weight()));
      out << "graphics top sphere {" << x << " " << y << " " << z 
	  << "} radius " << w
	  << " resolution " << this->m_vmd_vertex_resolution << std::endl;
      return out;
    }

    template<class WeightedAlphaComplex3>
    std::ostream& 
    T_Weighted_alpha_complex_3_with_VMD_output<WeightedAlphaComplex3>::
    print_VMD_vertex(Vertex_handle v, Classification_type classification, std::ostream& out)const
    {
      if(Base::classify(v) != classification)
	return out;

      double x = CGAL::to_double(v->point().point().x());
      double y = CGAL::to_double(v->point().point().y());
      double z = CGAL::to_double(v->point().point().z());
      double w = CGAL::sqrt(CGAL::to_double(v->point().weight()));
      out << "graphics top sphere {" << x << " " << y << " " << z 
	  << "} radius " << w
	  << " resolution " << this->m_vmd_vertex_resolution << std::endl;
      return out;
    }

    template<class WeightedAlphaComplex3>
    template<class AlphaValue>
    std::ostream& 
    T_Weighted_alpha_complex_3_with_VMD_output<WeightedAlphaComplex3>::
    print_VMD_vertex(Vertex_handle v, const AlphaValue& alpha, std::ostream& out)const
    {
      if(Base::classify(v) == Base::EXTERIOR)
	return out;
      if(Base::classify(v, alpha) != Base::INTERIOR)
	return out;

      double x = CGAL::to_double(v->point().point().x());
      double y = CGAL::to_double(v->point().point().y());
      double z = CGAL::to_double(v->point().point().z());
      double w = CGAL::sqrt(CGAL::to_double(v->point().weight()));
      out << "graphics top sphere {" << x << " " << y << " " << z 
	  << "} radius " << w
	  << " resolution " << this->m_vmd_vertex_resolution << std::endl;
      return out;
    }

    template<class WeightedAlphaComplex3>
    template<class InputIterator>
    std::ostream& 
    T_Weighted_alpha_complex_3_with_VMD_output<WeightedAlphaComplex3>::
    print_VMD_vertices(InputIterator begin, InputIterator end, std::ostream& out)const
    {
      for(InputIterator it = begin; it != end; it++)
	this->print_VMD_vertex(*it, out);
      return out;
    }

    template<class WeightedAlphaComplex3>
    template<class InputIterator>
    std::ostream& 
    T_Weighted_alpha_complex_3_with_VMD_output<WeightedAlphaComplex3>::
    print_VMD_vertices(InputIterator begin, InputIterator end, Classification_type classification, std::ostream& out)const
    {
      for(InputIterator it = begin; it != end; it++)
	this->print_VMD_vertex(*it, classification, out);
      return out;
    }

    template<class WeightedAlphaComplex3>
    template<class InputIterator, class AlphaValue>
    std::ostream& 
    T_Weighted_alpha_complex_3_with_VMD_output<WeightedAlphaComplex3>::
    print_VMD_vertices(InputIterator begin, InputIterator end, const AlphaValue& alpha, std::ostream& out)const
    {
      for(InputIterator it = begin; it != end; it++)
	this->print_VMD_vertex(*it, alpha, out);
      return out;
    }

    template<class WeightedAlphaComplex3>
    std::ostream& 
    T_Weighted_alpha_complex_3_with_VMD_output<WeightedAlphaComplex3>::
    print_VMD_vertices(std::ostream& out)const
    {
      for(typename Base::Finite_vertices_iterator it = Base::finite_vertices_begin();
	  it != Base::finite_vertices_end(); it++)
	this->print_VMD_vertex(it, out);
      return out;
    }

    template<class WeightedAlphaComplex3>
    std::ostream& 
    T_Weighted_alpha_complex_3_with_VMD_output<WeightedAlphaComplex3>::
    print_VMD_vertices(Classification_type classification, std::ostream& out)const
    {
      for(typename Base::Finite_vertices_iterator it = Base::finite_vertices_begin();
	  it != Base::finite_vertices_end(); it++)
	this->print_VMD_vertex(it, classification, out);
      return out;
    }

    template<class WeightedAlphaComplex3>
    template<class AlphaValue>
    std::ostream& 
    T_Weighted_alpha_complex_3_with_VMD_output<WeightedAlphaComplex3>::
    print_VMD_vertices(const AlphaValue& alpha, std::ostream& out)const
    {
      for(typename Base::Finite_vertices_iterator it = Base::finite_vertices_begin();
	  it != Base::finite_vertices_end(); it++)
	this->print_VMD_vertex(it, alpha, out);
      return out;
    }

    template<class WeightedAlphaComplex3>
    std::ostream& 
    T_Weighted_alpha_complex_3_with_VMD_output<WeightedAlphaComplex3>::
    print_VMD_edge(const Edge& e, std::ostream& out)const
    {
      if(Base::classify(e) == Base::EXTERIOR)
	return out;

      Vertex_handle v1 = e.first->vertex(e.second);
      Vertex_handle v2 = e.first->vertex(e.third);
      double x1 = CGAL::to_double(v1->point().point().x());
      double x2 = CGAL::to_double(v2->point().point().x());
      double y1 = CGAL::to_double(v1->point().point().y());
      double y2 = CGAL::to_double(v2->point().point().y());
      double z1 = CGAL::to_double(v1->point().point().z());
      double z2 = CGAL::to_double(v2->point().point().z());
      out << "graphics top cylinder {" 
	  << x1 << " " << y1 << " " << z1 << "} {" 
	  << x2 << " " << y2 << " " << z2 
	  << "} radius " << this->m_vmd_edge_radius << std::endl;
      return out;
    }

    template<class WeightedAlphaComplex3>
    std::ostream& 
    T_Weighted_alpha_complex_3_with_VMD_output<WeightedAlphaComplex3>::
    print_VMD_edge(const Edge& e, Classification_type classification, std::ostream& out)const
    {
      if(Base::classify(e) != classification)
	return out;

      Vertex_handle v1 = e.first->vertex(e.second);
      Vertex_handle v2 = e.first->vertex(e.third);
      double x1 = CGAL::to_double(v1->point().point().x());
      double x2 = CGAL::to_double(v2->point().point().x());
      double y1 = CGAL::to_double(v1->point().point().y());
      double y2 = CGAL::to_double(v2->point().point().y());
      double z1 = CGAL::to_double(v1->point().point().z());
      double z2 = CGAL::to_double(v2->point().point().z());
      out << "graphics top cylinder {" 
	  << x1 << " " << y1 << " " << z1 << "} {" 
	  << x2 << " " << y2 << " " << z2 
	  << "} radius " << this->m_vmd_edge_radius << std::endl;
      return out;
    }

    template<class WeightedAlphaComplex3>
    template <class AlphaValue>
    std::ostream& 
    T_Weighted_alpha_complex_3_with_VMD_output<WeightedAlphaComplex3>::
    print_VMD_edge(const Edge& e, const AlphaValue& alpha, std::ostream& out)const
    {
      if(Base::classify(e) == Base::EXTERIOR)
	return out;
      if(Base::classify(e, alpha) != Base::INTERIOR)
	return out;

      Vertex_handle v1 = e.first->vertex(e.second);
      Vertex_handle v2 = e.first->vertex(e.third);
      double x1 = CGAL::to_double(v1->point().point().x());
      double x2 = CGAL::to_double(v2->point().point().x());
      double y1 = CGAL::to_double(v1->point().point().y());
      double y2 = CGAL::to_double(v2->point().point().y());
      double z1 = CGAL::to_double(v1->point().point().z());
      double z2 = CGAL::to_double(v2->point().point().z());
      out << "graphics top cylinder {" 
	  << x1 << " " << y1 << " " << z1 << "} {" 
	  << x2 << " " << y2 << " " << z2 
	  << "} radius " << this->m_vmd_edge_radius << std::endl;
      return out;
    }

    template<class WeightedAlphaComplex3>
    template<class InputIterator>
    std::ostream& 
    T_Weighted_alpha_complex_3_with_VMD_output<WeightedAlphaComplex3>::
    print_VMD_edges(InputIterator begin, InputIterator end, std::ostream& out)const
    {
      for(InputIterator it = begin; it != end; it++)
	this->print_VMD_edge(*it, out);
      return out;
    }

    template<class WeightedAlphaComplex3>
    template<class InputIterator>
    std::ostream& 
    T_Weighted_alpha_complex_3_with_VMD_output<WeightedAlphaComplex3>::
    print_VMD_edges(InputIterator begin, InputIterator end, Classification_type classification, std::ostream& out)const
    {
      for(InputIterator it = begin; it != end; it++)
	this->print_VMD_edge(*it, classification, out);
      return out;
    }

    template<class WeightedAlphaComplex3>
    template<class InputIterator, class AlphaValue>
    std::ostream& 
    T_Weighted_alpha_complex_3_with_VMD_output<WeightedAlphaComplex3>::
    print_VMD_edges(InputIterator begin, InputIterator end, const AlphaValue& alpha, std::ostream& out)const
    {
      for(InputIterator it = begin; it != end; it++)
	this->print_VMD_edge(*it, alpha, out);
      return out;
    }

    template<class WeightedAlphaComplex3>
    std::ostream& 
    T_Weighted_alpha_complex_3_with_VMD_output<WeightedAlphaComplex3>::
    print_VMD_edges(std::ostream& out)const
    {
      return this->print_VMD_edges(Base::finite_edges_begin(), Base::finite_edges_end(), out);
    }

    template<class WeightedAlphaComplex3>
    std::ostream& 
    T_Weighted_alpha_complex_3_with_VMD_output<WeightedAlphaComplex3>::
    print_VMD_edges(Classification_type classification, std::ostream& out)const
    {
      return this->print_VMD_edges(Base::finite_edges_begin(), Base::finite_edges_end(), classification, out);
    }

    template<class WeightedAlphaComplex3>
    template <class AlphaValue>
    std::ostream& 
    T_Weighted_alpha_complex_3_with_VMD_output<WeightedAlphaComplex3>::
    print_VMD_edges(const AlphaValue& alpha, std::ostream& out)const
    {
      return this->print_VMD_edges(Base::finite_edges_begin(), Base::finite_edges_end(), alpha, out);
    }

    template<class WeightedAlphaComplex3>
    std::ostream& 
    T_Weighted_alpha_complex_3_with_VMD_output<WeightedAlphaComplex3>::
    print_VMD_facet(const Facet& f, std::ostream& out)const
    {
      if(Base::classify(f) == Base::EXTERIOR)
	return out;

      Vertex_handle v1 = f.first->vertex((f.second + 1) % 4);
      Vertex_handle v2 = f.first->vertex((f.second + 2) % 4);
      Vertex_handle v3 = f.first->vertex((f.second + 3) % 4);
      double x1 = CGAL::to_double(v1->point().point().x());
      double x2 = CGAL::to_double(v2->point().point().x());
      double x3 = CGAL::to_double(v3->point().point().x());
      double y1 = CGAL::to_double(v1->point().point().y());
      double y2 = CGAL::to_double(v2->point().point().y());
      double y3 = CGAL::to_double(v3->point().point().y());
      double z1 = CGAL::to_double(v1->point().point().z());
      double z2 = CGAL::to_double(v2->point().point().z());
      double z3 = CGAL::to_double(v3->point().point().z());
      out << "graphics top triangle {" 
	  << x1 << " " << y1 << " " << z1 << "} {" 
	  << x2 << " " << y2 << " " << z2 << "} {" 
	  << x3 << " " << y3 << " " << z3 << "}"  << std::endl;
      return out;
    }

    template<class WeightedAlphaComplex3>
    std::ostream& 
    T_Weighted_alpha_complex_3_with_VMD_output<WeightedAlphaComplex3>::
    print_VMD_facet(const Facet& f, Classification_type classification, std::ostream& out)const
    {
      if(Base::classify(f) != classification)
	return out;

      Vertex_handle v1 = f.first->vertex((f.second + 1) % 4);
      Vertex_handle v2 = f.first->vertex((f.second + 2) % 4);
      Vertex_handle v3 = f.first->vertex((f.second + 3) % 4);
      double x1 = CGAL::to_double(v1->point().point().x());
      double x2 = CGAL::to_double(v2->point().point().x());
      double x3 = CGAL::to_double(v3->point().point().x());
      double y1 = CGAL::to_double(v1->point().point().y());
      double y2 = CGAL::to_double(v2->point().point().y());
      double y3 = CGAL::to_double(v3->point().point().y());
      double z1 = CGAL::to_double(v1->point().point().z());
      double z2 = CGAL::to_double(v2->point().point().z());
      double z3 = CGAL::to_double(v3->point().point().z());
      out << "graphics top triangle {" 
	  << x1 << " " << y1 << " " << z1 << "} {" 
	  << x2 << " " << y2 << " " << z2 << "} {" 
	  << x3 << " " << y3 << " " << z3 << "}"  << std::endl;
      return out;
    }

    template<class WeightedAlphaComplex3>
    template <class AlphaValue>
    std::ostream& 
    T_Weighted_alpha_complex_3_with_VMD_output<WeightedAlphaComplex3>::
    print_VMD_facet(const Facet& f, const AlphaValue& alpha, std::ostream& out)const
    {
      if(Base::classify(f) == Base::EXTERIOR)
	return out;
      if(Base::classify(f, alpha) != Base::INTERIOR)
	return out;

      Vertex_handle v1 = f.first->vertex((f.second + 1) % 4);
      Vertex_handle v2 = f.first->vertex((f.second + 2) % 4);
      Vertex_handle v3 = f.first->vertex((f.second + 3) % 4);
      double x1 = CGAL::to_double(v1->point().point().x());
      double x2 = CGAL::to_double(v2->point().point().x());
      double x3 = CGAL::to_double(v3->point().point().x());
      double y1 = CGAL::to_double(v1->point().point().y());
      double y2 = CGAL::to_double(v2->point().point().y());
      double y3 = CGAL::to_double(v3->point().point().y());
      double z1 = CGAL::to_double(v1->point().point().z());
      double z2 = CGAL::to_double(v2->point().point().z());
      double z3 = CGAL::to_double(v3->point().point().z());
      out << "graphics top triangle {" 
	  << x1 << " " << y1 << " " << z1 << "} {" 
	  << x2 << " " << y2 << " " << z2 << "} {" 
	  << x3 << " " << y3 << " " << z3 << "}"  << std::endl;
      return out;
    }

    template<class WeightedAlphaComplex3>
    template<class InputIterator>
    std::ostream& 
    T_Weighted_alpha_complex_3_with_VMD_output<WeightedAlphaComplex3>::
    print_VMD_facets(InputIterator begin, InputIterator end, std::ostream& out)const
    {
      for(InputIterator it = begin; it != end; it++)
	this->print_VMD_facet(*it, out);
      return out;
    }

    template<class WeightedAlphaComplex3>
    template<class InputIterator>
    std::ostream& 
    T_Weighted_alpha_complex_3_with_VMD_output<WeightedAlphaComplex3>::
    print_VMD_facets(InputIterator begin, InputIterator end, Classification_type classification, std::ostream& out)const
    {
      for(InputIterator it = begin; it != end; it++)
	this->print_VMD_facet(*it, classification, out);
      return out;
    }

    template<class WeightedAlphaComplex3>
    template<class InputIterator, class AlphaValue>
    std::ostream& 
    T_Weighted_alpha_complex_3_with_VMD_output<WeightedAlphaComplex3>::
    print_VMD_facets(InputIterator begin, InputIterator end, const AlphaValue& alpha, std::ostream& out)const
    {
      for(InputIterator it = begin; it != end; it++)
	this->print_VMD_facet(*it, alpha, out);
      return out;
    }

    template<class WeightedAlphaComplex3>
    std::ostream& 
    T_Weighted_alpha_complex_3_with_VMD_output<WeightedAlphaComplex3>::
    print_VMD_facets(std::ostream& out)const
    {
      return this->print_VMD_facets(Base::finite_facets_begin(), Base::finite_facets_end(), out);
    }

    template<class WeightedAlphaComplex3>
    std::ostream& 
    T_Weighted_alpha_complex_3_with_VMD_output<WeightedAlphaComplex3>::
    print_VMD_facets(Classification_type classification, std::ostream& out)const
    {
      return this->print_VMD_facets(Base::finite_facets_begin(), Base::finite_facets_end(), classification, out);
    }

    template<class WeightedAlphaComplex3>
    template<class AlphaValue>
    std::ostream& 
    T_Weighted_alpha_complex_3_with_VMD_output<WeightedAlphaComplex3>::
    print_VMD_facets(const AlphaValue& alpha, std::ostream& out)const
    {
      return this->print_VMD_facets(Base::finite_facets_begin(), Base::finite_facets_end(), alpha, out);
    }

    template<class WeightedAlphaComplex3>
    std::ostream& 
    T_Weighted_alpha_complex_3_with_VMD_output<WeightedAlphaComplex3>::
    print_VMD_Voronoi_vertex(Cell_handle c, std::ostream& out)const
    {
      if(Base::classify(c) == Base::EXTERIOR)
	return out;

      double x = CGAL::to_double(Base::dual(c).x());
      double y = CGAL::to_double(Base::dual(c).y());
      double z = CGAL::to_double(Base::dual(c).z());
      out << "graphics top sphere {" << x << " " << y << " " << z 
	  << "} radius " << this->m_vmd_Voronoi_vertex_radius
	  << " resolution " << this->m_vmd_Voronoi_vertex_resolution << std::endl;
      return out;
    }

    template<class WeightedAlphaComplex3>
    std::ostream& 
    T_Weighted_alpha_complex_3_with_VMD_output<WeightedAlphaComplex3>::
    print_VMD_Voronoi_vertex(Cell_handle c, Classification_type classification, std::ostream& out)const
    {
      if(Base::classify(c) != classification)
	return out;

      double x = CGAL::to_double(Base::dual(c).x());
      double y = CGAL::to_double(Base::dual(c).y());
      double z = CGAL::to_double(Base::dual(c).z());
      out << "graphics top sphere {" << x << " " << y << " " << z 
	  << "} radius " << this->m_vmd_Voronoi_vertex_radius
	  << " resolution " << this->m_vmd_Voronoi_vertex_resolution << std::endl;
      return out;
    }

    template<class WeightedAlphaComplex3>
    template<class AlphaValue>
    std::ostream& 
    T_Weighted_alpha_complex_3_with_VMD_output<WeightedAlphaComplex3>::
    print_VMD_Voronoi_vertex(Cell_handle c, const AlphaValue& alpha, std::ostream& out)const
    {
      if(Base::classify(c) == Base::EXTERIOR)
	return out;
      if(Base::classify(c, alpha) != Base::INTERIOR)
	return out;

      double x = CGAL::to_double(Base::dual(c).x());
      double y = CGAL::to_double(Base::dual(c).y());
      double z = CGAL::to_double(Base::dual(c).z());
      out << "graphics top sphere {" << x << " " << y << " " << z 
	  << "} radius " << this->m_vmd_Voronoi_vertex_radius
	  << " resolution " << this->m_vmd_Voronoi_vertex_resolution << std::endl;
      return out;
    }

    template<class WeightedAlphaComplex3>
    template <class InputIterator>
    std::ostream& 
    T_Weighted_alpha_complex_3_with_VMD_output<WeightedAlphaComplex3>::
    print_VMD_Voronoi_vertices(InputIterator begin, InputIterator end,
			       std::ostream& out)const
    {
      for(InputIterator it = begin; it != end; it++)
	this->print_VMD_Voronoi_vertex(*it, out);
      return out;
    }

    template<class WeightedAlphaComplex3>
    template <class InputIterator>
    std::ostream& 
    T_Weighted_alpha_complex_3_with_VMD_output<WeightedAlphaComplex3>::
    print_VMD_Voronoi_vertices(InputIterator begin, InputIterator end,
			       Classification_type classification,
			       std::ostream& out)const
    {
      for(InputIterator it = begin; it != end; it++)
	this->print_VMD_Voronoi_vertex(*it, classification, out);
      return out;
    }

    template<class WeightedAlphaComplex3>
    template <class InputIterator, class AlphaValue>
    std::ostream& 
    T_Weighted_alpha_complex_3_with_VMD_output<WeightedAlphaComplex3>::
    print_VMD_Voronoi_vertices(InputIterator begin, InputIterator end,
			       const AlphaValue& alpha,
			       std::ostream& out)const
    {
      for(InputIterator it = begin; it != end; it++)
	this->print_VMD_Voronoi_vertex(*it, alpha, out);
      return out;
    }

    template<class WeightedAlphaComplex3>
    std::ostream& 
    T_Weighted_alpha_complex_3_with_VMD_output<WeightedAlphaComplex3>::
    print_VMD_Voronoi_vertices(std::ostream& out)const
    {
      for(typename Base::Finite_cells_iterator it = Base::finite_cells_begin();
	  it != Base::finite_cells_end(); it++)
	this->print_VMD_Voronoi_vertex(it, out);
      return out;
    }

    template<class WeightedAlphaComplex3>
    std::ostream& 
    T_Weighted_alpha_complex_3_with_VMD_output<WeightedAlphaComplex3>::
    print_VMD_Voronoi_vertices(Classification_type classification, std::ostream& out)const
    {
      for(typename Base::Finite_cells_iterator it = Base::finite_cells_begin();
	  it != Base::finite_cells_end(); it++)
	this->print_VMD_Voronoi_vertex(it, classification, out);
      return out;
    }

    template<class WeightedAlphaComplex3>
    template <class AlphaValue>
    std::ostream& 
    T_Weighted_alpha_complex_3_with_VMD_output<WeightedAlphaComplex3>::
    print_VMD_Voronoi_vertices(const AlphaValue& alpha, std::ostream& out)const
    {
      for(typename Base::Finite_cells_iterator it = Base::finite_cells_begin();
	  it != Base::finite_cells_end(); it++)
	this->print_VMD_Voronoi_vertex(it, alpha, out);
      return out;
    }
    
    template<class WeightedAlphaComplex3>
    std::ostream& 
    T_Weighted_alpha_complex_3_with_VMD_output<WeightedAlphaComplex3>::
    print_VMD_Voronoi_edge(const Facet& f, std::ostream& out)const
    {
      if(Base::classify(f) == Base::EXTERIOR)
	return out;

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
    
    template<class WeightedAlphaComplex3>
    std::ostream& 
    T_Weighted_alpha_complex_3_with_VMD_output<WeightedAlphaComplex3>::
    print_VMD_Voronoi_edge(const Facet& f, Classification_type classification, std::ostream& out)const
    {
      if(Base::classify(f) != classification)
	return out;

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
    
    template<class WeightedAlphaComplex3>
    template <class AlphaValue>
    std::ostream& 
    T_Weighted_alpha_complex_3_with_VMD_output<WeightedAlphaComplex3>::
    print_VMD_Voronoi_edge(const Facet& f, const AlphaValue& alpha, std::ostream& out)const
    {
      if(Base::classify(f) == Base::EXTERIOR)
	return out;
      if(Base::classify(f, alpha) != Base::INTERIOR)
	return out;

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
    
    template<class WeightedAlphaComplex3>
    template <class InputIterator>
    std::ostream& 
    T_Weighted_alpha_complex_3_with_VMD_output<WeightedAlphaComplex3>::
    print_VMD_Voronoi_edges(InputIterator begin, InputIterator end,
			    std::ostream& out)const
    {
      for(InputIterator it = begin; it != end; it++)
	this->print_VMD_Voronoi_edge(*it, out);
      return out;
    }
        
    template<class WeightedAlphaComplex3>
    template <class InputIterator>
    std::ostream& 
    T_Weighted_alpha_complex_3_with_VMD_output<WeightedAlphaComplex3>::
    print_VMD_Voronoi_edges(InputIterator begin, InputIterator end,
			    Classification_type classification, std::ostream& out)const
    {
      for(InputIterator it = begin; it != end; it++)
	this->print_VMD_Voronoi_edge(*it, classification, out);
      return out;
    }    
        
    template<class WeightedAlphaComplex3>
    template <class InputIterator, class AlphaValue>
    std::ostream& 
    T_Weighted_alpha_complex_3_with_VMD_output<WeightedAlphaComplex3>::
    print_VMD_Voronoi_edges(InputIterator begin, InputIterator end,
			    const AlphaValue& alpha, std::ostream& out)const
    {
      for(InputIterator it = begin; it != end; it++)
	this->print_VMD_Voronoi_edge(*it, alpha, out);
      return out;
    }    

    template<class WeightedAlphaComplex3>
    std::ostream& 
    T_Weighted_alpha_complex_3_with_VMD_output<WeightedAlphaComplex3>::
    print_VMD_Voronoi_edges(std::ostream& out)const
    {
      return this->print_VMD_Voronoi_edges(Base::finite_facets_begin(), Base::finite_facets_end(), out);
    }    

    template<class WeightedAlphaComplex3>
    std::ostream& 
    T_Weighted_alpha_complex_3_with_VMD_output<WeightedAlphaComplex3>::
    print_VMD_Voronoi_edges(Classification_type classification, std::ostream& out)const
    {
      return this->print_VMD_Voronoi_edges(Base::finite_facets_begin(), Base::finite_facets_end(),
					   classification, out);
    }    

    template<class WeightedAlphaComplex3>
    template<class AlphaValue>
    std::ostream& 
    T_Weighted_alpha_complex_3_with_VMD_output<WeightedAlphaComplex3>::
    print_VMD_Voronoi_edges(const AlphaValue& alpha, std::ostream& out)const
    {
      return this->print_VMD_Voronoi_edges(Base::finite_facets_begin(), Base::finite_facets_end(),
					   alpha, out);
    }    

    template<class WeightedAlphaComplex3>
    std::ostream& 
    T_Weighted_alpha_complex_3_with_VMD_output<WeightedAlphaComplex3>::
    print_VMD_Voronoi_facet(const Edge& e, std::ostream& out)const
    {
      if(Base::classify(e) == Base::EXTERIOR)
	return out;

      std::list<typename Extension::Point_3> lpoints;
      bool is_infinite;
      this->m_get_dual_of_edge(e, is_infinite, std::back_inserter(lpoints));

      if(is_infinite)
	{
	  typename std::list<typename Extension::Point_3>::iterator pos = lpoints.begin();
	  pos++;
	  typename WeightedAlphaComplex3::Cell_circulator it = this->incident_cells(e);
	  it++;
	  typename WeightedAlphaComplex3::Cell_circulator end = this->incident_cells(e);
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
	    
	      typename WeightedAlphaComplex3::Cell_circulator 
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

    template<class WeightedAlphaComplex3>
    std::ostream& 
    T_Weighted_alpha_complex_3_with_VMD_output<WeightedAlphaComplex3>::
    print_VMD_Voronoi_facet(const Edge& e, Classification_type classification, std::ostream& out)const
    {
      if(Base::classify(e) != classification)
	return out;

      std::list<typename Extension::Point_3> lpoints;
      bool is_infinite;
      this->m_get_dual_of_edge(e, is_infinite, std::back_inserter(lpoints));

      if(is_infinite)
	{
	  typename std::list<typename Extension::Point_3>::iterator pos = lpoints.begin();
	  pos++;
	  typename WeightedAlphaComplex3::Cell_circulator it = this->incident_cells(e);
	  it++;
	  typename WeightedAlphaComplex3::Cell_circulator end = this->incident_cells(e);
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
	    
	      typename WeightedAlphaComplex3::Cell_circulator 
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

    template<class WeightedAlphaComplex3>
    template<class AlphaValue>
    std::ostream& 
    T_Weighted_alpha_complex_3_with_VMD_output<WeightedAlphaComplex3>::
    print_VMD_Voronoi_facet(const Edge& e, const AlphaValue& alpha, std::ostream& out)const
    {
      if(Base::classify(e, alpha) != Base::INTERIOR)
	return out;
      else
	return this->print_VMD_Voronoi_facet(e, out);
    }
    
    template<class WeightedAlphaComplex3>
    template <class InputIterator>
    std::ostream& 
    T_Weighted_alpha_complex_3_with_VMD_output<WeightedAlphaComplex3>::
    print_VMD_Voronoi_facets(InputIterator begin, InputIterator end,
			     std::ostream& out)const
    {
      for(InputIterator it = begin; it != end; it++)
	this->print_VMD_Voronoi_facet(*it, out);
      return out;
    }

    template<class WeightedAlphaComplex3>
    template <class InputIterator>
    std::ostream& 
    T_Weighted_alpha_complex_3_with_VMD_output<WeightedAlphaComplex3>::
    print_VMD_Voronoi_facets(InputIterator begin, InputIterator end,
			     Classification_type classification, std::ostream& out)const
    {
      for(InputIterator it = begin; it != end; it++)
	this->print_VMD_Voronoi_facet(*it, classification, out);
      return out;
    }

    template<class WeightedAlphaComplex3>
    template <class InputIterator, class AlphaValue>
    std::ostream& 
    T_Weighted_alpha_complex_3_with_VMD_output<WeightedAlphaComplex3>::
    print_VMD_Voronoi_facets(InputIterator begin, InputIterator end,
			     const AlphaValue& alpha, std::ostream& out)const
    {
      for(InputIterator it = begin; it != end; it++)
	this->print_VMD_Voronoi_facet(*it, alpha, out);
      return out;
    }
  
    template<class WeightedAlphaComplex3>
    std::ostream& 
    T_Weighted_alpha_complex_3_with_VMD_output<WeightedAlphaComplex3>::
    print_VMD_Voronoi_facets(std::ostream& out)const
    {
      return this->print_VMD_Voronoi_facets(Base::finite_edges_begin(), Base::finite_edges_end(), out);
    }
  
    template<class WeightedAlphaComplex3>
    std::ostream& 
    T_Weighted_alpha_complex_3_with_VMD_output<WeightedAlphaComplex3>::
    print_VMD_Voronoi_facets(Classification_type classification, std::ostream& out)const
    {
      return this->print_VMD_Voronoi_facets(Base::finite_edges_begin(), Base::finite_edges_end(), 
					    classification, out);
    }
  
    template<class WeightedAlphaComplex3>
    template<class AlphaValue>
    std::ostream& 
    T_Weighted_alpha_complex_3_with_VMD_output<WeightedAlphaComplex3>::
    print_VMD_Voronoi_facets(const AlphaValue& alpha, std::ostream& out)const
    {
      return this->print_VMD_Voronoi_facets(Base::finite_edges_begin(), Base::finite_edges_end(), 
					    alpha, out);
    }

  }//end namespace GT

}//end namespace SBL



#endif
