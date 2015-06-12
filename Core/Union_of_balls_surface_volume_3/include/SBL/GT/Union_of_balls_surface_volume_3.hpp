// Copyright (c) 2008-2014 Inria Sophia Antipolis - Méditerranée (France).
// All rights reserved.
//
// This file is part of the STRUCTURAL BIOINFORMATICS LIBRARY (SBL, see http://sbl.inria.fr).
// Inria freely grants, for the duration of the copyright, the worldwide non-exclusive right
// to use this file for non-commercial research purposes only.
// This file remains at your institution and is not published, distributed, 
// or otherwise transferred or made available to other than institution employees
// and students involved in research under your supervision.
//
// NO COMMERCIAL USE, EXPLOITATION NOR DISTRIBUTION IS AUTHORIZED BY THIS LICENSE. 
// PLEASE CONTACT Inria IF SUCH USE IS DESIRED (sbl-contact@inria.fr).
//
// This file is provided "as is" and user undertakes to use the file on its own and entire liability. 
// Any express or implied warranties, including, but not limited to, the implied warranties of merchantability 
// and fitness for a particular purpose are disclaimed.
//
// You should have received a copy of the license along with SBL (see LICENSE.txt). 
// If not, see <http://sbl.inria.fr/license>
//
// Author(s)     : Frédéric Cazals
//                 Tom Dreyfus
//                 Sébastien Loriot
// Contact       : sbl-contact@inria.fr
//                
//                
#ifndef _SBL_GT_UNION_OF_BALLS_SURFACE_VOLUME_3_HPP_
#define _SBL_GT_UNION_OF_BALLS_SURFACE_VOLUME_3_HPP_

#define CAVITY_DONE 0

/** \file Union_of_balls_surface_volume_3.hpp
    \brief Volume for the boundary of the union of 3D balls with a half-edge data structure for CGAL.
    \author Tom Dreyfus
    \details 
    <b>Namespace</b>: GT\n

    <b>Dependency level</b>: 1\n
 
    <b>Dependency list</b> :
 
    <b>External Dependency list</b> : 

    \li CGAL
    
*/

#ifndef _STL_MAP_H_
#define _STL_MAP_H_
#include <map>
#endif

#ifndef _CGAL_SPHERICAL_KERNEL_3_H_
#define _CGAL_SPHERICAL_KERNEL_3_H_
#include <CGAL/Spherical_kernel_3.h>
#endif

#ifndef _CGAL_ALGEBRAIC_KERNEL_FOR_SPHERES_2_3_H_
#define _CGAL_ALGEBRAIC_KERNEL_FOR_SPHERES_2_3_H_
#include <CGAL/Algebraic_kernel_for_spheres_2_3.h>
#endif

#ifndef _SBL_GT_UNION_OF_BALLS_BOUNDARY_3_DATA_STRUCTURE_HPP_
#include <SBL/GT/Union_of_balls_boundary_3_data_structure.hpp>
#endif

#ifndef _SBL_GT_UNION_OF_BALLS_BOUNDARY_3_BUILDER_HPP_
#include <SBL/GT/Union_of_balls_boundary_3_builder.hpp>
#endif

#ifndef _SBL_GT_UNION_OF_BALLS_BOUNDARY_AREA_FACE_3_HPP_
#include <SBL/GT/Union_of_balls_boundary_area_face_3.hpp>
#endif

#ifndef _SBL_GT_ALPHA_COMPLEX_3_EDGE_DUAL_RESTRICTION_HPP_
#include <SBL/GT/Alpha_complex_3_edge_dual_restriction.hpp>
#endif

namespace SBL
{

  namespace GT
  {
    
    //List of classes
    template <class AlphaComplex3, class SphericalKernel3, class UnionOfBallsBoundary3> 
    class T_Union_of_balls_surface_volume_3;      


    /**
       \sbl_add_package_main_class{Union_of_balls_surface_volume_3, T_Union_of_balls_surface_volume_3,
       Algorithm computing the surface area and the volume of the union of 3D balls,
       
       \details Algorithm computing the surface area and the volume of the union of 3D balls

       \tparam AlphaComplex3 Alpha-complex of the input spheres

       \tparam SphericalKernel3 Geometric kernel for computations over a sphere

       \tparam UnionOfBallsBoundary3 Representation of the boundary of a union of spheres

       }
    */
    template<class AlphaComplex3, 
	     class SphericalKernel3 = 
	     CGAL::Spherical_kernel_3<typename AlphaComplex3::Geom_traits::Kernel,
				      CGAL::Algebraic_kernel_for_spheres_2_3<typename AlphaComplex3::FT> >,
	     class UnionOfBallsBoundary3 = T_Union_of_balls_boundary_3_data_structure<AlphaComplex3> > 
    class T_Union_of_balls_surface_volume_3
    {
      
    public:
      
      typedef T_Union_of_balls_surface_volume_3
      <AlphaComplex3, SphericalKernel3, UnionOfBallsBoundary3>     Self;

      typedef UnionOfBallsBoundary3                                Union_of_balls_boundary_3;

      typedef typename AlphaComplex3::Geom_traits::Kernel          Input_kernel;

      typedef CGAL::Simple_cartesian<CGAL::Interval_nt<false> >    Output_kernel;

      typedef typename Output_kernel::FT                           FT_output;

      typedef typename Input_kernel::FT                            FT_input;

      typedef typename AlphaComplex3::Vertex_handle                Vertex_handle;

    private:

      typedef typename UnionOfBallsBoundary3::Face_handle          Face_handle;

      typedef typename std::vector<FT_output>                      FT_output_vector;

      typedef typename std::multimap<Face_handle, FT_output>       Face_to_FT_output_map;

      typedef typename std::multimap<typename T_Triangulation_extension_3<AlphaComplex3>::Vertex_handle_with_order,
				     FT_output>     Vertex_to_FT_output_map;

      typedef T_Union_of_balls_boundary_3_builder
      <UnionOfBallsBoundary3>                                      Boundary_builder;

      typedef T_Union_of_balls_boundary_area_face_3<UnionOfBallsBoundary3,
						    SphericalKernel3,
						    Output_kernel>          Exposed_face_area;

      typedef T_Alpha_complex_3_edge_dual_restriction
      <AlphaComplex3, SphericalKernel3, Output_kernel>             Edge_dual_restriction;

      typedef T_Converter_geometric_objects_3_to_interval
      <Output_kernel>                                              Converter_traits;

      typedef typename Converter_traits::Point_3_converter         Point_converter;

      typedef typename Converter_traits::FT_converter              FT_converter;

      //! \name Attributes
      //! @{

    private:

      UnionOfBallsBoundary3*       m_boundary;

      Boundary_builder             m_boundary_builder;

      bool                         m_is_internal_boundary;

      FT_output                    m_total_volume;

      FT_output_vector             m_volumes;

      Vertex_to_FT_output_map      m_volumes_per_vertex;

      FT_output                    m_total_area;

      FT_output_vector             m_areas;

      Vertex_to_FT_output_map      m_areas_per_vertex;

      Face_to_FT_output_map        m_areas_per_face;

      Exposed_face_area*           m_exposed_face_area;

      std::set<typename T_Triangulation_extension_3<AlphaComplex3>::Vertex_handle_with_order>  m_exposed_vertices_set;

      std::vector<bool>            m_exposed_vertices_by_index;

      FT_converter                 m_ft_converter;

      Point_converter              m_point_converter;

      //! @}
      //! \name Construction
      //! @{

    public:

      //Compute the volume from the boundary
      inline T_Union_of_balls_surface_volume_3(UnionOfBallsBoundary3& boundary);

      //Compute the volume from the alpha-complex
      inline T_Union_of_balls_surface_volume_3(AlphaComplex3& alpha_complex);

      //Compute the volume from a range of spheres
      template <class InputIterator>
      inline T_Union_of_balls_surface_volume_3(InputIterator begin, InputIterator end, const FT_input& alpha = 0.);

      inline ~T_Union_of_balls_surface_volume_3(void);

      //! @}
      //! \name Accessors
      //! @{

    public:

      inline const AlphaComplex3& get_alpha_complex(void)const;

      inline unsigned get_number_of_finite_vertices(void)const;

      inline const UnionOfBallsBoundary3& get_boundary(void)const;

      inline UnionOfBallsBoundary3& get_boundary(void);

      //return the volume of the union of balls.
      inline FT_output volume(void)const;

      //return the volume of the restriction of the ith input ball.
      inline FT_output volume(unsigned i)const;

      //return the volume of the restriction of vertex v in the alpha-complex.
      inline FT_output volume(Vertex_handle v)const;

      //return the area of the surface of the union of balls.
      inline FT_output area(void)const;

      //return the area of a face of the boundary of union of balls.
      inline FT_output area(Face_handle f)const;

      //return the area of the exposed surface of the ith input ball.
      inline FT_output area(unsigned i)const;

      //return the area of the exposed surface of vertex v in the alpha-complex.
      inline FT_output area(Vertex_handle v)const;

      inline bool is_buried(unsigned i)const;

      inline bool is_buried(Vertex_handle v)const;

      //! @}
      //! \name Cavities
      //! @{

    public:

      inline unsigned get_number_of_cavities(void)const;

      inline FT_output get_area_of_cavity(unsigned i)const;

      //! @}
      //! \name Build Volumes
      //! @{

    private:

      inline FT_output build_volume_from_spherical_cap(Face_handle face, const FT_output& area)const;

      inline void build_volumes_from_spherical_caps(void);

      inline FT_output build_volume_from_restriction(Vertex_handle u, Vertex_handle v, 
						     const FT_output& area)const;

      inline void build_volumes_from_restrictions(void);

      inline void build_volumes(void);
      
      //! @}

    };//end class T_Union_of_balls_surface_volume_3

    //Implementation

    template <class AlphaComplex3, class SphericalKernel3, class UnionOfBallsBoundary3> 
    T_Union_of_balls_surface_volume_3<AlphaComplex3, SphericalKernel3, UnionOfBallsBoundary3>::
    T_Union_of_balls_surface_volume_3(UnionOfBallsBoundary3& boundary)
      : m_boundary(&boundary),
	m_is_internal_boundary(false)
    {
      CGAL::Protect_FPU_rounding<true> protector(CGAL_FE_TONEAREST);
      this->m_exposed_face_area = new Exposed_face_area(*this->m_boundary);
      this->build_volumes();
    }

    template <class AlphaComplex3, class SphericalKernel3, class UnionOfBallsBoundary3> 
    T_Union_of_balls_surface_volume_3<AlphaComplex3, SphericalKernel3, UnionOfBallsBoundary3>::
    T_Union_of_balls_surface_volume_3(AlphaComplex3& alpha_complex)
      : m_boundary(new UnionOfBallsBoundary3()),
	m_is_internal_boundary(true)
    {
      CGAL::Protect_FPU_rounding<true> protector(CGAL_FE_TONEAREST);
      this->m_boundary_builder(*this->m_boundary, alpha_complex);
      this->m_exposed_face_area = new Exposed_face_area(*this->m_boundary);
      this->build_volumes();
    }

    template <class AlphaComplex3, class SphericalKernel3, class UnionOfBallsBoundary3> 
    template <class InputIterator> 
    T_Union_of_balls_surface_volume_3<AlphaComplex3, SphericalKernel3, UnionOfBallsBoundary3>::
    T_Union_of_balls_surface_volume_3(InputIterator begin, InputIterator end, const FT_input& alpha)
      : m_boundary(new UnionOfBallsBoundary3()),
	m_is_internal_boundary(true)
    {
      CGAL::Protect_FPU_rounding<true> protector(CGAL_FE_TONEAREST);
      this->m_boundary_builder(*this->m_boundary, begin, end, alpha);
      this->m_exposed_face_area = new Exposed_face_area(*this->m_boundary);
      this->build_volumes();
    }

    template <class AlphaComplex3, class SphericalKernel3, class UnionOfBallsBoundary3> 
    T_Union_of_balls_surface_volume_3<AlphaComplex3, SphericalKernel3, UnionOfBallsBoundary3>::
    ~T_Union_of_balls_surface_volume_3(void)
    {
      if(this->m_is_internal_boundary)
	delete this->m_boundary;
      delete this->m_exposed_face_area;
    }

    template <class AlphaComplex3, class SphericalKernel3, class UnionOfBallsBoundary3> 
    const AlphaComplex3&
    T_Union_of_balls_surface_volume_3<AlphaComplex3, SphericalKernel3, UnionOfBallsBoundary3>::
    get_alpha_complex(void)const
    {
      return this->m_boundary->get_alpha_complex();
    }

    template <class AlphaComplex3, class SphericalKernel3, class UnionOfBallsBoundary3> 
    unsigned
    T_Union_of_balls_surface_volume_3<AlphaComplex3, SphericalKernel3, UnionOfBallsBoundary3>::
    get_number_of_finite_vertices(void)const
    {
      return this->get_alpha_complex().number_of_vertices();
    }

    template <class AlphaComplex3, class SphericalKernel3, class UnionOfBallsBoundary3> 
    const UnionOfBallsBoundary3&
    T_Union_of_balls_surface_volume_3<AlphaComplex3, SphericalKernel3, UnionOfBallsBoundary3>::
    get_boundary(void)const
    {
      return *this->m_boundary;
    }

    template <class AlphaComplex3, class SphericalKernel3, class UnionOfBallsBoundary3> 
    UnionOfBallsBoundary3&
    T_Union_of_balls_surface_volume_3<AlphaComplex3, SphericalKernel3, UnionOfBallsBoundary3>::
    get_boundary(void)
    {
      return *this->m_boundary;
    }

    template <class AlphaComplex3, class SphericalKernel3, class UnionOfBallsBoundary3> 
    typename
    T_Union_of_balls_surface_volume_3<AlphaComplex3, SphericalKernel3, UnionOfBallsBoundary3>::
    FT_output
    T_Union_of_balls_surface_volume_3<AlphaComplex3, SphericalKernel3, UnionOfBallsBoundary3>::
    volume(void)const
    {
      return this->m_total_volume;
    }

    template <class AlphaComplex3, class SphericalKernel3, class UnionOfBallsBoundary3> 
    typename
    T_Union_of_balls_surface_volume_3<AlphaComplex3, SphericalKernel3, UnionOfBallsBoundary3>::
    FT_output
    T_Union_of_balls_surface_volume_3<AlphaComplex3, SphericalKernel3, UnionOfBallsBoundary3>::
    volume(unsigned i)const
    {
      assert(i < this->m_volumes.size());
      return this->m_volumes[i];
    }

    template <class AlphaComplex3, class SphericalKernel3, class UnionOfBallsBoundary3> 
    typename
    T_Union_of_balls_surface_volume_3<AlphaComplex3, SphericalKernel3, UnionOfBallsBoundary3>::
    FT_output
    T_Union_of_balls_surface_volume_3<AlphaComplex3, SphericalKernel3, UnionOfBallsBoundary3>::
    volume(Vertex_handle v)const
    {
      std::pair<typename Vertex_to_FT_output_map::const_iterator,
		typename Vertex_to_FT_output_map::const_iterator> 
	range = this->m_volumes_per_vertex.equal_range(v);
      FT_output volume(0);
      for(typename Vertex_to_FT_output_map::const_iterator it = range.first; it != range.second; it++)
	volume += (*it).second;
      return volume;
    }

    template <class AlphaComplex3, class SphericalKernel3, class UnionOfBallsBoundary3> 
    typename
    T_Union_of_balls_surface_volume_3<AlphaComplex3, SphericalKernel3, UnionOfBallsBoundary3>::
    FT_output
    T_Union_of_balls_surface_volume_3<AlphaComplex3, SphericalKernel3, UnionOfBallsBoundary3>::
    area(void)const
    {
      return this->m_total_area;
    }

    template <class AlphaComplex3, class SphericalKernel3, class UnionOfBallsBoundary3> 
    typename
    T_Union_of_balls_surface_volume_3<AlphaComplex3, SphericalKernel3, UnionOfBallsBoundary3>::
    FT_output
    T_Union_of_balls_surface_volume_3<AlphaComplex3, SphericalKernel3, UnionOfBallsBoundary3>::
    area(Face_handle f)const
    {
      assert(this->m_areas_per_face.find(f) != this->m_areas_per_face.end());
      return this->m_areas_per_face.find(f)->second;
    }

    template <class AlphaComplex3, class SphericalKernel3, class UnionOfBallsBoundary3> 
    typename
    T_Union_of_balls_surface_volume_3<AlphaComplex3, SphericalKernel3, UnionOfBallsBoundary3>::
    FT_output
    T_Union_of_balls_surface_volume_3<AlphaComplex3, SphericalKernel3, UnionOfBallsBoundary3>::
    area(unsigned i)const
    {
      assert(i < this->m_areas.size());
      return this->m_areas[i];
    }

    template <class AlphaComplex3, class SphericalKernel3, class UnionOfBallsBoundary3> 
    typename
    T_Union_of_balls_surface_volume_3<AlphaComplex3, SphericalKernel3, UnionOfBallsBoundary3>::
    FT_output
    T_Union_of_balls_surface_volume_3<AlphaComplex3, SphericalKernel3, UnionOfBallsBoundary3>::
    area(Vertex_handle v)const
    {
      std::pair<typename Vertex_to_FT_output_map::const_iterator,
		typename Vertex_to_FT_output_map::const_iterator> 
	range = this->m_areas_per_vertex.equal_range(v);
      FT_output area(0);
      for(typename Vertex_to_FT_output_map::const_iterator it = range.first; it != range.second; it++)
	area += (*it).second;
      return area;
    }

    template <class AlphaComplex3, class SphericalKernel3, class UnionOfBallsBoundary3>
    bool 
    T_Union_of_balls_surface_volume_3<AlphaComplex3, SphericalKernel3, UnionOfBallsBoundary3>::
    is_buried(unsigned i)const
    {
      assert(i < this->m_exposed_vertices_by_index.size());
      return !this->m_exposed_vertices_by_index[i];
    }

    template <class AlphaComplex3, class SphericalKernel3, class UnionOfBallsBoundary3>
    bool 
    T_Union_of_balls_surface_volume_3<AlphaComplex3, SphericalKernel3, UnionOfBallsBoundary3>::
    is_buried(Vertex_handle v)const
    {
      return this->get_alpha_complex().classify(v) == AlphaComplex3::INTERIOR;
    }

    template <class AlphaComplex3, class SphericalKernel3, class UnionOfBallsBoundary3>
    unsigned
    T_Union_of_balls_surface_volume_3<AlphaComplex3, SphericalKernel3, UnionOfBallsBoundary3>::
    get_number_of_cavities(void)const
    {
      // assert(CAVITY_DONE);
      //This is not the number of cavity: I have to use union_find algorithm
      return 0;
      // return this->m_boundary->get_number_of_interior_connected_components_of_faces();
    }

    template <class AlphaComplex3, class SphericalKernel3, class UnionOfBallsBoundary3>
    typename T_Union_of_balls_surface_volume_3<AlphaComplex3, SphericalKernel3, UnionOfBallsBoundary3>::
    FT_output
    T_Union_of_balls_surface_volume_3<AlphaComplex3, SphericalKernel3, UnionOfBallsBoundary3>::
    get_area_of_cavity(unsigned i)const
    {
#warning ("Warning : Cavity calculations are not yet implemented")
      return 0;
      // assert(CAVITY_DONE);
      CGAL::Protect_FPU_rounding<true> protector(CGAL_FE_TONEAREST);
      assert(i < this->get_number_of_cavities());
      FT_output area = 0;
      for(typename UnionOfBallsBoundary3::Face_connected_component::const_iterator
	    it = this->m_boundary->get_interior_connected_component_of_faces(i).begin();
	  it != this->m_boundary->get_interior_connected_component_of_faces(i).end(); it++)
	area += this->area(*it);
      return area;
    }

    template <class AlphaComplex3, class SphericalKernel3, class UnionOfBallsBoundary3> 
    typename
    T_Union_of_balls_surface_volume_3<AlphaComplex3, SphericalKernel3, UnionOfBallsBoundary3>::
    FT_output
    T_Union_of_balls_surface_volume_3<AlphaComplex3, SphericalKernel3, UnionOfBallsBoundary3>::
    build_volume_from_spherical_cap(Face_handle face, const FT_output& area)const
    {
      FT_input squared_height = 
	face->get_dual_simplex()->point().weight() + this->get_alpha_complex().get_alpha();

      return area * CGAL::sqrt(this->m_ft_converter(squared_height / 9));
    }

    template <class AlphaComplex3, class SphericalKernel3, class UnionOfBallsBoundary3> 
    void
    T_Union_of_balls_surface_volume_3<AlphaComplex3, SphericalKernel3, UnionOfBallsBoundary3>::
    build_volumes_from_spherical_caps(void)  
    {
      for(typename UnionOfBallsBoundary3::Face_iterator 
	    it = this->m_boundary->faces_begin();
	  it != this->m_boundary->faces_end(); it++)
	{
	  typename Vertex_to_FT_output_map::const_iterator 
	    area_it = this->m_areas_per_vertex.insert
	    (std::make_pair(it->get_dual_simplex(),
			    (*this->m_exposed_face_area)(it)));
	  this->m_areas_per_face.insert(std::make_pair(it, area_it->second));

	  this->m_volumes_per_vertex.insert
	    (std::make_pair(it->get_dual_simplex(),
			    this->build_volume_from_spherical_cap(it, area_it->second)));
	  this->m_exposed_vertices_set.insert(it->get_dual_simplex());
	
	}

    }

    template <class AlphaComplex3, class SphericalKernel3, class UnionOfBallsBoundary3> 
    typename
    T_Union_of_balls_surface_volume_3<AlphaComplex3, SphericalKernel3, UnionOfBallsBoundary3>::
    FT_output
    T_Union_of_balls_surface_volume_3<AlphaComplex3, SphericalKernel3, UnionOfBallsBoundary3>::
    build_volume_from_restriction(Vertex_handle u, Vertex_handle v, const FT_output& area)const
    {
      FT_input squared_length = CGAL::squared_distance(u->point().point(), v->point().point());

      FT_input squared_height = (squared_length + u->point().weight() -  v->point().weight());
      squared_height *= squared_height / (4*squared_length);

      return area * CGAL::sqrt(this->m_ft_converter(squared_height / 9)) ;
    }

    template <class AlphaComplex3, class SphericalKernel3, class UnionOfBallsBoundary3> 
    void
    T_Union_of_balls_surface_volume_3<AlphaComplex3, SphericalKernel3, UnionOfBallsBoundary3>::
    build_volumes_from_restrictions(void)  
    {
      for(typename AlphaComplex3::Finite_edges_iterator
	    it = this->get_alpha_complex().finite_edges_begin(); 
	  it != this->get_alpha_complex().finite_edges_end(); it++)
	{
	  if(this->get_alpha_complex().classify(*it) == AlphaComplex3::EXTERIOR)
	    continue;

	  Edge_dual_restriction restriction(this->m_boundary->get_alpha_complex(),
					    *it);
	  FT_output area = restriction.area();
	  this->m_volumes_per_vertex.insert
	    (std::make_pair((*it).first->vertex((*it).second), 
			    this->build_volume_from_restriction
			    ((*it).first->vertex((*it).second), 
			     (*it).first->vertex((*it).third), area)));
	  this->m_volumes_per_vertex.insert
	    (std::make_pair((*it).first->vertex((*it).third), 
			    this->build_volume_from_restriction
			    ((*it).first->vertex((*it).third), 
			     (*it).first->vertex((*it).second), area)));
	}

    }

    // template <class AlphaComplex3, class SphericalKernel3, class UnionOfBallsBoundary3> 
    // template <class InputIterator> 
    // typename
    // T_Union_of_balls_surface_volume_3<AlphaComplex3, SphericalKernel3, UnionOfBallsBoundary3>::
    // FT_output
    // T_Union_of_balls_surface_volume_3<AlphaComplex3, SphericalKernel3, UnionOfBallsBoundary3>::
    // build_volume_from_cavity(InputIterator begin, InputIterator end)const
    // {
    //   for(InputIterator it begin; it != end; it++)
    // 	{
    // 	  //First, we have to found all incident boundary vertices and to take their dual faces
	  
    // 	  //We compute the area of the dual faces
	  
    // 	  //1) compute the area of the bounding Voronoi faces
    // 	  //get the area from the face
    // 	  FT_output area = this->m_areas_per_face[*it];

    // 	  this->m_volumes_per_vertex.insert
    // 	    (std::make_pair(it->get_dual_simplex(),
    // 			    this->build_volume_from_spherical_cap(it, area_it->second)));
    // 	  this->m_exposed_vertices_set.insert(it->get_dual_simplex());
	
    // 	}
    //   //iterate over the faces bounding a cavity, and for each face:

    //   //-- build the volume from the spherical cap
    //   //-- build the volume from the restriction
    //   //-- make the difference, and add to the total
      
    //   FT_input squared_height = 
    // 	face->get_dual_simplex()->point().weight() + this->get_alpha_complex().get_alpha();

    //   return area * CGAL::sqrt(this->m_ft_converter(squared_height / 9));
    // }

    template <class AlphaComplex3, class SphericalKernel3, class UnionOfBallsBoundary3> 
    void
    T_Union_of_balls_surface_volume_3<AlphaComplex3, SphericalKernel3, UnionOfBallsBoundary3>::
    build_volumes(void)  
    {
      this->build_volumes_from_spherical_caps();
      this->build_volumes_from_restrictions();
 
      this->m_total_volume = 0;
      this->m_total_area = 0;

      for(typename AlphaComplex3::Finite_vertices_iterator
	    it = this->m_boundary->get_alpha_complex().finite_vertices_begin(); 
	  it != this->m_boundary->get_alpha_complex().finite_vertices_end(); it++)
	{
	  this->m_volumes.push_back(this->volume(it));
	  this->m_total_volume += this->m_volumes.back();
	  this->m_areas.push_back(this->area(it));
	  this->m_total_area += this->m_areas.back();
	
	  this->m_exposed_vertices_by_index.push_back(this->m_exposed_vertices_set.find(it) !=
						      this->m_exposed_vertices_set.end());
	}
    }

  }//end namespace GT

}//end namespace SBL

#endif
