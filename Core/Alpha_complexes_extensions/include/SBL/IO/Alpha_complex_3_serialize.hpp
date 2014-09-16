#ifndef _SBL_IO_ALPHA_COMPLEX_3_SERIALIZE_HPP_
#define _SBL_IO_ALPHA_COMPLEX_3_SERIALIZE_HPP_

/** \file Alpha_complex_3_serialize.hpp
   \brief Enriched 3D Weighted alpha-complex with VMD draw.
   \author Frederic Cazals and Tom Dreyfus
   \details 
   <b>Namespace</b>: IO\n

   <b>Dependency level</b>: 4\n

   <b>Dependency list</b>:
 
   <b>External Dependency list</b> : 

   \li CGAL
*/

#ifndef _CGAL_ALPHA_SHAPE_3_H_
#define _CGAL_ALPHA_SHAPE_3_H_
#include <CGAL/Alpha_shape_3.h>
#endif

#ifndef _CGAL_FIXED_ALPHA_SHAPE_3_H_
#define _CGAL_FIXED_ALPHA_SHAPE_3_H_
#include <CGAL/Fixed_alpha_shape_3.h>
#endif

#ifndef _CGAL_FIXED_ALPHA_SHAPE_VERTEX_BASE_3_H_
#define _CGAL_FIXED_ALPHA_SHAPE_VERTEX_BASE_3_H_
#include <CGAL/Fixed_alpha_shape_vertex_base_3.h>
#endif

#ifndef _CGAL_FIXED_ALPHA_SHAPE_CELL_BASE_3_H_
#define _CGAL_FIXED_ALPHA_SHAPE_CELL_BASE_3_H_
#include <CGAL/Fixed_alpha_shape_cell_base_3.h>
#endif

#ifndef _SBL_IO_REGULAR_TRIANGULATION_3_SERIALIZE_HPP_
#include <SBL/IO/Regular_triangulation_3_serialize.hpp>
#endif

namespace boost
{
  namespace serialization
  {
    template <class Archive, class Traits, class Vb>
    void serialize(Archive& ar, 
		   CGAL::Fixed_alpha_shape_vertex_base_3<Traits, Vb>& v, 
		   const unsigned BOOST_PFTO int version)
    {
      boost::serialization::serialize(ar, boost::serialization::base_object<Vb>(v), version);
    }

    template <class Archive, class Gt, class Vb, class ExactAlphaComparisonTag, class Weight_tag>
    void serialize(Archive& ar, 
		   CGAL::Alpha_shape_vertex_base_3<Gt, Vb, ExactAlphaComparisonTag, Weight_tag>& v, 
		   const unsigned BOOST_PFTO int version)
    {
      boost::serialization::serialize(ar, boost::serialization::base_object<Vb>(v), version);
    }

  }//end namespace serialization

}//end namespace boost


#endif
