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
// Author(s)     : Frédéric Cazals <frederic.cazals@inria.fr>
//                 Tom Dreyfus <tom.dreyfus@inria.fr>
//                
//                
#ifndef _SBL_IO_ALPHA_COMPLEX_3_SERIALIZE_HPP_
#define _SBL_IO_ALPHA_COMPLEX_3_SERIALIZE_HPP_

/** \file Alpha_complex_3_serialize.hpp
   \brief Serialization of the simplices of the alpha-complex.
   \author Frederic Cazals and Tom Dreyfus
   \details 
   <b>Namespace</b>: boost/serialization\n

   <b>Dependency level</b>: 1\n

   <b>Dependency list</b>:

   \li SBL/IO/Triangulation_3_serialize.hpp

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

#ifndef _CGAL_ALPHA_SHAPE_VERTEX_BASE_3_H_
#define _CGAL_ALPHA_SHAPE_VERTEX_BASE_3_H_
#include <CGAL/Alpha_shape_vertex_base_3.h>
#endif

#ifndef _SBL_IO_TRIANGULATION_3_SERIALIZE_HPP_
#include <SBL/IO/Triangulation_3_serialize.hpp>
#endif

#ifndef _SBL_IO_REGULAR_TRIANGULATION_3_SERIALIZE_HPP_
#include <SBL/IO/Regular_triangulation_3_serialize.hpp>
#endif

namespace boost
{
  namespace serialization
  {

    //! Uses the serialization of the base vertex of the fixed 3D \sbl_eql{\alpha}-complex.
    template <class Archive, class Traits, class Vb>
    void serialize(Archive& ar, 
		   CGAL::Fixed_alpha_shape_vertex_base_3<Traits, Vb>& v, 
		   const unsigned BOOST_PFTO int version)
    {
      boost::serialization::serialize(ar, boost::serialization::base_object<Vb>(v), version);
    }

    //! Uses the serialization of the base vertex of the 3D \sbl_eql{\alpha}-complex.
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
