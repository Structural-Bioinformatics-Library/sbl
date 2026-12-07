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
// Contact       : sbl-contact@inria.fr
//                
#ifndef _SBL_IO_TRIANGULATION_3_SERIALIZE_HPP_
#define _SBL_IO_TRIANGULATION_3_SERIALIZE_HPP_

/** \file Triangulation_3_serialize.hpp
   \brief Serialization of the simplices of the 3D triangulation.
   \author Frederic Cazals and Tom Dreyfus
   \details 
   <b>Namespace</b>: boost/serialization\n

   <b>Dependency level</b>: 0\n

   <b>Dependency list</b>: None\n
 
   <b>External Dependency list</b> : 

   \li CGAL

   \li boost/serialization
*/

#ifndef _SBL_IO_POINT_3_SERIALIZE_HPP_
#include <SBL/IO/Point_3_serialize.hpp>
#endif

#ifndef _SBL_IO_WEIGHTED_POINT_SERIALIZE_HPP_
#include <SBL/IO/Weighted_point_serialize.hpp>
#endif

#ifndef _CGAL_TRIANGULATION_3_H_
#define _CGAL_TRIANGULATION_3_H_
#include <CGAL/Triangulation_3.h>
#endif

#ifndef _CGAL_TRIANGULATION_VERTEX_BASE_WITH_INFO_3_H_
#define _CGAL_TRIANGULATION_VERTEX_BASE_WITH_INFO_3_H_
#include <CGAL/Triangulation_vertex_base_with_info_3.h>
#endif

namespace boost
{
  namespace serialization
  {

    //! Saves a vertex of a 3D triangulation in an archive by serializing the point it is representing.
    template <class Archive, class Gt, class Vb>
    void save(Archive& ar, 
	      const CGAL::Triangulation_vertex_base_3<Gt, Vb>& v, 
	      const unsigned BOOST_PFTO int version)
    {
      boost::serialization::serialize(ar, v.point(), version);
    }

    //! Forbids the loading of a vertex of a 3D triangulation.
    template <class Archive, class Gt, class Vb>
    void load(Archive& ar, 
	      CGAL::Triangulation_vertex_base_3<Gt, Vb>& v, 
	      const unsigned BOOST_PFTO int version)
    {
      assert(false);
    }

    //! Serializes a vertex of a 3D triangulation w.r.t an archive.
    template <class Archive, class Gt, class Vb>
    void serialize(Archive& ar, 
		   CGAL::Triangulation_vertex_base_3<Gt, Vb>& v, 
		   const unsigned BOOST_PFTO int version)
    {
      split_free(ar, v, version);
    }

    //! Saves a vertex of a 3D triangulation and its attached info in an archive.
    template <class Archive, class Info, class Gt, class Vb>
    void save(Archive& ar, 
	      const CGAL::Triangulation_vertex_base_with_info_3<Info, Gt, Vb>& v, 
	      const unsigned BOOST_PFTO int version)
    {
      boost::serialization::serialize(ar, v.point(), version);
      ar & boost::serialization::make_nvp("info", v.info());
    }

    //! Forbids the loading of a vertex of a 3D triangulation with its attached info.
    template <class Archive, class Info, class Gt, class Vb>
    void load(Archive& ar, 
	      CGAL::Triangulation_vertex_base_with_info_3<Info, Gt, Vb>& v, 
	      const unsigned BOOST_PFTO int version)
    {
      assert(false);
    }

    //! Serializes a vertex of a 3D triangulation with its attached info w.r.t an archive.
    template <class Archive, class Info, class Gt, class Vb>
    void serialize(Archive& ar, 
		   CGAL::Triangulation_vertex_base_with_info_3<Info, Gt, Vb>& v, 
		   const unsigned BOOST_PFTO int version)
    {
      split_free(ar, v, version);
    }


  }//end namespace serialization

}//end namespace boost


#endif
