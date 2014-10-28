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

#ifndef _CGAL_WEIGHTED_POINT_H_
#define _CGAL_WEIGHTED_POINT_H_
#include <CGAL/Weighted_point.h>
#endif

#ifndef _CGAL_TRIANGULATION_3_H_
#define _CGAL_TRIANGULATION_3_H_
#include <CGAL/Triangulation_3.h>
#endif

#ifndef _CGAL_TRIANGULATION_VERTEX_BASE_WITH_INFO_3_H_
#define _CGAL_TRIANGULATION_VERTEX_BASE_WITH_INFO_3_H_
#include <CGAL/Triangulation_vertex_base_with_info_3.h>
#endif

#ifndef _BOOST_SERIALIZATION_NVP_HPP_
#define _BOOST_SERIALIZATION_NVP_HPP_
#include <boost/serialization/nvp.hpp>
#endif

#ifndef _BOOST_SERIALIZATION_UTILITY_HPP_
#define _BOOST_SERIALIZATION_UTILITY_HPP_
#include <boost/serialization/utility.hpp>
#endif


#ifndef _BOOST_SERIALIZATION_SPLIT_FREE_HPP_
#define _BOOST_SERIALIZATION_SPLIT_FREE_HPP_
#include <boost/serialization/split_free.hpp>
#endif

namespace boost
{
  namespace serialization
  {

    //! Saves the coordinates of a 3D point in an archive.
    template <class Archive, class K>
    void save(Archive& ar, const CGAL::Point_3<K>& p, const unsigned BOOST_PFTO int version)
    {
      double x = CGAL::to_double(p.x());
      double y = CGAL::to_double(p.y());
      double z = CGAL::to_double(p.z());
      ar & make_nvp("x", x);
      ar & make_nvp("y", y);
      ar & make_nvp("z", z);
    }

    //! Loads the coordinates of a 3D point from an archive.
    template <class Archive, class K>
    void load(Archive& ar, CGAL::Point_3<K>& p, const unsigned BOOST_PFTO int version)
    {
      double x, y, z;
      ar & make_nvp("x", x);
      ar & make_nvp("y", y);
      ar & make_nvp("z", z);
      p = CGAL::Point_3<K>(x, y, z);
    }

    //! Serializes the coordinates of a 3D point w.r.t an archive (const).
    template <class Archive, class K>
    void serialize(Archive& ar, const CGAL::Point_3<K>& p, const unsigned BOOST_PFTO int version)
    {
      split_free(ar, const_cast<CGAL::Point_3<K>&>(p), version);
    }

    //! Serializes the coordinates of a 3D point w.r.t an archive.
    template <class Archive, class K>
    void serialize(Archive& ar, CGAL::Point_3<K>& p, const unsigned BOOST_PFTO int version)
    {
      split_free(ar, p, version);
    }

    //! Saves the coordinates and the weight of a 3D weighted point in an archive.
    template <class Archive, class Point, class Weight>
    void save(Archive& ar, const CGAL::Weighted_point<Point, Weight>& wp, const unsigned BOOST_PFTO int version)
    {
      boost::serialization::save(ar, wp.point(), version);
      double w = CGAL::to_double(wp.weight());
      ar & boost::serialization::make_nvp("weight", w);
    }

    //! Loads the coordinates and the weight of a 3D weighted point from an archive.
    template <class Archive, class Point, class Weight>
    void load(Archive& ar, CGAL::Weighted_point<Point, Weight>& wp, const unsigned BOOST_PFTO int version)
    {
      Point p;
      double w;
      boost::serialization::load(ar, p, version);
      ar & boost::serialization::make_nvp("weight", w);
      wp = CGAL::Weighted_point<Point, Weight>(p, w);
    }

    //! Serializes the coordinates and the weight of a 3D weighted point w.r.t an archive (const).
    template <class Archive, class Point, class Weight>
    void serialize(Archive& ar, const CGAL::Weighted_point<Point, Weight>& wp, const unsigned BOOST_PFTO int version)
    {
      split_free(ar, const_cast<CGAL::Weighted_point<Point, Weight>&>(wp), version);
    }

    //! Serializes the coordinates and the weight of a 3D weighted point w.r.t an archive.
    template <class Archive, class Point, class Weight>
    void serialize(Archive& ar, CGAL::Weighted_point<Point, Weight>& wp, const unsigned BOOST_PFTO int version)
    {
      split_free(ar, wp, version);
    }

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
