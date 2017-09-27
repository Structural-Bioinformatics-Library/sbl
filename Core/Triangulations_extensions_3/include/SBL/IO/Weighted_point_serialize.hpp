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
#ifndef _SBL_IO_WEIGHTED_POINT_SERIALIZE_HPP_
#define _SBL_IO_WEIGHTED_POINT_SERIALIZE_HPP_

/** \file Weighted_point_serialize.hpp
   \brief Serialization of CGAL weighted points.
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

#ifdef CGAL_VERSION_GEQ_4_10

#ifndef _CGAL_WEIGHTED_POINT_3_H_
#define _CGAL_WEIGHTED_POINT_3_H_
#include <CGAL/Weighted_point_3.h>
#endif

namespace boost
{
  namespace serialization
  {
    //! Saves the coordinates and the weight of a 3D weighted point in an archive.
    template <class Archive, class Kernel>
    void save(Archive& ar, const CGAL::Weighted_point_3<Kernel>& wp, const unsigned BOOST_PFTO int version)
    {
      boost::serialization::save(ar, wp.point(), version);
      double w = CGAL::to_double(wp.weight());
      ar & boost::serialization::make_nvp("weight", w);
    }

    //! Loads the coordinates and the weight of a 3D weighted point from an archive.
    template <class Archive, class Kernel>
    void load(Archive& ar, CGAL::Weighted_point_3<Kernel>& wp, const unsigned BOOST_PFTO int version)
    {
      typename Kernel::Point_3 p;
      double w;
      boost::serialization::load(ar, p, version);
      ar & boost::serialization::make_nvp("weight", w);
      wp = CGAL::Weighted_point_3<Kernel>(p, w);
    }

    //! Serializes the coordinates and the weight of a 3D weighted point w.r.t an archive (const).
    template <class Archive, class Kernel>
    void serialize(Archive& ar, const CGAL::Weighted_point_3<Kernel>& wp, const unsigned BOOST_PFTO int version)
    {
      split_free(ar, const_cast<CGAL::Weighted_point_3<Kernel>&>(wp), version);
    }

    //! Serializes the coordinates and the weight of a 3D weighted point w.r.t an archive.
    template <class Archive, class Kernel>
    void serialize(Archive& ar, CGAL::Weighted_point_3<Kernel>& wp, const unsigned BOOST_PFTO int version)
    {
      split_free(ar, wp, version);
    }

  }//end namespace serialization

}//end namespace boost


#else

#ifndef _CGAL_WEIGHTED_POINT_H_
#define _CGAL_WEIGHTED_POINT_H_
#include <CGAL/Weighted_point.h>
#endif

namespace boost
{
  namespace serialization
  {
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

  }//end namespace serialization

}//end namespace boost

#endif


#endif
