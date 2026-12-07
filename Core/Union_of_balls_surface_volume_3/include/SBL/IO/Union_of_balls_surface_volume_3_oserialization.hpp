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
#ifndef _SBL_IO_UNION_OF_BALLS_SURFACE_VOLUME_3_OSERIALIZATION_HPP_
#define _SBL_IO_UNION_OF_BALLS_SURFACE_VOLUME_3_OSERIALIZATION_HPP_

//! \cond INTERNAL_PUBLIC_METHODS

/**
   \file Union_of_balls_surface_volume_3_oserialization.hpp

   \brief Output serialization data structures for restrictions and cavities.

   \author Tom Dreyfus

 */

#ifndef _BOOST_SERIALIZATION_NVP_HPP_
#define _BOOST_SERIALIZATION_NVP_HPP_
#include <boost/serialization/nvp.hpp>
#endif

#ifndef _BOOST_SERIALIZATION_LIST_HPP_
#define _BOOST_SERIALIZATION_LIST_HPP_
#include <boost/serialization/list.hpp>
#endif

namespace SBL
{

  namespace IO
  {

    //List of classes
    template <class UnionOfBallsVolume3>
    class T_Union_of_balls_suface_volume_3_restriction_oserialization;
    template <class UnionOfBallsVolume3>
    class T_Union_of_balls_suface_volume_3_restriction_area_oserialization;
    template <class UnionOfBallsVolume3> 
    class T_Union_of_balls_suface_volume_3_cavity_oserialization;

    /**
       \sbl_add_package_internal_class{Union_of_balls_surface_volume_3,
     
       \class T_Union_of_balls_surface_volume_3_restriction_oserialization
     
       \brief Serialization for the restriction of a Voronoi cell to its associated ball (output only).

       \tparam UnionOfBallsVolume3 Functor returning the volume of the restriction of a Voronoi cell to its associated ball.
       }     
    */
    template <class UnionOfBallsVolume3>
    class T_Union_of_balls_surface_volume_3_restriction_oserialization
    {

      //Types

    public:

      typedef T_Union_of_balls_surface_volume_3_restriction_oserialization<UnionOfBallsVolume3>                            Self;

      //! \name Attributes
      //! @{

    private:

      //! Access to the volume of the restriction.
      const UnionOfBallsVolume3*                   m_volume;

      //! Vertex associated to the restriction.
      typename UnionOfBallsVolume3::Vertex_handle  m_v;

      //! Tag checking that the resulting volume has to be serialized as an interval.
      bool                               m_is_interval;

      //! Number of digits to take for the resulting volume.
      unsigned                           m_digits;

      //! @}
      //! \name Constructors
      //! @{

    public:

      //! Constructor initalizing each attribute.
      inline T_Union_of_balls_surface_volume_3_restriction_oserialization(const UnionOfBallsVolume3* volume,
									  typename UnionOfBallsVolume3::Vertex_handle v,
									  bool is_interval,
									  unsigned digits);

      //! @}
      //! \name Serialization
      //! @{

    public:

      friend class access;
      
      //! Save in an archive the surface areas of the restriction, if any, and its volume.
      template<class Archive> inline void save(Archive& ar, const unsigned version)const;

      //! Do not load anything !
      template<class Archive> inline void load(Archive& ar, const unsigned version);
            
      BOOST_SERIALIZATION_SPLIT_MEMBER();

      //! @}

    };//end class T_Union_of_balls_surface_volume_3_restriction_area_oserialization
  

    /**
       \sbl_add_package_internal_class{Union_of_balls_surface_volume_3,
     
       \class T_Union_of_balls_surface_volume_3_restriction_area_oserialization
     
       \brief Serialization for the restriction of a Voronoi face to its associated pair of balls (output only).

       \tparam UnionOfBallsVolume3 Functor returning the area of the restriction of a Voronoi face to its associated pair of balls.
       }     
    */
    template <class UnionOfBallsVolume3>
    class T_Union_of_balls_surface_volume_3_restriction_area_oserialization
    {

      //Types

    public:

      typedef T_Union_of_balls_surface_volume_3_restriction_area_oserialization<UnionOfBallsVolume3>                            Self;

      //! \name Attributes
      //! @{

    private:

      //! Access to the volume of the restriction.
      const UnionOfBallsVolume3*                   m_volume;

      //! Vertex associated to the restriction.
      typename UnionOfBallsVolume3::Alpha_complex_3::Edge  m_e;

      //! Tag checking that the resulting volume has to be serialized as an interval.
      bool                               m_is_interval;

      //! Number of digits to take for the resulting volume.
      unsigned                           m_digits;

      //! @}
      //! \name Constructors
      //! @{

    public:

      //! Constructor initalizing each attribute.
      inline T_Union_of_balls_surface_volume_3_restriction_area_oserialization(const UnionOfBallsVolume3* volume,
									       const typename UnionOfBallsVolume3::Alpha_complex_3::Edge& e,
									       bool is_interval,
									       unsigned digits);

      //! @}
      //! \name Serialization
      //! @{

    public:

      friend class access;
      
      //! Save in an archive the surface areas of the restriction, if any, and its volume.
      template<class Archive> inline void save(Archive& ar, const unsigned version)const;

      //! Do not load anything !
      template<class Archive> inline void load(Archive& ar, const unsigned version);
            
      BOOST_SERIALIZATION_SPLIT_MEMBER();

      //! @}

    };//end class T_Union_of_balls_surface_volume_3_restriction_area_oserialization
  
    /**
       \sbl_add_package_internal_class{Union_of_balls_surface_volume_3,
     
       \class T_Union_of_balls_surface_volume_3_cavity_oserialization
     
       \brief Serialization for a cavity in a alpha-complex (output only).

       \tparam UnionOfBallsVolume3 Functor returning the volume of the restriction of a Voronoi cell to its associated ball.
       }     
    */
    template <class UnionOfBallsVolume3>
    class T_Union_of_balls_surface_volume_3_cavity_oserialization
    {

      //Types

    public:

      typedef T_Union_of_balls_surface_volume_3_cavity_oserialization<UnionOfBallsVolume3>                            Self;

      //! \name Attributes
      //! @{

    private:

      //! Access to the volume of the cavity.
      const UnionOfBallsVolume3* m_volume;

      //! Index of the cavity in the volume accessor.
      unsigned         m_index;

      //! Tag checking that the resulting volume has to be serialized as an interval.
      bool             m_is_interval;

      //! Number of digits to take for the resulting volume.
      unsigned         m_digits;

      //! @}
      //! \name Constructors
      //! @{

    public:

      //! Constructor initalizing each attribute.
      inline T_Union_of_balls_surface_volume_3_cavity_oserialization(const UnionOfBallsVolume3* volume,
								     unsigned index, 
								     bool is_interval,
								     unsigned digits);

      //! @}
      //! \name Serialization
      //! @{

    public:

      friend class access;
      
      //! Save in an archive the surface areas of the restriction, if any, and its volume.
      template<class Archive> inline void save(Archive& ar, const unsigned version)const;

      //! Do not load anything !
      template<class Archive> inline void load(Archive& ar, const unsigned version);
            
      BOOST_SERIALIZATION_SPLIT_MEMBER();

      //! @}

    };//end class T_Union_of_balls_surface_volume_3_cavity_oserialization;
  
    //Implementation

    template <class UnionOfBallsVolume3>
    T_Union_of_balls_surface_volume_3_restriction_oserialization<UnionOfBallsVolume3>::
    T_Union_of_balls_surface_volume_3_restriction_oserialization(const UnionOfBallsVolume3* volume,
								 typename UnionOfBallsVolume3::Vertex_handle v,
								 bool is_interval,
								 unsigned digits)
      : m_volume(volume),
	m_v(v),
	m_is_interval(is_interval),
	m_digits(digits)
    {
    }
      
    template <class UnionOfBallsVolume3>
    template<class Archive> 
    void
    T_Union_of_balls_surface_volume_3_restriction_oserialization<UnionOfBallsVolume3>::
    save(Archive& ar, const unsigned version)const
    {
      typename UnionOfBallsVolume3::FT_output area = this->m_volume->area(this->m_v);
      typename UnionOfBallsVolume3::FT_output volume = this->m_volume->volume(this->m_v);
      ar << boost::serialization::make_nvp("particle", *this->m_v);
      bool is_buried = this->m_volume->is_buried(this->m_v);
      ar << boost::serialization::make_nvp("is_buried", is_buried);
      if(this->m_is_interval)
	{
	  double inf = volume.inf();
	  std::ostringstream oss_inf_vol;
	  oss_inf_vol << std::setprecision(this->m_digits) << inf;
	  std::string inf_vol = oss_inf_vol.str();
	  double sup = volume.sup();
	  std::ostringstream oss_sup_vol;
	  oss_sup_vol << std::setprecision(this->m_digits) << sup;
	  std::string sup_vol = oss_sup_vol.str();
	  ar <<  boost::serialization::make_nvp("total_volume_inf", inf_vol);
	  ar <<  boost::serialization::make_nvp("total_volume_sup", sup_vol);
	  inf = area.inf();
	  std::ostringstream oss_inf_area;
	  oss_inf_area << std::setprecision(this->m_digits) << inf;
	  std::string inf_area = oss_inf_area.str();
	  sup = area.sup();
	  std::ostringstream oss_sup_area;
	  oss_sup_area << std::setprecision(this->m_digits) << sup;
	  std::string sup_area = oss_sup_area.str();
	  ar <<  boost::serialization::make_nvp("total_area_inf", inf_area);
	  ar <<  boost::serialization::make_nvp("total_area_sup", sup_area);
	}
      else
	{
	  double d = CGAL::to_double(volume);
	  std::ostringstream oss_vol;
	  oss_vol << std::setprecision(this->m_digits) << d;
	  std::string vol = oss_vol.str();
	  ar <<  boost::serialization::make_nvp("total_volume", vol);
	  d = CGAL::to_double(area);
	  std::ostringstream oss_area;
	  oss_area << std::setprecision(this->m_digits) << d;
	  std::string area_s = oss_area.str();
	  ar <<  boost::serialization::make_nvp("total_area", area_s);
	}
    }

    template <class UnionOfBallsVolume3>
    template<class Archive> 
    void
    T_Union_of_balls_surface_volume_3_restriction_oserialization<UnionOfBallsVolume3>::
    load(Archive& ar, const unsigned version)
    {
      assert(false);
    }


    template <class UnionOfBallsVolume3>
    T_Union_of_balls_surface_volume_3_restriction_area_oserialization<UnionOfBallsVolume3>::
    T_Union_of_balls_surface_volume_3_restriction_area_oserialization(const UnionOfBallsVolume3* volume,
								      const typename UnionOfBallsVolume3::Alpha_complex_3::Edge& e,
								      bool is_interval,
								      unsigned digits)
      : m_volume(volume),
	m_e(e),
	m_is_interval(is_interval),
	m_digits(digits)
    {
    }
      
    template <class UnionOfBallsVolume3>
    template<class Archive> 
    void
    T_Union_of_balls_surface_volume_3_restriction_area_oserialization<UnionOfBallsVolume3>::
    save(Archive& ar, const unsigned version)const
    {
      typename UnionOfBallsVolume3::FT_output area = this->m_volume->area(this->m_e);
      ar << boost::serialization::make_nvp("particle_1", *this->m_e.first->vertex(this->m_e.second));
      ar << boost::serialization::make_nvp("particle_2", *this->m_e.first->vertex(this->m_e.third));
      if(this->m_is_interval)
	{
	  double inf = area.inf();
	  std::ostringstream oss_inf_area;
	  oss_inf_area << std::setprecision(this->m_digits) << inf;
	  std::string inf_area = oss_inf_area.str();
	  double sup = area.sup();
	  std::ostringstream oss_sup_area;
	  oss_sup_area << std::setprecision(this->m_digits) << sup;
	  std::string sup_area = oss_sup_area.str();
	  ar <<  boost::serialization::make_nvp("total_area_inf", inf_area);
	  ar <<  boost::serialization::make_nvp("total_area_sup", sup_area);
	}
      else
	{
	  double d = CGAL::to_double(area);
	  std::ostringstream oss_area;
	  oss_area << std::setprecision(this->m_digits) << d;
	  std::string area_s = oss_area.str();
	  ar <<  boost::serialization::make_nvp("total_area", area_s);
	}
    }

    template <class UnionOfBallsVolume3>
    template<class Archive> 
    void
    T_Union_of_balls_surface_volume_3_restriction_area_oserialization<UnionOfBallsVolume3>::
    load(Archive& ar, const unsigned version)
    {
      assert(false);
    }

    template <class UnionOfBallsVolume3>
    T_Union_of_balls_surface_volume_3_cavity_oserialization<UnionOfBallsVolume3>::
    T_Union_of_balls_surface_volume_3_cavity_oserialization(const UnionOfBallsVolume3* volume,
							    unsigned index, bool is_interval, unsigned digits)
      : m_volume(volume),
	m_index(index),
	m_is_interval(is_interval),
	m_digits(digits)
    {
    }
      
    template <class UnionOfBallsVolume3>
    template<class Archive> 
    void
    T_Union_of_balls_surface_volume_3_cavity_oserialization<UnionOfBallsVolume3>::
    save(Archive& ar, const unsigned version)const
    {
      typename UnionOfBallsVolume3::FT_output area = this->m_volume->get_area_of_cavity(this->m_index);
      typename UnionOfBallsVolume3::FT_output volume = this->m_volume->get_volume_of_cavity(this->m_index);
      if(this->m_is_interval)
	{
	  double inf = volume.inf();
	  std::ostringstream oss_inf_vol;
	  oss_inf_vol << std::setprecision(this->m_digits) << inf;
	  std::string inf_vol = oss_inf_vol.str();
	  double sup = volume.sup();
	  std::ostringstream oss_sup_vol;
	  oss_sup_vol << std::setprecision(this->m_digits) << sup;
	  std::string sup_vol = oss_sup_vol.str();
	  ar <<  boost::serialization::make_nvp("total_volume_inf", inf_vol);
	  ar <<  boost::serialization::make_nvp("total_volume_sup", sup_vol);
	  inf = area.inf();
	  std::ostringstream oss_inf_area;
	  oss_inf_area << std::setprecision(this->m_digits) << inf;
	  std::string inf_area = oss_inf_area.str();
	  sup = area.sup();
	  std::ostringstream oss_sup_area;
	  oss_sup_area << std::setprecision(this->m_digits) << sup;
	  std::string sup_area = oss_sup_area.str();
	  ar <<  boost::serialization::make_nvp("total_area_inf", inf_area);
	  ar <<  boost::serialization::make_nvp("total_area_sup", sup_area);
	}
      else
	{
	  double d = CGAL::to_double(volume);
	  std::ostringstream oss_vol;
	  oss_vol << std::setprecision(this->m_digits) << d;
	  std::string vol = oss_vol.str();
	  ar <<  boost::serialization::make_nvp("total_volume", vol);
	  d = CGAL::to_double(area);
	  std::ostringstream oss_area;
	  oss_area << std::setprecision(this->m_digits) << d;
	  std::string area_s = oss_area.str();
	  ar <<  boost::serialization::make_nvp("total_area", area_s);
	}
    }

    template <class UnionOfBallsVolume3>
    template<class Archive> 
    void
    T_Union_of_balls_surface_volume_3_cavity_oserialization<UnionOfBallsVolume3>::
    load(Archive& ar, const unsigned version)
    {
      assert(false);
    }

    //! \endcond

  }//end namepsace IO

}//end namespace SBL

#endif
