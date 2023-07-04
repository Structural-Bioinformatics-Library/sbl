#pragma once

#include <iostream>
#include <list>
#include <fstream>

#include <boost/serialization/nvp.hpp>
#include <boost/serialization/split_free.hpp>

#include <CGAL/Cartesian_d.h>

#include <SBL/CSB/Conformation_traits.hpp>

#include <SBL/IO/Multiple_archives_serialization_xml_archive.hpp>

namespace SBL {
  namespace CSB {
    /*!
      \addtogroup Molecular_conformation-package
      @{
      \li <b> T_Conformation_traits<CGAL::Point_d<Kernel>></b>: class specializing SBL::CSB::T_Conformation_traits by storing the conformation as Point_d.
      @}
    */

    /*!
      \ingroup Molecular_conformation-ref-manual
      \tparam Kernel Numerical type used ton encode the coordinates
      \brief Class specializing SBL::CSB::T_Conformation_traits by storing the conformation as Point_d.
      \details Class specializing SBL::CSB::T_Conformation_traits by storing the conformation as Point_d.
     */
    template <class Kernel>
    class T_Conformation_traits<CGAL::Point_d<Kernel> >
    {

    public:

      typedef T_Conformation_traits<CGAL::Point_d<Kernel> >                   Self;

      typedef typename Kernel::FT                             FT;

      typedef CGAL::Point_d<Kernel>                           Conformation;

      typedef typename Conformation::Cartesian_const_iterator Coordinates_const_iterator;

      static std::size_t dimension(const Conformation& C)
      {
	return C.dimension();
      }

      static Coordinates_const_iterator begin(const Conformation& C)
      {
	return C.cartesian_begin();
      }

      static Coordinates_const_iterator end(const Conformation& C)
      {
	return C.cartesian_end();
      }

      static FT at(const Conformation& C, std::size_t i)
      {
	assert(i < Self::dimension(C));
	return C[i];
      }

      template <class InputIterator>
      static void build(std::size_t dim, InputIterator begin, InputIterator end, Conformation& C)
      {
	C = Conformation(dim, begin, end);
      }

      template <class ConformationType>
      static void build(const ConformationType& C, ConformationType& c)
      {
	T_Conformation_traits<ConformationType>::build(T_Conformation_traits<ConformationType>::dimension(C),
						       T_Conformation_traits<ConformationType>::begin(C),
						       T_Conformation_traits<ConformationType>::end(C),
						       c);
      } 

    };//end class T_Conformation_traits
  }//end namespace CSB
}//end namespace SBL

namespace boost 
{

  namespace serialization
  {
    
    template <class Archive, class Kernel>
    inline void save(Archive& ar, const CGAL::Point_d<Kernel>& p, typename boost::serialization::version_type flags)
    {
      if(!SBL::IO::is_main_archive(ar))
      	{
      	  std::list<typename Kernel::FT> coords(SBL::CSB::T_Conformation_traits<CGAL::Point_d<Kernel> >::begin(p),
				       SBL::CSB::T_Conformation_traits<CGAL::Point_d<Kernel> >::end(p));
      	  ar & boost::serialization::make_nvp("coordinates", coords);
      	}
    }

    template <class Archive, class Kernel>
    inline void load(Archive& ar,  CGAL::Point_d<Kernel>& p, typename boost::serialization::version_type flags)
    {
      if(!SBL::IO::is_main_archive(ar))
      	{
      	  std::list<double> coords;
      	  ar & boost::serialization::make_nvp("coordinates", coords);
      	  p = SBL::CSB::T_Conformation_traits<CGAL::Point_d<Kernel> >::build(coords.size(), coords.begin(), coords.end());
      	}
    }

    template<class Archive, class Kernel>
    inline void serialize(Archive& ar,  CGAL::Point_d<Kernel>& p, typename boost::serialization::version_type flags)
    {
      split_free(ar, p, flags); 
    }

  }//end namespace serialization
}//end namespace boost
