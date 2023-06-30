#pragma once

#include <iostream>
#include <list>
#include <vector>
#include <fstream>

#include <boost/serialization/nvp.hpp>
#include <boost/serialization/split_free.hpp>

#include <SBL/CSB/Conformation_traits.hpp>

#include <SBL/IO/Multiple_archives_serialization_xml_archive.hpp>

namespace SBL {
  namespace CSB {
    /*!
      \addtogroup Molecular_conformation-package
      @{
        \li <b> T_Conformation_traits<std::vector<NT>> </b> : class specializing SBL::CSB::T_Conformation_traits by storing the conformation as a vector of coordinates of a user-specified type.
      @}
    */
    /*!
      \ingroup Molecular_conformation-ref-manual
      \tparam NT
      This class must also be documented
    */
/**
\sbl_add_package_main_class{Molecular_conformation, T_Conformation_traits, 
class specializing SBL::CSB::T_Conformation_traits by storing the conformation as a vector of coordinates of a user-specified type
}
*/
    template <class NT>
    class T_Conformation_traits<std::vector<NT>>
    {

    public:

      typedef T_Conformation_traits<std::vector<NT> >                       Self;

      typedef NT                                              FT;

      typedef std::vector<FT>                                 Conformation;

      typedef typename Conformation::const_iterator           Coordinates_const_iterator;

      /*!
       * \returns the number of elements in the conformation
       */
      static std::size_t dimension(const Conformation& C)
      {
	return C.size();
      }

      static Coordinates_const_iterator begin(const Conformation& C)
      {
	return C.begin();
      }

      static Coordinates_const_iterator end(const Conformation& C)
      {
	return C.end();
      }

      static const FT& at(const Conformation& C, std::size_t i)
      {
	assert(i < C.size());
	return C[i];
      }

      static FT& at(Conformation& C, std::size_t i)
      {
	assert(i < C.size());
	return C[i];
      }

      template <class InputIterator>
      static void build(std::size_t dim, InputIterator begin, InputIterator end, Conformation& C)
      {
	C = Conformation(begin, end);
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

namespace std 
{
  template <class FT>
  std::ostream& operator<<(std::ostream& out, const std::vector<FT>& C)
      {
	out << C.size();
	for(std::size_t i = 0; i < C.size(); i++)
	  out << " " << C[i];
	return out;
      }

  template <class FT>
  std::istream& operator>>(std::istream& in, std::vector<FT>& C)
  {
    std::size_t dim;
    in >> dim;
    if(dim == 0)
      return in;
    C.reserve(dim);
    C.resize(dim);
    std::size_t i = 0;
    while(i < dim && !in.eof())
      {
	in >> C[i];
	i++;
      }
    if(i < dim)
      C.clear();
    return in;
  }

}

namespace boost 
{

  namespace serialization
  {
    
    template <class Archive, class FT>
    inline void save(Archive& ar, const std::vector<FT>& p, typename boost::serialization::version_type flags)
    {
      if(!SBL::IO::is_main_archive(ar))
      	{
      	  std::list<FT> coords(SBL::CSB::T_Conformation_traits<std::vector<FT> >::begin(p),
			       SBL::CSB::T_Conformation_traits<std::vector<FT> >::end(p));
      	  ar & boost::serialization::make_nvp("coordinates", coords);
      	}
    }

    template <class Archive, class FT>
    inline void load(Archive& ar,  std::vector<FT>& p, typename boost::serialization::version_type flags)
    {
      if(!SBL::IO::is_main_archive(ar))
      	{
      	  std::list<double> coords;
      	  ar & boost::serialization::make_nvp("coordinates", coords);
	  SBL::CSB::T_Conformation_traits<std::vector<FT> >::build(coords.size(), coords.begin(), coords.end(), p);
      	}
    }
    template<class Archive, class FT>
    inline void serialize(Archive& ar,  std::vector<FT>& p, typename boost::serialization::version_type flags)
    {
      split_free(ar, p, flags); 
    }
    
  }//end namespace serialization
}//end namespace boost
