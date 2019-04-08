#ifndef _SBL_MODELS_CONFORMATION_TRAITS_VECTOR_SPECIALIZED_HPP_
#define _SBL_MODELS_CONFORMATION_TRAITS_VECTOR_SPECIALIZED_HPP_

#ifndef _STL_IOSTREAM_H_
#define _STL_IOSTREAM_H_
#include <iostream>
#endif

#ifndef _STL_LIST_H_
#define _STL_LIST_H_
#include <list>
#endif

#ifndef _STL_VECTOR_H_
#define _STL_VECTOR_H_
#include <vector>
#endif

#ifndef _STL_FSTREAM_H_
#define _STL_FSTREAM_H_
#include <fstream>
#endif

#ifndef _SBL_IO_MULTIPLE_ARCHIVES_SERIALIZATION_XML_ARCHIVE_HPP_
#include <SBL/IO/Multiple_archives_serialization_xml_archive.hpp>
#endif

#ifndef _BOOST_SERIALIZATION_NVP_HPP_
#define _BOOST_SERIALIZATION_NVP_HPP_
#include <boost/serialization/nvp.hpp>
#endif

#ifndef _BOOST_SERIALIZATION_SPLIT_FREE_HPP_
#define _BOOST_SERIALIZATION_SPLIT_FREE_HPP_
#include <boost/serialization/split_free.hpp>
#endif

#ifndef _SBL_MODELS_CONFORMATION_TRAITS_HPP_
#include <SBL/Models/Conformation_traits.hpp>
#endif

namespace SBL
{
  namespace Models
  {

    template <class NT>
    struct T_Conformation_as_vector : public std::vector<NT>
    {
      T_Conformation_as_vector() : std::vector<NT>() {}
      template <class InputIterator>
      T_Conformation_as_vector(InputIterator begin, InputIterator end) : std::vector<NT>(begin, end) {}
    };
    
    template <class NT>
    class T_Conformation_traits<T_Conformation_as_vector<NT> >
    {

    public:

      typedef T_Conformation_traits<T_Conformation_as_vector<NT> >                       Self;

      typedef NT                                              FT;

      typedef T_Conformation_as_vector<FT>                    Conformation;
      
      typedef typename Conformation::const_iterator           Coordinates_const_iterator;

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
    
  }//end namespace Models

}//end namespace SBL

namespace std 
{
  template <class FT>
  std::ostream& operator<<(std::ostream& out, const SBL::Models::T_Conformation_as_vector<FT>& C)
      {
	out << C.size();
	for(std::size_t i = 0; i < C.size(); i++)
	  out << " " << C[i];
	return out;
      }

  template <class FT>
  std::istream& operator>>(std::istream& in, SBL::Models::T_Conformation_as_vector<FT>& C)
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
    inline void save(Archive& ar, const SBL::Models::T_Conformation_as_vector<FT>& p, typename boost::serialization::version_type flags)
    {
      if(!SBL::IO::is_main_archive(ar))
      	{
      	  std::list<FT> coords(SBL::Models::T_Conformation_traits<SBL::Models::T_Conformation_as_vector<FT> >::begin(p),
			       SBL::Models::T_Conformation_traits<SBL::Models::T_Conformation_as_vector<FT> >::end(p));
      	  ar & boost::serialization::make_nvp("coordinates", coords);
      	}
    }

    template <class Archive, class FT>
    inline void load(Archive& ar,  SBL::Models::T_Conformation_as_vector<FT>& p, typename boost::serialization::version_type flags)
    {
      if(!SBL::IO::is_main_archive(ar))
      	{
      	  std::list<double> coords;
      	  ar & boost::serialization::make_nvp("coordinates", coords);
	  SBL::Models::T_Conformation_traits<SBL::Models::T_Conformation_as_vector<FT> >::build(coords.size(), coords.begin(), coords.end(), p);
      	}
    }
    template<class Archive, class FT>
    inline void serialize(Archive& ar,  SBL::Models::T_Conformation_as_vector<FT>& p, typename boost::serialization::version_type flags)
    {
      split_free(ar, p, flags); 
    }
    
  }//end namespace serialization

}//end namespace boost

#endif
