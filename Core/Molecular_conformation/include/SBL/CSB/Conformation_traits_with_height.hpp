#pragma once

#include <SBL/CSB/Conformation_traits.hpp>

namespace SBL {
  namespace CSB {

    /*!
      \addtogroup Molecular_conformation-package
      @{
        \li <b> T_Conformation_with_height </b>: provides the struct SBL::CSB::T_Conformation_with_implicit_height which enhances a conformation with coordinates by adding a height.
      @}
    */

    /*!
      \ingroup Molecular_conformation-ref-manual
      \tparam ConformationBase A conformation with coordinates
      \tparam HeightType A numerical type encoding the height of the conformation
      provides the struct SBL::CSB::T_Conformation_with_implicit_height which enhances a conformation with coordinates by adding a height.
    */
    template <class ConformationBase, class HeightType>
    struct T_Conformation_with_height
    {
      ConformationBase   conformation;
      HeightType         height = 0;
      bool               has_height = false;
      T_Conformation_with_height() {}
    };
    /*!
      \addtogroup Molecular_conformation-package
      @{
        \li <b> T_Conformation_traits<T_Conformation_with_height<ConformationBase, HeightType>> </b>: provides the struct SBL::CSB::T_Conformation_with_height which enhances a conformation with coordinates by adding  a height; this class then used to specialize SBL::CSB::T_Conformation_traits.
      @}
    */
    /*!
      \ingroup Molecular_conformation-ref-manual
      \tparam ConformationBase A conformation with coordinates
      \tparam HeightType A numerical type encoding the height of the conformation
      Class specializing SBL::CSB::T_Conformation_traits by storing the conformation enhanced by a height. (SBL::CSB::T_Conformation_with_height).
    */
    template <class ConformationBase, class HeightType>
    class T_Conformation_traits<T_Conformation_with_height<ConformationBase, HeightType>>
    {

    public:

      typedef T_Conformation_traits
      <T_Conformation_with_height<ConformationBase, HeightType> > Self;

      typedef T_Conformation_traits<ConformationBase>             Conformation_base_traits;
      
      typedef T_Conformation_with_height
      <ConformationBase, HeightType>                              Conformation;
      
      typedef typename Conformation_base_traits::FT               FT;

      typedef HeightType                                          Height_type;
      
      typedef typename Conformation_base_traits::
	Coordinates_const_iterator                                Coordinates_const_iterator;

      
    public:

      static std::size_t dimension(const Conformation& C)
      {
	return Conformation_base_traits::dimension(C.conformation);
      }

      static Coordinates_const_iterator begin(const Conformation& C)
      {
	return Conformation_base_traits::begin(C.conformation);
      }

      static Coordinates_const_iterator end(const Conformation& C)
      {
	return Conformation_base_traits::end(C.conformation);
      }

      static const FT& at(const Conformation& C, std::size_t i)
      {
	return Conformation_base_traits::at(C.conformation, i);
      }

      static FT& at(Conformation& C, std::size_t i)
      {
	return Conformation_base_traits::at(C.conformation, i);
      }

      template <class InputIterator>
      static void build(std::size_t dim, InputIterator begin, InputIterator end, Conformation& C)
      {
	C.has_height = false;
	C.height = 0;
	Conformation_base_traits::build(dim, begin, end, C.conformation);
      }

      template <class ConformationType>
      static void build(const ConformationType& C, const ConformationType& c)
      {
	T_Conformation_traits<ConformationType>::build(T_Conformation_traits<ConformationType>::dimension(C),
						       T_Conformation_traits<ConformationType>::begin(C),
						       T_Conformation_traits<ConformationType>::end(C),
						       c);
      }

      static bool has_height(const Conformation& C)
      {
	return C.has_height;
      }

      static void set_height(Conformation& C, const HeightType& height)
      {
	C.height = height;
	C.has_height = true;
      }

      static const HeightType& get_height(Conformation& C)
      {
	assert(C.has_height);
	return C.height;
      }
      
    };//end class T_Conformation_traits_with_height

  }//end namespace CSB
}//end namespace SBL

namespace std {

  template <class ConformationBase, class FT>
  std::ostream& operator<<(std::ostream& out, const SBL::CSB::T_Conformation_with_height<ConformationBase, FT>& C)
  {
    out << C.conformation;
    return out;
  }

  template <class ConformationBase, class FT>
  std::istream& operator>>(std::istream& in, SBL::CSB::T_Conformation_with_height<ConformationBase, FT>& C)
  {
    in >> C.conformation;
    return in;
  }
}   

namespace boost {
  namespace serialization {
    
    template <class Archive, class ConformationBase, class HeightType>
    inline void save(Archive& ar, const SBL::CSB::T_Conformation_with_height<ConformationBase, HeightType>& p, typename boost::serialization::version_type flags)
    {
      boost::serialization::save(ar, p.conformation, flags);
      ar & boost::serialization::make_nvp("height", p.height);
    }

    template <class Archive, class ConformationBase, class HeightType>
    inline void load(Archive& ar,  SBL::CSB::T_Conformation_with_height<ConformationBase, HeightType>& p, typename boost::serialization::version_type flags)
    {
      boost::serialization::load(ar, p.conformation, flags);
      HeightType h;
      ar & boost::serialization::make_nvp("height", h);
      p.height = h;
      p.has_height = true;
    }

    template<class Archive, class ConformationBase, class HeightType>
    inline void serialize(Archive& ar,  SBL::CSB::T_Conformation_with_height<ConformationBase, HeightType>& p, typename boost::serialization::version_type flags)
    {
      split_free(ar, p, flags); 
    }

  }//end namespace serialization
}//end namespace boost
