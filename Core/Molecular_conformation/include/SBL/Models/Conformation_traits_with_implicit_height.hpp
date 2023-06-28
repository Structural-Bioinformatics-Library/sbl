#ifndef _SBL_MODELS_CONFORMATION_TRAITS_WITH_IMPLICIT_HEIGHT_HPP_
#define _SBL_MODELS_CONFORMATION_TRAITS_WITH_IMPLICIT_HEIGHT_HPP_

#ifndef _SBL_MODELS_CONFORMATION_TRAITS_HPP_
#include <SBL/Models/Conformation_traits.hpp>
#endif

#ifndef _SBL_MODELS_CONFORMATION_TRAITS_WITH_HEIGHT_HPP_
#include <SBL/Models/Conformation_traits_with_height.hpp>
#endif

namespace SBL
{
  namespace Models
  {

    template <class ConformationBase, class HeightFunctor>
    struct T_Conformation_with_implicit_height
    {
      ConformationBase   conformation;
      typename HeightFunctor::FT height;
      bool               has_height;
      HeightFunctor      height_functor;
      T_Conformation_with_implicit_height() : conformation(), height(0), has_height(false), height_functor() {}
    };

    template <class HeightFunctor, class ConformationBase>
    class T_Conformation_traits<T_Conformation_with_implicit_height<ConformationBase, HeightFunctor> >
    {

    public:

      typedef T_Conformation_traits
      <T_Conformation_with_implicit_height
       <ConformationBase, HeightFunctor> >                        Self;

      typedef T_Conformation_traits<ConformationBase>             Conformation_base_traits;
      
      typedef T_Conformation_with_implicit_height
      <ConformationBase, HeightFunctor>                           Conformation;
      
      typedef typename Conformation_base_traits::FT               FT;

      typedef typename HeightFunctor::FT                          Height_type;
      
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
	Conformation_base_traits::build(dim, begin, end, C.conformation);
	C.height = C.height_functor(C.conformation);
	C.has_height = true;
      }
      
      template <class ConformationType>
      static void build(const ConformationType& C, ConformationType& c)
      {
	T_Conformation_traits<ConformationType>::build(T_Conformation_traits<ConformationType>::dimension(C),
						       T_Conformation_traits<ConformationType>::begin(C),
						       T_Conformation_traits<ConformationType>::end(C),
						       c);
      }
      
      static const Height_type& get_height(Conformation& C)
      {
	if(!C.has_height)
	  {
	    C.height = C.height_functor(C.conformation);
	    C.has_height = true;
	  }
	return C.height;
      }
      
    };
      
  }//end namespace Models

}//end namespace SBL

namespace std
{

  template <class ConformationBase, class HeightFunctor>
  std::ostream& operator<<(std::ostream& out, const SBL::Models::T_Conformation_with_implicit_height<ConformationBase, HeightFunctor>& C)
  {
    out << C.conformation;
    return out;
  }

  template <class ConformationBase, class HeightFunctor>
  std::istream& operator>>(std::istream& in, SBL::Models::T_Conformation_with_implicit_height<ConformationBase, HeightFunctor>& C)
  {
    in >> C.conformation;
    return in;
  }
}   

namespace boost 
{

  namespace serialization
  {
    template<class Archive, class HeightFunctor, class ConformationBase>
    inline void serialize(Archive& ar,  SBL::Models::T_Conformation_with_implicit_height<HeightFunctor, ConformationBase>& p, typename boost::serialization::version_type flags)
    {
      boost::serialization::serialize(ar, boost::serialization::base_object<SBL::Models::T_Conformation_with_height<ConformationBase, typename HeightFunctor::FT> >(p), flags);
    }
  }//end namespace serialization

}//end namespace boost

#endif
