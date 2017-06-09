#ifndef _SBL_MODELS_CONFORMATION_WITH_IMPLICIT_HEIGHT_TRAITS_HPP_
#define _SBL_MODELS_CONFORMATION_WITH_IMPLICIT_HEIGHT_TRAITS_HPP_

#ifndef _SBL_MODELS_CONFORMATION_WITH_HEIGHT_TRAITS_HPP_
#include <SBL/Models/Conformation_with_height_traits.hpp>
#endif

namespace SBL
{
  namespace Models
  {

    //List of classes
    template <class HeightFunctor, class ConformationBase> class T_Conformation_with_implicit_height;
    template <class HeightFunctor, class ConformationBaseTraits> class T_Conformation_with_implicit_height_traits;

    template <class HeightFunctor, class ConformationBase>
    class T_Conformation_with_implicit_height : public T_Conformation_with_height<ConformationBase, typename HeightFunctor::FT>
    {


    public:

      typedef T_Conformation_with_implicit_height<HeightFunctor, ConformationBase>     Self;

      typedef T_Conformation_with_height<ConformationBase, typename HeightFunctor::FT> Base;

      typedef typename Base::FT FT;

    private:

      HeightFunctor m_height_functor;

    public:

      inline T_Conformation_with_implicit_height(void);

      inline T_Conformation_with_implicit_height(const Base& other);

      inline T_Conformation_with_implicit_height(const Self& other);

      template <class InputIterator>
      inline T_Conformation_with_implicit_height(unsigned dim, InputIterator begin, InputIterator end);

    public:
      
      inline void set_height(void)
      {
	Base::set_height(this->m_height_functor(*this));
      }
      
      inline void set_height(const typename Base::Height_type& height)
      {
	this->set_height();
      }

      Self operator-(const Self& other)const
      {
	return Self((ConformationBase)*this - (ConformationBase)other);
      }

      Self operator+(const Self& other)const
      {
	return Self((ConformationBase)*this + (ConformationBase)other);
      }


      Self operator/(const FT& b)const
      {
	return Self((ConformationBase)*this/b);
      }

    };//end class T_Conformation_with_implicit_height

    template <class HeightFunctor, class ConformationTraitsBase = SBL::Models::T_Geometric_conformation_traits<> >
    class T_Conformation_with_implicit_height_traits
    {

    public:

      typedef T_Conformation_with_implicit_height_traits<HeightFunctor, ConformationTraitsBase>  Self;

      typedef HeightFunctor                                                                      Height_functor;

      typedef typename Height_functor::FT                                                        Height_type;

      typedef typename ConformationTraitsBase::FT                                                FT;

      typedef typename ConformationTraitsBase::Geometric_kernel                                  Geometric_kernel;

      typedef T_Conformation_with_implicit_height<Height_functor,
						  typename ConformationTraitsBase::Conformation> Conformation;

    };//end class T_Conformation_with_implicit_height_traits

    //Implementation

    template <class HeightFunctor, class ConformationBase> 
    T_Conformation_with_implicit_height<HeightFunctor, ConformationBase>::
    T_Conformation_with_implicit_height(void)
    {
    }

    template <class HeightFunctor, class ConformationBase> 
    T_Conformation_with_implicit_height<HeightFunctor, ConformationBase>::
    T_Conformation_with_implicit_height(const Self& other)
    : Base(other)
    {
      if(!Base::has_height())
	this->set_height();
    }

    template <class HeightFunctor, class ConformationBase> 
    T_Conformation_with_implicit_height<HeightFunctor, ConformationBase>::
    T_Conformation_with_implicit_height(const Base& other)
    : Base(other)
    {
      if(!Base::has_height())
	this->set_height();
    }

    template <class HeightFunctor, class ConformationBase> 
    template <class InputIterator>
    T_Conformation_with_implicit_height<HeightFunctor, ConformationBase>::
    T_Conformation_with_implicit_height(unsigned dim, InputIterator begin, InputIterator end)
    : Base(dim, begin, end)
    {
      if(!Base::has_height())
	this->set_height();
    }

  }//end namespace Models

}//end namespace SBL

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
