#ifndef _SBL_MODELS_ELEVATED_SAMPLE_WITH_IMPLICIT_HEIGHT_HPP_
#define _SBL_MODELS_ELEVATED_SAMPLE_WITH_IMPLICIT_HEIGHT_HPP_

#ifndef _SBL_MODELS_ELEVATED_SAMPLE_HPP_
#include <SBL/Models/Elevated_sample.hpp>
#endif

namespace SBL
{
  namespace Models
  {

    //List of classes
    template <class HeightFunctor, class SampleRep, class HeightType> class T_Elevated_sample_with_implicit_height;

    template <class HeightFunctor, class SampleRep = SBL::Models::T_Sample_as_point_d<>, class HeightType = typename SampleRep::Kernel::FT>
    class T_Elevated_sample_with_implicit_height : public T_Elevated_sample<SampleRep, HeightType>
    {


    public:

      typedef T_Elevated_sample_with_implicit_height<HeightFunctor, SampleRep, HeightType> Self;

      typedef T_Elevated_sample<SampleRep, HeightType>                                     Base;

    private:

      HeightFunctor m_height_functor;

    public:

      inline T_Elevated_sample_with_implicit_height(void);

      inline T_Elevated_sample_with_implicit_height(const Base& other);

      inline T_Elevated_sample_with_implicit_height(const Self& other);

      template <class InputIterator>
      inline T_Elevated_sample_with_implicit_height(unsigned dim, InputIterator begin, InputIterator end);

    public:
      
      inline void set_height(void)
      {
	Base::set_height(this->m_height_functor(*this));
      }
      
      inline void set_height(const HeightType& height)
      {
	this->set_height();
      }

    };//end class T_Elevated_sample

    //Implementation

    template <class HeightFunctor, class SampleRep, class HeightType> 
    T_Elevated_sample_with_implicit_height<HeightFunctor, SampleRep, HeightType>::
    T_Elevated_sample_with_implicit_height(void)
    {
    }

    template <class HeightFunctor, class SampleRep, class HeightType> 
    T_Elevated_sample_with_implicit_height<HeightFunctor, SampleRep, HeightType>::
    T_Elevated_sample_with_implicit_height(const Self& other)
    : Base(other)
    {
      if(!Base::has_height())
	this->set_height();
    }

    template <class HeightFunctor, class SampleRep, class HeightType> 
    T_Elevated_sample_with_implicit_height<HeightFunctor, SampleRep, HeightType>::
    T_Elevated_sample_with_implicit_height(const Base& other)
    : Base(other)
    {
      if(!Base::has_height())
	this->set_height();
    }

    template <class HeightFunctor, class SampleRep, class HeightType> 
    template <class InputIterator>
    T_Elevated_sample_with_implicit_height<HeightFunctor, SampleRep, HeightType>::
    T_Elevated_sample_with_implicit_height(unsigned dim, InputIterator begin, InputIterator end)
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
    template<class Archive, class HeightFunctor, class SampleRep, class HeightType>
    inline void serialize(Archive& ar,  SBL::Models::T_Elevated_sample_with_implicit_height<HeightFunctor, SampleRep, HeightType>& p, typename boost::serialization::version_type flags)
    {
      boost::serialization::serialize(ar, boost::serialization::base_object<SBL::Models::T_Elevated_sample<SampleRep, HeightType> >(p), flags);
    }
  }//end namespace serialization

}//end namespace boost

#endif
