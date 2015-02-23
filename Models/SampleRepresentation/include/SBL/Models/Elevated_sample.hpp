#ifndef _SBL_MODELS_ELEVATED_SAMPLE_HPP_
#define _SBL_MODELS_ELEVATED_SAMPLE_HPP_

#ifndef _SBL_MODELS_SAMPLE_AS_POINT_D_HPP_
#include <SBL/Models/Sample_as_point_d.hpp>
#endif

#ifndef _BOOST_SERIALIZATION_SPIT_FREE_HPP_
#define _BOOST_SERIALIZATION_SPIT_FREE_HPP_
#include <boost/serialization/split_free.hpp>
#endif

namespace SBL
{
  namespace Models
  {

    //List of classes
    template <class SampleRep, class HeightType> class T_Elevated_sample;

    template <class SampleRep = SBL::Models::T_Sample_as_point_d<>, class HeightType = typename SampleRep::Kernel::FT>
    class T_Elevated_sample : public SampleRep
    {


    public:

      typedef T_Elevated_sample<SampleRep, HeightType>      Self;

      typedef SampleRep                                     Base;

    private:

      HeightType m_height;

      bool       m_has_height;

      static HeightType s_delta_height_threshold;

    public:

      inline T_Elevated_sample(void);

      inline T_Elevated_sample(const Base& other);

      inline T_Elevated_sample(const Base& other, const HeightType& height);

      inline T_Elevated_sample(const Self& other);

      template <class InputIterator>
      inline T_Elevated_sample(unsigned dim, InputIterator begin, InputIterator end);

      template <class InputIterator>
      inline T_Elevated_sample(unsigned dim, InputIterator begin, InputIterator end, const HeightType& height);

    public:

      inline bool has_height(void)const
      {
	return this->m_has_height;
      }

      inline const HeightType& get_height(void)const;

      inline void set_height(const HeightType& height);

      inline static const HeightType& get_delta_height_threshold(void)
      {
	return Self::s_delta_height_threshold;
      }

      inline static void set_delta_height_threshold(const HeightType& threshold)
      {
	Self::s_delta_height_threshold = threshold;
      }

    };//end class T_Elevated_sample

    //Implementation

    template <class SampleRep, class HeightType> 
    HeightType T_Elevated_sample<SampleRep, HeightType>::s_delta_height_threshold = 0.01;

    template <class SampleRep, class HeightType> 
    T_Elevated_sample<SampleRep, HeightType>::
    T_Elevated_sample(void)
    : Base(),
      m_height(0),
      m_has_height(false)
    {
    }

    template <class SampleRep, class HeightType> 
    T_Elevated_sample<SampleRep, HeightType>::
    T_Elevated_sample(const Self& other)
    : Base(other),
      m_height(other.has_height() ? other.get_height() : 0),
      m_has_height(other.has_height())
    {
    }

    template <class SampleRep, class HeightType> 
    T_Elevated_sample<SampleRep, HeightType>::
    T_Elevated_sample(const Base& other)
    : Base(other),
      m_height(0),
      m_has_height(false)
    {
    }

    template <class SampleRep, class HeightType> 
    T_Elevated_sample<SampleRep, HeightType>::
    T_Elevated_sample(const Base& other, const HeightType& height)
    : Base(other),
      m_height(height),
      m_has_height(true)
    {
    }

    template <class SampleRep, class HeightType> 
    template <class InputIterator>
    T_Elevated_sample<SampleRep, HeightType>::
    T_Elevated_sample(unsigned dim, InputIterator begin, InputIterator end)
    : Base(dim, begin, end),
      m_height(0),
      m_has_height(false)
    {
    }

    template <class SampleRep, class HeightType> 
    template <class InputIterator>
    T_Elevated_sample<SampleRep, HeightType>::
    T_Elevated_sample(unsigned dim, InputIterator begin, InputIterator end, const HeightType& height)
    : Base(dim, begin, end),
      m_height(height),
      m_has_height(true)
    {
    }

    template <class SampleRep, class HeightType> 
    const HeightType&
    T_Elevated_sample<SampleRep, HeightType>::
    get_height(void)const
    {
      assert(this->has_height());
      return this->m_height;
    }

    template <class SampleRep, class HeightType> 
    void
    T_Elevated_sample<SampleRep, HeightType>::
    set_height(const HeightType& height)
    {
      this->m_has_height = true;;
      this->m_height = height;
    }

  }//end namespace Models

}//end namespace SBL

namespace boost 
{

  namespace serialization
  {
    
    template <class Archive, class SampleRep, class HeightType>
    inline void save(Archive& ar, const SBL::Models::T_Elevated_sample<SampleRep, HeightType>& p, typename boost::serialization::version_type flags)
    {
      ar & boost::serialization::make_nvp("sample", boost::serialization::base_object<SampleRep>(p));
      // bool has_height = p.has_height();
      // ar & boost::serialization::make_nvp("has_height", has_height);
      // if(p.has_height())
      // 	{
      HeightType h = p.get_height();
      ar & boost::serialization::make_nvp("height", h);
	// }
    }

    template <class Archive, class SampleRep, class HeightType>
    inline void load(Archive& ar,  SBL::Models::T_Elevated_sample<SampleRep, HeightType>& p, typename boost::serialization::version_type flags)
    {
      ar & boost::serialization::make_nvp("sample", boost::serialization::base_object<SampleRep>(p));
      // bool has_height;
      // ar & boost::serialization::make_nvp("has_height", has_height);
      // if(has_height)
      // 	{
	  HeightType h;
	  ar & boost::serialization::make_nvp("height", h);
	  p.set_height(h);
	// }
    }

    template<class Archive, class SampleRep, class HeightType>
    inline void serialize(Archive& ar,  SBL::Models::T_Elevated_sample<SampleRep, HeightType>& p, typename boost::serialization::version_type flags)
    {
      split_free(ar, p, flags); 
    }

  }//end namespace serialization

}//end namespace boost

#endif
