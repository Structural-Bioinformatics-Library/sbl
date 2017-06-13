#ifndef _SBL_MODELS_CONFORMATION_WITH_HEIGHT_TRAITS_HPP_
#define _SBL_MODELS_CONFORMATION_WITH_HEIGHT_TRAITS_HPP_

#ifndef _SBL_MODELS_GEOMETRIC_CONFORMATION_TRAITS_HPP_
#include <SBL/Models/Geometric_conformation_traits.hpp>
#endif

namespace SBL
{
  namespace Models
  {

    //List of classes
    template <class ConformationBase, class HeightType> class T_Conformation_with_height;
    template <class ConformationBase, class HeightType> class T_Conformation_with_height_traits;

    template <class ConformationBase, class HeightType>
    class T_Conformation_with_height : public ConformationBase
    {


    public:

      typedef T_Conformation_with_height<ConformationBase, HeightType>     Self;

      typedef ConformationBase                                             Base;

      typedef typename Base::FT                                            FT;

      typedef HeightType                                                   Height_type;

    private:

      HeightType m_height;

      bool       m_has_height;

    public:

      inline T_Conformation_with_height(void);

      inline T_Conformation_with_height(const Base& other);

      inline T_Conformation_with_height(const Base& other, const HeightType& height);

      inline T_Conformation_with_height(const Self& other);

      template <class InputIterator>
      inline T_Conformation_with_height(unsigned dim, InputIterator begin, InputIterator end);

      template <class InputIterator>
      inline T_Conformation_with_height(unsigned dim, InputIterator begin, InputIterator end, const HeightType& height);

    public:

      inline bool has_height(void)const
      {
	return this->m_has_height;
      }

      inline const HeightType& get_height(void)const;

      inline void set_height(const HeightType& height);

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

    };//end class T_Conformation_with_height

    template <class ConformationTraitsBase = SBL::Models::T_Geometric_conformation_traits<>, class HeightType = typename ConformationTraitsBase::FT>
    class T_Conformation_with_height_traits
    {

    public:

      typedef T_Conformation_with_height_traits<ConformationTraitsBase, HeightType>      Self;

      typedef HeightType                                                                 Height_type;

      typedef typename ConformationTraitsBase::FT                                        FT;

      typedef typename ConformationTraitsBase::Geometric_kernel                          Geometric_kernel;

      typedef T_Conformation_with_height<typename ConformationTraitsBase::Conformation,
					 HeightType>                                     Conformation;

    };//end class T_Conformation_with_height_traits

    //Implementation

    template <class ConformationBase, class HeightType> 
    T_Conformation_with_height<ConformationBase, HeightType>::
    T_Conformation_with_height(void)
    : Base(),
      m_height(0),
      m_has_height(false)
    {
    }

    template <class ConformationBase, class HeightType> 
    T_Conformation_with_height<ConformationBase, HeightType>::
    T_Conformation_with_height(const Self& other)
    : Base(other),
      m_height(other.has_height() ? other.get_height() : 0),
      m_has_height(other.has_height())
    {
    }

    template <class ConformationBase, class HeightType> 
    T_Conformation_with_height<ConformationBase, HeightType>::
    T_Conformation_with_height(const Base& other)
    : Base(other),
      m_height(0),
      m_has_height(false)
    {
    }

    template <class ConformationBase, class HeightType> 
    T_Conformation_with_height<ConformationBase, HeightType>::
    T_Conformation_with_height(const Base& other, const HeightType& height)
    : Base(other),
      m_height(height),
      m_has_height(true)
    {
    }

    template <class ConformationBase, class HeightType> 
    template <class InputIterator>
    T_Conformation_with_height<ConformationBase, HeightType>::
    T_Conformation_with_height(unsigned dim, InputIterator begin, InputIterator end)
    : Base(dim, begin, end),
      m_height(0),
      m_has_height(false)
    {
    }

    template <class ConformationBase, class HeightType> 
    template <class InputIterator>
    T_Conformation_with_height<ConformationBase, HeightType>::
    T_Conformation_with_height(unsigned dim, InputIterator begin, InputIterator end, const HeightType& height)
    : Base(dim, begin, end),
      m_height(height),
      m_has_height(true)
    {
    }

    template <class ConformationBase, class HeightType> 
    const HeightType&
    T_Conformation_with_height<ConformationBase, HeightType>::
    get_height(void)const
    {
      assert(this->has_height());
      return this->m_height;
    }

    template <class ConformationBase, class HeightType> 
    void
    T_Conformation_with_height<ConformationBase, HeightType>::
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
    
    template <class Archive, class ConformationBase, class HeightType>
    inline void save(Archive& ar, const SBL::Models::T_Conformation_with_height<ConformationBase, HeightType>& p, typename boost::serialization::version_type flags)
    {
      boost::serialization::save(ar, boost::serialization::base_object<ConformationBase>(p), flags);
      HeightType h = p.get_height();
      ar & boost::serialization::make_nvp("height", h);
    }

    template <class Archive, class ConformationBase, class HeightType>
    inline void load(Archive& ar,  SBL::Models::T_Conformation_with_height<ConformationBase, HeightType>& p, typename boost::serialization::version_type flags)
    {
      boost::serialization::load(ar, boost::serialization::base_object<ConformationBase>(p), flags);
      HeightType h;
      ar & boost::serialization::make_nvp("height", h);
      p.set_height(h);
    }

    template<class Archive, class ConformationBase, class HeightType>
    inline void serialize(Archive& ar,  SBL::Models::T_Conformation_with_height<ConformationBase, HeightType>& p, typename boost::serialization::version_type flags)
    {
      split_free(ar, p, flags); 
    }

  }//end namespace serialization

}//end namespace boost

#endif
