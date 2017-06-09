#ifndef _SBL_MODELS_CONFORMATION_WITH_COVALENT_STRUCTURE_HPP_
#define _SBL_MODELS_CONFORMATION_WITH_COVALENT_STRUCTURE_HPP_

#ifndef _SBL_MODELS_GEOMETRIC_CONFORMATION_TRAITS_HPP_
#include <SBL/Models/Geometric_conformation_traits.hpp>
#endif

namespace SBL
{
  namespace Models
  {

    //List of classes
    template <class ConformationBase, class CovalentStructure> class T_Conformation_with_covalent_structure;
    template <class CovalentStructure, class ConformationTraitsBase> class T_Conformation_with_covalent_structure_traits;

    template <class ConformationBase, class CovalentStructure>
    class T_Conformation_with_covalent_structure : public ConformationBase
    {


    public:

      typedef T_Conformation_with_covalent_structure<ConformationBase, CovalentStructure> Self; 
      
      typedef ConformationBase                                                            Base;

      typedef typename Base::FT FT;

      typedef CovalentStructure                                                           Covalent_structure;
      
    private:

      const Covalent_structure* m_structure;

    public:

      inline T_Conformation_with_covalent_structure(void);

      inline T_Conformation_with_covalent_structure(const Base& other);

      template <class InputIterator>
      inline T_Conformation_with_covalent_structure(unsigned dim, InputIterator begin, InputIterator end);
      
    public:

      void set_covalent_structure(const Covalent_structure& structure)
      {
	this->m_structure = &structure;
      }

      const Covalent_structure& get_covalent_structure(void)const
      {
	return *this->m_structure;
      }

      friend std::istream& operator>>(std::istream& in, Self& other)
      {
	in >> (ConformationBase&)other;
	return in;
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

    };//end class T_Conformation_with_covalent_structure

    template <class CovalentStructure,
	      class ConformationTraitsBase = SBL::Models::T_Geometric_conformation_traits<> >
    class T_Conformation_with_covalent_structure_traits
    {

    public:

      typedef T_Conformation_with_covalent_structure_traits<CovalentStructure, ConformationTraitsBase> Self;

      typedef CovalentStructure                                                                        Covalent_structure;
      
      typedef typename ConformationTraitsBase::Geometric_kernel::FT                                         FT;

      typedef typename ConformationTraitsBase::Geometric_kernel                                     Geometric_kernel;

      typedef T_Conformation_with_covalent_structure<typename ConformationTraitsBase::Conformation,
						     CovalentStructure>                             Conformation;

    };//end class T_Conformation_with_covalent_structure_traits

    //Implementation

    template <class ConformationBase, class CovalentStructure>
    T_Conformation_with_covalent_structure<ConformationBase, CovalentStructure>::
    T_Conformation_with_covalent_structure(void)
      : Base(),
	m_structure(NULL)
    {
    }

    template <class ConformationBase, class CovalentStructure>
    T_Conformation_with_covalent_structure<ConformationBase, CovalentStructure>::
    T_Conformation_with_covalent_structure(const Base& other)
      : Base(other),
	m_structure(NULL)
    {
    }

    template <class ConformationBase, class CovalentStructure>
    template <class InputIterator>
    T_Conformation_with_covalent_structure<ConformationBase, CovalentStructure>::
    T_Conformation_with_covalent_structure(unsigned dim, InputIterator begin, InputIterator end)
      : Base(dim, begin, end),
	m_structure(NULL)
    {
    }

  }//end namespace Models

}//end namespace SBL

namespace boost 
{

  namespace serialization
  {
    template<class Archive, class ConformationBase, class CovalentStructure>
    inline void serialize(Archive& ar,  SBL::Models::T_Conformation_with_covalent_structure<ConformationBase, CovalentStructure>& p, typename boost::serialization::version_type flags)
    {
      boost::serialization::serialize(ar, boost::serialization::base_object<ConformationBase>(p), flags);
    }
  }//end namespace serialization

}//end namespace boost

#endif
