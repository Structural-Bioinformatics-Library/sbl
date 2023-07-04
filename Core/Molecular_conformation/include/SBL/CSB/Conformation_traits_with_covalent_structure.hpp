#pragma once

#include <SBL/CSB/Conformation_traits.hpp>

#include <SBL/IO/Multiple_archives_serialization_xml_archive.hpp>

namespace SBL {
  namespace CSB {

    /*!
      \addtogroup Molecular_conformation-package
      @{
      \li <b> T_Conformation_with_covalent_structure </b> : provides the struct SBL::CSB::T_Conformation_with_covalent_structure which enhances a conformation with a covalent structure e.g. from the package \sbl_ref_package{Molecular_covalent_structure}. NB: the  covalent structure is used to compute the potential energy of a molecular conformation.
      @}
    */
    /*!
      \ingroup Molecular_conformation-ref-manual
      \tparam ConformationBase
      \tparam CovalentStructure
      \brief Class enhancing a conformation with a covalent structure e.g. from the package \sbl_ref_package{Molecular_covalent_structure}.
      \details Class enhancing a conformation with a covalent structure e.g. from the package \sbl_ref_package{Molecular_covalent_structure}. NB: the covalent structure is used to compute the potential energy of a molecular conformation.
    */
    template <class ConformationBase, class CovalentStructure>
    struct T_Conformation_with_covalent_structure
    {
      ConformationBase   conformation;
      CovalentStructure* covalent_structure;
      T_Conformation_with_covalent_structure() : conformation(), covalent_structure(NULL) {}
    };

    /*!
      \addtogroup Molecular_conformation-package
      @{
      \li <b> T_Conformation_traits<T_Conformation_with_covalent_structure<ConformationBase, CovalentStructure>>: Class specializing SBL::CSB::T_Conformation_traits by storing the conformation enhanced by a molecular covalent structure (SBL::CSB::T_Conformation_with_covalent_structure).
      @}
    */
    /*!
      \ingroup Molecular_conformation-ref-manual
      \tparam ConformationBase
      \tparam CovalentStructure
      \brief  Class specializing SBL::CSB::T_Conformation_traits by storing the conformation enhanced by a molecular covalent structure (SBL::CSB::T_Conformation_with_covalent_structure).
    */
    template <class ConformationBase, class CovalentStructure>
    class T_Conformation_traits<T_Conformation_with_covalent_structure<ConformationBase, CovalentStructure> >
    {


    public:

      typedef T_Conformation_traits
      <T_Conformation_with_covalent_structure<ConformationBase,
					      CovalentStructure> > Self; 
      
      typedef T_Conformation_with_covalent_structure
      <ConformationBase, CovalentStructure>                        Conformation;

      typedef T_Conformation_traits<ConformationBase>              Conformation_base_traits;
      
      typedef typename Conformation_base_traits::FT                FT;

      typedef CovalentStructure                                    Covalent_structure;
      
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
	C.covalent_structure = NULL;
	Conformation_base_traits::build(dim, begin, end,C.conformation);
      }

      template <class ConformationType>
      static void build(const ConformationType& C, ConformationType& c)
      {
	T_Conformation_traits<ConformationType>::build(T_Conformation_traits<ConformationType>::dimension(C),
						       T_Conformation_traits<ConformationType>::begin(C),
						       T_Conformation_traits<ConformationType>::end(C),
						       c);
      }

      static void set_covalent_structure(Conformation& C, Covalent_structure& S)
      {
	C.covalent_structure = &S;
      }

      static const Covalent_structure& get_covalent_structure(const Conformation& C)
      {
	return *C.covalent_structure;
      }

    };//end class T_Conformation_traits_with_covalent_structure
  }//end namespace CSB
}//end namespace SBL

namespace std {

  template <class ConformationBase, class CovalentStructure>
  std::ostream& operator<<(std::ostream& out, const SBL::CSB::T_Conformation_with_covalent_structure<ConformationBase, CovalentStructure>& C)
  {
    out << C.conformation;
    return out;
  }

  template <class ConformationBase, class CovalentStructure>
  std::istream& operator>>(std::istream& in, SBL::CSB::T_Conformation_with_covalent_structure<ConformationBase, CovalentStructure>& C)
  {
    in >> C.conformation;
    return in;
  }
} //end namespace std

namespace boost {
  namespace serialization {

    template<class Archive, class ConformationBase, class CovalentStructure>
    inline void serialize(Archive& ar,  SBL::CSB::T_Conformation_with_covalent_structure<ConformationBase, CovalentStructure>& p, typename boost::serialization::version_type flags)
    {
      boost::serialization::serialize(ar, p.conformation, flags);
    }
  } //end namespace serialization
} //end namespace boost
