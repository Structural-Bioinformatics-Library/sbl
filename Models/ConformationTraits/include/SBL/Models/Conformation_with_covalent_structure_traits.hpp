#ifndef _SBL_MODELS_CONFORMATION_WITH_COVALENT_STRUCTURE_HPP_
#define _SBL_MODELS_CONFORMATION_WITH_COVALENT_STRUCTURE_HPP_

#ifndef _SBL_MODELS_GEOMETRIC_CONFORMATION_TRAITS_HPP_
#include <SBL/Models/Geometric_conformation_traits.hpp>
#endif

#ifndef _SBL_MODELS_GEOMETRIC_PARTICLE_TRAITS_HPP_
#include <SBL/Models/Geometric_particle_traits.hpp>
#endif

#ifndef _SBL_CSB_MOLECULAR_COVALENT_STRUCTURE_HPP_
#include <SBL/CSB/Molecular_covalent_structure.hpp>
#endif

namespace SBL
{
  namespace Models
  {

    //List of classes
    template <class ConformationBase, class ParticleType> class T_Conformation_with_covalent_structure;
    template <class ParticleType, class ConformationTraitsBase> class T_Conformation_with_covalent_structure_traits;

    template <class ConformationBase, class ParticleType>
    class T_Conformation_with_covalent_structure : public ConformationBase
    {


    public:

      typedef T_Conformation_with_covalent_structure<ConformationBase, ParticleType> Self; 
      
      typedef ConformationBase                                                         Base;

      typedef ParticleType                                                             Particle_type;
      
      typedef SBL::CSB::T_Molecular_covalent_structure<Particle_type>                  Covalent_structure;
      
    private:

      Covalent_structure m_structure;

    public:

      inline T_Conformation_with_covalent_structure(void);

      inline T_Conformation_with_covalent_structure(const Base& other);

      template <class InputIterator>
      inline T_Conformation_with_covalent_structure(unsigned dim, InputIterator begin, InputIterator end);

    public:

      const Covalent_structure& get_covalent_structure(void)const
      {
	return this->m_structure;
      }

      Covalent_structure& get_covalent_structure(void)
      {
	return this->m_structure;
      }

    };//end class T_Conformation_with_covalent_structure

    template <class ParticleType = typename SBL::Models::T_Geometric_particle_traits<>::Particle_type,
	      class ConformationTraitsBase = SBL::Models::T_Geometric_conformation_traits<> >
    class T_Conformation_with_covalent_structure_traits
    {

    public:

      typedef T_Conformation_with_covalent_structure_traits<ParticleType, ConformationTraitsBase> Self;

      typedef ParticleType                                                                        Particle_type;

      typedef typename ConformationTraitsBase::Geometric_kernel::FT                                         FT;

      typedef typename ConformationTraitsBase::Geometric_kernel                                     Geometric_kernel;

      typedef T_Conformation_with_covalent_structure<typename ConformationTraitsBase::Conformation,
						    ParticleType>                                 Conformation;

    };//end class T_Conformation_with_covalent_structure_traits

    //Implementation

    template <class ConformationBase, class ParticleType>
    T_Conformation_with_covalent_structure<ConformationBase, ParticleType>::
    T_Conformation_with_covalent_structure(void)
      : Base()
    {
    }

    template <class ConformationBase, class ParticleType>
    T_Conformation_with_covalent_structure<ConformationBase, ParticleType>::
    T_Conformation_with_covalent_structure(const Base& other)
      : Base(other)
    {
    }

    template <class ConformationBase, class ParticleType>
    template <class InputIterator>
    T_Conformation_with_covalent_structure<ConformationBase, ParticleType>::
    T_Conformation_with_covalent_structure(unsigned dim, InputIterator begin, InputIterator end)
      : Base(dim, begin, end)
    {
    }

  }//end namespace Models

}//end namespace SBL

namespace boost 
{

  namespace serialization
  {
    template<class Archive, class ConformationBase, class ParticleType>
    inline void serialize(Archive& ar,  SBL::Models::T_Conformation_with_covalent_structure<ConformationBase, ParticleType>& p, typename boost::serialization::version_type flags)
    {
      boost::serialization::serialize(ar, boost::serialization::base_object<ConformationBase>(p), flags);
    }
  }//end namespace serialization

}//end namespace boost

#endif
