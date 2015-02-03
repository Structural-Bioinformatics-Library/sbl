#ifndef _SBL_MODELS_ANNOTATED_ATOM_WITH_EPICK_TRAITS_WITH_SOLVATION_PARAMETER_HPP
#define _SBL_MODELS_ANNOTATED_ATOM_WITH_EPICK_TRAITS_WITH_SOLVATION_PARAMETER_HPP

#include <SBL/Models/Default_annotated_atom_traits.hpp>

/**
 * Particle class with a field for the associated solvation parameter.
 */

namespace SBL
{
  namespace Models{
    
    class Annotated_atom_with_epick_traits_with_solvation_parameter: public SBL::Models::Default_annotated_atom_with_epick_traits
    {

    public: 

      class Particle_base: public SBL::Models::Default_annotated_atom_with_epick_traits::Particle_base
      {

      private:
	double m_solvation_parameter;

      public:
	inline Particle_base(void):
	  SBL::Models::Default_annotated_atom_with_epick_traits::Particle_base(),
	  m_solvation_parameter(0)
	{
	}

	inline Particle_base(const Particle_base& atom):
	  SBL::Models::Default_annotated_atom_with_epick_traits::Particle_base(atom),
	  m_solvation_parameter(atom.m_solvation_parameter)
	{
	}

	inline Particle_base(const typename SBL::Models::Default_annotated_atom_with_epick_traits::Atom& atom):
	  SBL::Models::Default_annotated_atom_with_epick_traits::Particle_base(atom),
	  m_solvation_parameter(0)
	{
	}

	inline void build(void)
	{
	  SBL::Models::Default_annotated_atom_with_epick_traits::Particle_base::build();
	  this->m_solvation_parameter = 0;
	}

	inline void build(const typename SBL::Models::Default_annotated_atom_with_epick_traits::Atom& particle)
	{
	  SBL::Models::Default_annotated_atom_with_epick_traits::Particle_base::build(particle);
	}

	inline void build(const Particle_base& atom)
	{
	  SBL::Models::Default_annotated_atom_with_epick_traits::Particle_base::build(atom);
	  this->m_solvation_parameter = atom.get_solvation_parameter();
	}
  
	inline void set_solvation_parameter(const double sp)
	{
	  this->m_solvation_parameter = sp;
	}

	inline double get_solvation_parameter(void)const
	{
	  return this->m_solvation_parameter;
	}

      public:
	
	friend class access;
	
      	template<class Archive>
      	void serialize(Archive& ar, const unsigned BOOST_PFTO int file_version)
      	{
	  boost::serialization::serialize(ar, boost::serialization::base_object<typename SBL::Models::Default_annotated_atom_with_epick_traits::Particle_base>(*this), file_version);
	  ar & boost::serialization::make_nvp("solvation_parameter", this->m_solvation_parameter);
      	}
      }; // end Particle_base
    };
  } // end namespace Models
  
  namespace IO
  {
    /*
    template <class Drawer>
    struct VMD_draw<Drawer, SBL::Models::Annotated_atom_with_epick_traits_with_solvation_parameter::Particle_base>
    {
      inline VMD_draw(Drawer& drawer, const SBL::Models::Annotated_atom_with_epick_traits_with_solvation_parameter::Particle_base& p)
      {
	VMD_draw<Drawer, typename SBL::Models::Default_annotated_atom_with_epick_traits::Particle_base>(drawer, p);
      }
      template <class InputIterator>
      inline VMD_draw(Drawer& drawer, const std::pair<InputIterator, InputIterator>& range)
      {
	VMD_draw<Drawer, typename SBL::Models::Default_annotated_atom_with_epick_traits::Particle_base>(drawer, range);
      }
    };
    */

    template <class Dummy>
    struct Molecular_draw<T_VMD_drawer<Dummy>, SBL::Models::Annotated_atom_with_epick_traits_with_solvation_parameter::Particle_base>
    {
      inline Molecular_draw(T_VMD_drawer<Dummy>& drawer, const SBL::Models::Annotated_atom_with_epick_traits_with_solvation_parameter::Particle_base& p)
      {
	Molecular_draw<T_VMD_drawer<Dummy>, SBL::Models::Default_annotated_atom_with_epick_traits::Particle_base>(drawer, p);
      }
      template <class InputIterator>
      inline Molecular_draw(T_VMD_drawer<Dummy>& drawer, const std::pair<InputIterator, InputIterator>& range)
      {	
	Molecular_draw<T_VMD_drawer<Dummy>, SBL::Models::Default_annotated_atom_with_epick_traits::Particle_base>(drawer, range);
      }
    };

    template <class Dummy>
    struct Molecular_draw<T_PyMOL_drawer<Dummy>, SBL::Models::Annotated_atom_with_epick_traits_with_solvation_parameter::Particle_base>
    {
      inline Molecular_draw(T_PyMOL_drawer<Dummy>& drawer, const SBL::Models::Annotated_atom_with_epick_traits_with_solvation_parameter::Particle_base& p)
      {
	Molecular_draw<T_PyMOL_drawer<Dummy>, SBL::Models::Default_annotated_atom_with_epick_traits::Particle_base>(drawer, p);
      }
      template <class InputIterator>
      inline Molecular_draw(T_PyMOL_drawer<Dummy>& drawer, const std::pair<InputIterator, InputIterator>& range)
      {	
	Molecular_draw<T_PyMOL_drawer<Dummy>, SBL::Models::Default_annotated_atom_with_epick_traits::Particle_base>(drawer, range);
      }
    };
  } // end namespace IO
} // end namespace SBL

# endif
