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

    template <class Dummy>
    struct Molecular_draw<T_VMD_drawer<Dummy>, SBL::Models:: Annotated_atom_with_epick_traits_with_solvation_parameter::Particle_base>
    {
      inline Molecular_draw(T_VMD_drawer<Dummy>& drawer, const SBL::Models:: Annotated_atom_with_epick_traits_with_solvation_parameter::Particle_base& p)
      {
	drawer << "(chain " << p.chain_identifier() << " and resid " << p.residue_sequence_number() << " and name " << p.atom_name() << ")";
      }
      template <class InputIterator>
      inline Molecular_draw(T_VMD_drawer<Dummy>& drawer, const std::pair<InputIterator, InputIterator>& range)
      {	
        std::map<std::pair<std::string, std::string>, double> name_to_radius;
        for(InputIterator it = range.first; it != range.second; it++)
          if(!(*it).is_fake())
            name_to_radius.insert(std::make_pair(std::make_pair((*it).element(), (*it).atom_name()), CGAL::to_double((*it).get_radius())));
	
        for(typename std::map<std::pair<std::string, std::string>, double>::const_iterator 
	      it = name_to_radius.begin(); it != name_to_radius.end(); it++)
	  drawer << "set sel [atomselect top \"element " << it->first.first << " and name "  << it->first.second << "\"]\n$sel set radius " << CGAL::to_double(it->second + drawer.get_added_radius()) << "\n";

	drawer << "set numr [molinfo top get numreps]\n";
	drawer << "set n [expr $numr -1]\n";

	InputIterator it = range.first;
	drawer << "mol modselect $n top  { " << (const SBL::Models:: Annotated_atom_with_epick_traits_with_solvation_parameter::Particle_base&)(*it);
	it++;
	for(; it != range.second; it++)
	  drawer << " or " <<  (const SBL::Models:: Annotated_atom_with_epick_traits_with_solvation_parameter::Particle_base&)(*it);
	drawer << " } \n";
      }
    };

    template <class Dummy>
    struct Molecular_draw<T_PyMOL_drawer<Dummy>, SBL::Models:: Annotated_atom_with_epick_traits_with_solvation_parameter::Particle_base>
    {
      inline Molecular_draw(T_PyMOL_drawer<Dummy>& drawer, const SBL::Models:: Annotated_atom_with_epick_traits_with_solvation_parameter::Particle_base& p)
      {
	drawer << "selection = selection + \"(chain " << p.chain_identifier() << " and resid " << p.residue_sequence_number() << " and name " << p.atom_name() << ")\"\n";
      }
      template <class InputIterator>
      inline Molecular_draw(T_PyMOL_drawer<Dummy>& drawer, const std::pair<InputIterator, InputIterator>& range)
      {	
        std::map<std::pair<std::string, std::string>, double> name_to_radius;
        for(InputIterator it = range.first; it != range.second; it++)
          if(!(*it).is_fake())
            name_to_radius.insert(std::make_pair(std::make_pair((*it).element(), (*it).atom_name()), CGAL::to_double((*it).get_radius())));

        for(typename std::map<std::pair<std::string, std::string>, double>::const_iterator 
	      it = name_to_radius.begin(); it != name_to_radius.end(); it++)
	  {
	    drawer << "cmd.select('sele', \"element " << it->first.first << " and name " << it->first.second << " \")\n";
	    drawer << "cmd.alter('sele', \"vdw=" << CGAL::to_double(it->second + drawer.get_added_radius()) << "\")\n";
	  }
	drawer << "cmd.rebuild()\n";
	drawer << "cmd.delete('sele')\n";

	InputIterator it = range.first;
	Molecular_draw(drawer, *it);
	it++;
	for(; it != range.second; it++)
	  {
	    drawer << "selection = selection + \" or \"\n";
	    Molecular_draw(drawer, *it);
	  }
      }
    };
  }//end namespace IO
} // end namespace SBL

# endif
