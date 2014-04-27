#ifndef _SBL_MODELS_DEFAULT_ATOM_TRAITS_SERIALIZE_HPP_
#define _SBL_MODELS_DEFAULT_ATOM_TRAITS_SERIALIZE_HPP_

/** \file Default_atom_traits_serialize.hpp
   \brief Serialization of a default atom.
   \author Tom Dreyfus
   \details 
   <b>Namespace</b>: None\n

   <b>Dependency level</b>: 0\n

   <b>Dependency list</b>: None\n
 
   <b>External Dependency list</b> :  

   \li ESBTL

   \li CGAL

   \li boost/serialization
*/

#ifndef _SBL_MODELS_DEFAULT_ATOM_TRAITS_HPP_
#include "SBL/Models/Default_atom_traits.hpp"
#endif

#ifndef _BOOST_SERIALIZATION_NVP_HPP_
#define _BOOST_SERIALIZATION_NVP_HPP_
#include <boost/serialization/nvp.hpp>
#endif



namespace boost
{

  namespace serialization
  {
    template<class Archive>
    void serialize(Archive& ar, const unsigned version)
    {
      if(!this->m_is_fake)
	{
	  ar & boost::serialization::make_nvp("is_atom", this->m_is_atom);
	  ar & boost::serialization::make_nvp("atom_serial_number", this->m_atom_serial_number);
	  ar & boost::serialization::make_nvp("alternate_location", this->m_alternate_location);
	  ar & boost::serialization::make_nvp("atom_name", this->m_atom_name);
	  ar & boost::serialization::make_nvp("residue_name", this->m_residue_name);
	  ar & boost::serialization::make_nvp("chain_identifier", this->m_chain_identifier);
	  ar & boost::serialization::make_nvp("residue_sequence_number", m_residue_sequence_number);
	  ar & boost::serialization::make_nvp("insertion_code", this->m_insertion_code);
	  double x = CGAL::to_double(this->m_x); 
	  ar & boost::serialization::make_nvp("x", x);
	  if(this->m_x == 0) this->m_x = x;
	  double y = CGAL::to_double(this->m_y);
	  ar & boost::serialization::make_nvp("y", y);
	  if(this->m_y == 0) this->m_y = y;
	  double z = CGAL::to_double(this->m_z);
	  ar & boost::serialization::make_nvp("z", z);
	  if(this->m_z == 0) this->m_z = z;
	  double radius = CGAL::to_double(this->m_radius);
	  ar & boost::serialization::make_nvp("radius", radius);
	  if(this->m_radius == 0) this->m_radius = radius;
	  double occupancy = CGAL::to_double(this->m_occupancy);
	  ar & boost::serialization::make_nvp("occupancy", occupancy);
	  if(this->m_occupancy == 0) this->m_occupancy = occupancy;
	  double temperature_factor = CGAL::to_double(this->m_temperature_factor);
	  ar & boost::serialization::make_nvp("temperature_factor", temperature_factor);
	  if(this->m_temperature_factor == 0) this->m_temperature_factor = temperature_factor;
	  ar & boost::serialization::make_nvp("element", this->m_element);
	  ar & boost::serialization::make_nvp("charge", this->m_charge);
	  ar & boost::serialization::make_nvp("system_index", this->m_system_index);
	}
      ar & boost::serialization::make_nvp("index", this->m_index);
      if(this->m_index > Particle_base::s_count)
	Particle_base::s_count = this->m_index;
      if(!this->m_is_built)
	this->m_is_built = true;
    }

  }//end namespace serialization

}//end namespace boost

#endif
