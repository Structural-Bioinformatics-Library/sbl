#ifndef _SPACE_FILLING_MODEL_INTERFACE_SERIALIZATION_HPP_
#define _SPACE_FILLING_MODEL_INTERFACE_SERIALIZATION_HPP_

#ifndef _SPACE_FILLING_MODEL_INTERFACE_STATISTICS_HPP_
#include "Space_filling_model_interface_statistics.hpp"
#endif

/**
\file Space_filling_model_interface_serialization.hpp

   \brief Definition of the serialization of the interfaces.

   \author Tom Dreyfus

 */

//List of classes
template <class SpaceFillingModelInterfaceTraits> class T_Space_filling_model_interface_bicolor_serialization;
template <class SpaceFillingModelInterfaceTraits> class T_Space_filling_model_interface_mediated_serialization;
template <class SpaceFillingModelInterfaceTraits> class T_Space_filling_model_interface_tricolor_serialization;

/**
   \addPackageInternalComponent{Space_filling_model_interface, 

   \class T_Space_filling_model_interface_bicolor_serialization

   \brief Serialization of a bicolor interface.

   \tparam SpaceFillingModelInterfaceTraits Traits class defining the types used in the package.
   } 
*/
template <class SpaceFillingModelInterfaceTraits>
class T_Space_filling_model_interface_bicolor_serialization
{

  //Types

public:

  typedef T_Space_filling_model_interface_bicolor_serialization<SpaceFillingModelInterfaceTraits> Self;

  //! \name Attributes
  //! @{

private:

  //! Bicolor interface to be serialized.
  const typename SpaceFillingModelInterfaceTraits::Bicolor_interface& m_bi;

  //! alpha-complex of the molecular structure containing the molecular interface.
  const typename SpaceFillingModelInterfaceTraits::Alpha_complex&     m_A;

  //! @}
  //! \name Constructors / Destructors
  //! @{

public:

  //! Initialize the bicolor interface and the alpha-complex where it is embedded.
  inline T_Space_filling_model_interface_bicolor_serialization(const typename SpaceFillingModelInterfaceTraits::Bicolor_interface& bi,
							       const typename SpaceFillingModelInterfaceTraits::Alpha_complex& A);

  //! @}
  //! \name Serialization
  //! @{

public:

  friend class access;
      
  //! Use the base serialization of the bicolor interface in an archive and add some statistics.
  template<class Archive> inline void save(Archive& ar, const unsigned version)const;

  //! Load the interface from an archive (not implemented).
  template<class Archive> inline void load(Archive& ar, const unsigned version);
            
  BOOST_SERIALIZATION_SPLIT_MEMBER();

  //! @}

};//end class T_Space_filling_model_interface_bicolor_serialization;

/**
   \addPackageInternalComponent{Space_filling_model_interface, 

   \class T_Space_filling_model_interface_mediated_serialization

   \brief Serialization of a mediated interface.

   \tparam SpaceFillingModelInterfaceTraits Traits class defining the types used in the package.
   } 
*/
template <class SpaceFillingModelInterfaceTraits>
class T_Space_filling_model_interface_mediated_serialization
{

  //Types

public:

  typedef T_Space_filling_model_interface_mediated_serialization<SpaceFillingModelInterfaceTraits> Self;

  //! \name Attributes
  //! @{

private:

  //! Mediated interface to be serialized.
  const typename SpaceFillingModelInterfaceTraits::Mediated_interface& m_mi;

  //! alpha-complex of the molecular structure containing the molecular interface.
  const typename SpaceFillingModelInterfaceTraits::Alpha_complex&      m_A;

  //! @}
  //! \name Constructors / Destructors
  //! @{

public:

  //! Initialize the mediated interface and the alpha-complex where it is embedded.
  inline T_Space_filling_model_interface_mediated_serialization(const typename SpaceFillingModelInterfaceTraits::Mediated_interface& mi,
								const typename SpaceFillingModelInterfaceTraits::Alpha_complex& A);

  //! @}
  //! \name Serialization
  //! @{

public:

  friend class access;
      
  //! Use the base serialization of the mediated interface in an archive and add some statistics.
  template<class Archive> inline void save(Archive& ar, const unsigned version)const;

  //! Load the interface from an archive (not implemented).
  template<class Archive> inline void load(Archive& ar, const unsigned version);
            
  BOOST_SERIALIZATION_SPLIT_MEMBER();

  //! @}

};//end class T_Space_filling_model_interface_mediated_serialization;

/**
   \addPackageInternalComponent{Space_filling_model_interface, 

   \class T_Space_filling_model_interface_tricolor_serialization

   \brief Serialization of a tricolor interface.

   \tparam SpaceFillingModelInterfaceTraits Traits class defining the types used in the package.
   } 
*/
template <class SpaceFillingModelInterfaceTraits>
class T_Space_filling_model_interface_tricolor_serialization
{

  //Types

public:

  typedef T_Space_filling_model_interface_tricolor_serialization<SpaceFillingModelInterfaceTraits> Self;

  //! \name Attributes
  //! @{

private:

  //! Tricolor interface to be serialized.
  const typename SpaceFillingModelInterfaceTraits::Tricolor_interface& m_ti;

  //! alpha-complex of the molecular structure containing the molecular interface.
  const typename SpaceFillingModelInterfaceTraits::Alpha_complex&      m_A;

  //! @}
  //! \name Constructors / Destructors
  //! @{

public:

  //! Initialize the mediated interface and the alpha-complex where it is embedded.
  inline T_Space_filling_model_interface_tricolor_serialization(const typename SpaceFillingModelInterfaceTraits::Tricolor_interface& ti,
								const typename SpaceFillingModelInterfaceTraits::Alpha_complex& A);

  //! @}
  //! \name Serialization
  //! @{

public:

  friend class access;
      
  //! Use the base serialization of the mediated interface in an archive and add some statistics.
  template<class Archive> inline void save(Archive& ar, const unsigned version)const;

  //! Load the interface from an archive (not implemented).
  template<class Archive> inline void load(Archive& ar, const unsigned version);
            
  BOOST_SERIALIZATION_SPLIT_MEMBER();

  //! @}

};//end class T_Space_filling_model_interface_tricolor_serialization;
  
//Implementation

template <class SpaceFillingModelInterfaceTraits>
T_Space_filling_model_interface_bicolor_serialization<SpaceFillingModelInterfaceTraits>::
T_Space_filling_model_interface_bicolor_serialization(const typename SpaceFillingModelInterfaceTraits::Bicolor_interface& bi,
			   const typename SpaceFillingModelInterfaceTraits::Alpha_complex& A)
  : m_bi(bi),
    m_A(A)
{
}
      
template <class SpaceFillingModelInterfaceTraits>
template<class Archive> 
void
T_Space_filling_model_interface_bicolor_serialization<SpaceFillingModelInterfaceTraits>::
save(Archive& ar, const unsigned version)const
{
  T_Space_filling_model_interface_toolbox<SpaceFillingModelInterfaceTraits> toolbox;

  std::string first_partner_str = SpaceFillingModelInterfaceTraits::Partner_label_traits::to_string(this->m_bi.get_first_partner()).c_str();
  std::string second_partner_str = SpaceFillingModelInterfaceTraits::Partner_label_traits::to_string(this->m_bi.get_second_partner()).c_str();
    
  std::string interface_str = first_partner_str + second_partner_str + "_interface";
  std::string stats_str = interface_str + "_statistics";
  typename SpaceFillingModelInterfaceTraits::Bicolor_interface_statistics_serialization bis(this->m_bi);
  ar << boost::serialization::make_nvp(stats_str.c_str(), bis);
  unsigned k = toolbox.get_number_of_buried_particles
    (this->m_A, this->m_bi.particles_begin(this->m_bi.get_first_partner()), this->m_bi.particles_end(this->m_bi.get_first_partner()));
  std::string nb_buried_1 = "number_of_buried_particles_" + first_partner_str;
  ar << boost::serialization::make_nvp(nb_buried_1.c_str(), k);
  
  k = this->m_bi.get_number_of_particles(this->m_bi.get_first_partner()) - k;
  std::string nb_exposed_1 = "number_of_exposed_particles_" + first_partner_str;
  ar << boost::serialization::make_nvp(nb_exposed_1.c_str(), k);
  
  k = toolbox.get_number_of_buried_particles
    (this->m_A, this->m_bi.particles_begin(this->m_bi.get_second_partner()), this->m_bi.particles_end(this->m_bi.get_second_partner()));
  std::string nb_buried_2 = "number_of_buried_particles_" + second_partner_str;
  ar << boost::serialization::make_nvp(nb_buried_2.c_str(), k);

  k = this->m_bi.get_number_of_particles(this->m_bi.get_second_partner()) - k;
  std::string nb_exposed_2 = "number_of_exposed_particles_" + second_partner_str;
  ar << boost::serialization::make_nvp(nb_exposed_2.c_str(), k);

  toolbox.dump_perimeters
    (this->m_A, this->m_bi.connected_components_begin(), this->m_bi.connected_components_end(), ar);
  toolbox.dump_areas
    (this->m_A, this->m_bi.connected_components_begin(), this->m_bi.connected_components_end(), this->m_bi.get_first_partner(), ar);
  toolbox.dump_areas
    (this->m_A, this->m_bi.connected_components_begin(), this->m_bi.connected_components_end(), this->m_bi.get_second_partner(), ar);
  toolbox.dump_mean_curvatures(this->m_bi, this->m_A, ar);
  
  typename SpaceFillingModelInterfaceTraits::Bicolor_interface_details_serialization bid(this->m_bi);
  std::string details_str = interface_str + "_details";
  ar << boost::serialization::make_nvp(details_str.c_str(), bid);

}

template <class SpaceFillingModelInterfaceTraits>
template<class Archive> 
void
T_Space_filling_model_interface_bicolor_serialization<SpaceFillingModelInterfaceTraits>::
load(Archive& ar, const unsigned version)
{
}

template <class SpaceFillingModelInterfaceTraits>
T_Space_filling_model_interface_mediated_serialization<SpaceFillingModelInterfaceTraits>::
T_Space_filling_model_interface_mediated_serialization(const typename SpaceFillingModelInterfaceTraits::Mediated_interface& mi,
			    const typename SpaceFillingModelInterfaceTraits::Alpha_complex& A)
  : m_mi(mi),
    m_A(A)
{
}

template <class SpaceFillingModelInterfaceTraits>
template<class Archive> 
void
T_Space_filling_model_interface_mediated_serialization<SpaceFillingModelInterfaceTraits>::
save(Archive& ar, const unsigned version)const
{
  T_Space_filling_model_interface_toolbox<SpaceFillingModelInterfaceTraits> toolbox;

  std::string first_partner_str = SpaceFillingModelInterfaceTraits::Partner_label_traits::to_string(this->m_mi.get_first_partner()).c_str();
  std::string second_partner_str = SpaceFillingModelInterfaceTraits::Partner_label_traits::to_string(this->m_mi.get_second_partner()).c_str();
  std::string mediator_str = SpaceFillingModelInterfaceTraits::Mediator_label_traits::to_string(this->m_mi.get_mediator()).c_str();

  std::string interface_str = 
    first_partner_str + mediator_str + "-" + second_partner_str + mediator_str  + "_interface";

  std::string stats_str = interface_str + "_statistics";
  typename SpaceFillingModelInterfaceTraits::Mediated_interface_statistics_serialization mis(this->m_mi);
  ar << boost::serialization::make_nvp(stats_str.c_str(), mis);
  unsigned k = toolbox.get_number_of_buried_particles
    (this->m_A, this->m_mi.particles_begin(this->m_mi.get_first_partner()), this->m_mi.particles_end(this->m_mi.get_first_partner()));
  std::string nb_buried_1 = "number_of_buried_particles_" + first_partner_str;
  ar << boost::serialization::make_nvp(nb_buried_1.c_str(), k);

  k = this->m_mi.get_number_of_particles(this->m_mi.get_first_partner()) - k;
  std::string nb_exposed_1 = "number_of_exposed_particles_" + first_partner_str;
  ar << boost::serialization::make_nvp(nb_exposed_1.c_str(), k);

  k = toolbox.get_number_of_buried_particles
    (this->m_A, this->m_mi.particles_begin(this->m_mi.get_second_partner()), this->m_mi.particles_end(this->m_mi.get_second_partner()));
  std::string nb_buried_2 = "number_of_buried_particles_" + second_partner_str;
  ar << boost::serialization::make_nvp(nb_buried_2.c_str(), k);

  k = this->m_mi.get_number_of_particles(this->m_mi.get_second_partner()) - k;
  std::string nb_exposed_2 = "number_of_exposed_particles_" + second_partner_str;
  ar << boost::serialization::make_nvp(nb_exposed_2.c_str(), k);

  k = toolbox.get_number_of_buried_particles
    (this->m_A, this->m_mi.particles_begin(this->m_mi.get_mediator()), this->m_mi.particles_end(this->m_mi.get_second_partner()));
  std::string nb_buried_m = "number_of_buried_particles_" + second_partner_str;
  ar << boost::serialization::make_nvp(nb_buried_2.c_str(), k);

  k = this->m_mi.get_number_of_particles(this->m_mi.get_mediator()) - k;
  std::string nb_exposed_m = "number_of_exposed_particles_" + second_partner_str;
  ar << boost::serialization::make_nvp(nb_exposed_2.c_str(), k);

  toolbox.dump_perimeters
    (this->m_A, this->m_mi.connected_components_begin(), this->m_mi.connected_components_end(), ar);
  toolbox.dump_areas
    (this->m_A, this->m_mi.connected_components_begin(), this->m_mi.connected_components_end(), this->m_mi.get_first_partner(), ar);
  toolbox.dump_areas
    (this->m_A, this->m_mi.connected_components_begin(), this->m_mi.connected_components_end(), this->m_mi.get_second_partner(), ar);
  toolbox.dump_mean_curvatures(this->m_mi, this->m_A, ar);

  typename SpaceFillingModelInterfaceTraits::Mediated_interface_details_serialization mid(this->m_mi);
  std::string details_str = interface_str + "_details";
  ar << boost::serialization::make_nvp(details_str.c_str(), mid);

}

template <class SpaceFillingModelInterfaceTraits>
template<class Archive> 
void
T_Space_filling_model_interface_mediated_serialization<SpaceFillingModelInterfaceTraits>::
load(Archive& ar, const unsigned version)
{
}

template <class SpaceFillingModelInterfaceTraits>
T_Space_filling_model_interface_tricolor_serialization<SpaceFillingModelInterfaceTraits>::
T_Space_filling_model_interface_tricolor_serialization(const typename SpaceFillingModelInterfaceTraits::Tricolor_interface& ti,
			    const typename SpaceFillingModelInterfaceTraits::Alpha_complex& A)
  : m_ti(ti),
    m_A(A)
{
}
      
template <class SpaceFillingModelInterfaceTraits>
template<class Archive> 
void
T_Space_filling_model_interface_tricolor_serialization<SpaceFillingModelInterfaceTraits>::
save(Archive& ar, const unsigned version)const
{
  T_Space_filling_model_interface_toolbox<SpaceFillingModelInterfaceTraits> toolbox;
  std::string first_partner_str = SpaceFillingModelInterfaceTraits::Partner_label_traits::to_string(this->m_ti.get_first_partner()).c_str();
  std::string second_partner_str = SpaceFillingModelInterfaceTraits::Partner_label_traits::to_string(this->m_ti.get_second_partner()).c_str();
  std::string mediator_str = SpaceFillingModelInterfaceTraits::Mediator_label_traits::to_string(this->m_ti.get_mediator()).c_str();

  std::string interface_str = 
    first_partner_str + second_partner_str + mediator_str  + "_interface";

  std::string stats_str = interface_str + "_statistics";
  typename SpaceFillingModelInterfaceTraits::Tricolor_interface_statistics_serialization tis(this->m_ti);
  ar << boost::serialization::make_nvp(stats_str.c_str(), tis);
  unsigned k = toolbox.get_number_of_buried_particles
    (this->m_A, this->m_ti.particles_begin(this->m_ti.get_first_partner()), this->m_ti.particles_end(this->m_ti.get_first_partner()));
  std::string nb_buried_1 = "number_of_buried_particles_" + first_partner_str;
  ar << boost::serialization::make_nvp(nb_buried_1.c_str(), k);

  k = this->m_ti.get_number_of_particles(this->m_ti.get_first_partner()) - k;
  std::string nb_exposed_1 = "number_of_exposed_particles_" + first_partner_str;
  ar << boost::serialization::make_nvp(nb_exposed_1.c_str(), k);

  k = toolbox.get_number_of_buried_particles
    (this->m_A, this->m_ti.particles_begin(this->m_ti.get_second_partner()), this->m_ti.particles_end(this->m_ti.get_second_partner()));
  std::string nb_buried_2 = "number_of_buried_particles_" + second_partner_str;
  ar << boost::serialization::make_nvp(nb_buried_2.c_str(), k);

  k = this->m_ti.get_number_of_particles(this->m_ti.get_second_partner()) - k;
  std::string nb_exposed_2 = "number_of_exposed_particles_" + second_partner_str;
  ar << boost::serialization::make_nvp(nb_exposed_2.c_str(), k);

  k = toolbox.get_number_of_buried_particles
    (this->m_A, this->m_ti.particles_begin(this->m_ti.get_mediator()), this->m_ti.particles_end(this->m_ti.get_second_partner()));
  std::string nb_buried_m = "number_of_buried_particles_" + second_partner_str;
  ar << boost::serialization::make_nvp(nb_buried_2.c_str(), k);

  k = this->m_ti.get_number_of_particles(this->m_ti.get_mediator()) - k;
  std::string nb_exposed_m = "number_of_exposed_particles_" + second_partner_str;
  ar << boost::serialization::make_nvp(nb_exposed_2.c_str(), k);

  toolbox.dump_perimeters
    (this->m_A, this->m_ti.connected_components_begin(), this->m_ti.connected_components_end(), ar);
  toolbox.dump_areas
    (this->m_A, this->m_ti.connected_components_begin(), this->m_ti.connected_components_end(), this->m_ti.get_first_partner(), ar);
  toolbox.dump_areas
    (this->m_A, this->m_ti.connected_components_begin(), this->m_ti.connected_components_end(), this->m_ti.get_second_partner(), ar);
  toolbox.dump_mean_curvatures(this->m_ti, this->m_A, ar);

  typename SpaceFillingModelInterfaceTraits::Tricolor_interface_details_serialization tid(this->m_ti);
  std::string details_str = interface_str + "_details";
  ar << boost::serialization::make_nvp(details_str.c_str(), tid);

}

template <class SpaceFillingModelInterfaceTraits>
template<class Archive> 
void
T_Space_filling_model_interface_tricolor_serialization<SpaceFillingModelInterfaceTraits>::
load(Archive& ar, const unsigned version)
{
}

#endif
