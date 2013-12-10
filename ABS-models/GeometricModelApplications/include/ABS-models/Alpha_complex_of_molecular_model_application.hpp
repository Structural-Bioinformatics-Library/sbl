#ifndef _ABS_MODELS_ALPHA_COMPLEX_OF_MOLECULAR_MODEL_APPLICATION_HPP_
#define _ABS_MODELS_ALPHA_COMPLEX_OF_MOLECULAR_MODEL_APPLICATION_HPP_

/** \file Alpha_complex_of_molecular_model_application.hpp
   \brief Application filling the alpha-complex of a molecular model.
   \author Tom Dreyfus
   \details 
   <b>Namespace</b>: None\n

   <b>Dependency level</b>: 0\n

   <b>Dependency list</b>: None\n
 
   <b>External Dependency list</b> :

   \li ESBTL
*/

#ifndef _BOOST_PROGRAM_OPTIONS_HPP_
#define _BOOST_PROGRAM_OPTIONS_HPP_
#include <boost/program_options.hpp>
#endif

#ifndef _STL_ASSERT_
#define _STL_ASSERT_
#include <assert.h>
#endif

#ifndef _ABS_MODELS_DEFAULT_ATOM_TRAITS_
#include "ABS-models/Default_atom_traits.hpp"
#endif

//List of classes
template <class ParticleTraits, class ESBTLParticlesBuilder, class AlphaComplex>
class T_Alpha_complex_of_molecular_model_application;


  /**
     \addPackageComponent{GeometricModelApplications,
     
     \class T_Alpha_complex_of_molecular_model_application
     
     \brief Generic application allowing to fill the alpha-complexo f a molecular model.

     }     
  */
template <class ParticleTraits, class ESBTLParticlesBuilder, class AlphaComplex>
class T_Alpha_complex_of_molecular_model_application
{

  //Types

public:
  
  typedef T_Alpha_complex_of_molecular_model_application<ParticleTraits,
							 ESBTLParticlesBuilder, 
							 AlphaComplex> Self;

  typedef typename AlphaComplex::Triangulation_of_molecular_model               Triangulation;

  //! \name Attributes
  //! @{

private:

  //input

  boost::program_options::options_description m_description;

  unsigned                                    m_model_selected;
  
  double                                      m_water_radius;
  
  double                                      m_alpha;

  //output

  AlphaComplex*                               m_alpha_complex;

  //engine

  ESBTLParticlesBuilder                       m_particles_builder;

  //! @}
  //! \name Constructors
  //! @{
    
public:

  inline T_Alpha_complex_of_molecular_model_application(void);

  inline ~T_Alpha_complex_of_molecular_model_application(void);

  //! @}
  //! \name Accessors
  //! @{
    
public:

  inline const AlphaComplex& get_geometric_model(void)const;

  inline AlphaComplex& get_geometric_model(void);

  inline const boost::program_options::options_description& get_options_description(void)const;

  inline boost::program_options::options_description& get_options_description(void);

  inline std::string get_output_prefix(void)const;

  //! @}
  //! \name Query
  //! @{
    
public:

  inline bool is_valid_geometric_model(void)const;

  inline bool is_valid_options(std::string& message)const;

  //! @}
  //! \name Methods
  //! @{
    
public:

  //! build the alpha_complexo f the input ESBTL particles in the range [begin, end).
  template <class InputIterator>
  inline void build(InputIterator begin, InputIterator end);

};//end class T_Alpha_complex_of_molecular_model_application

//Implementation

template <class ParticleTraits, class ESBTLParticlesBuilder, class AlphaComplex>
T_Alpha_complex_of_molecular_model_application<ParticleTraits, ESBTLParticlesBuilder, AlphaComplex>::
T_Alpha_complex_of_molecular_model_application(void)
  : m_description("Alpha Complex of Molecular Model"),
    m_alpha_complex(NULL)
{
  m_description.add_options()
    ("model-number,m",
     boost::program_options::value<unsigned>(&this->m_model_selected)->default_value(1),
     "Model of coordinates, as in NMR data: alternative to be used (default is 1).")
    
    ("radius,r",
     boost::program_options::value<double>(&this->m_water_radius)->default_value(1.4),
     "Radius of water probe (default is 1.4).")
    
    ("alpha",
     boost::program_options::value<double>(&this->m_alpha)->default_value(0),
     "Alpha shape value. (default is 0)");
}

template <class ParticleTraits, class ESBTLParticlesBuilder, class AlphaComplex>
T_Alpha_complex_of_molecular_model_application<ParticleTraits, ESBTLParticlesBuilder, AlphaComplex>::
~T_Alpha_complex_of_molecular_model_application(void)
{
  if(this->m_alpha_complex != NULL)
    delete this->m_alpha_complex;
}

template <class ParticleTraits, class ESBTLParticlesBuilder, class AlphaComplex>
const AlphaComplex&
T_Alpha_complex_of_molecular_model_application<ParticleTraits, ESBTLParticlesBuilder, AlphaComplex>::
get_geometric_model(void)const
{
  assert(this->m_alpha_complex != NULL);
  return *this->m_alpha_complex;
}

template <class ParticleTraits, class ESBTLParticlesBuilder, class AlphaComplex>
AlphaComplex&
T_Alpha_complex_of_molecular_model_application<ParticleTraits, ESBTLParticlesBuilder, AlphaComplex>::
get_geometric_model(void)
{
  assert(this->m_alpha_complex != NULL);
  return *this->m_alpha_complex;
}
    
template <class ParticleTraits, class ESBTLParticlesBuilder, class AlphaComplex>
const boost::program_options::options_description&
T_Alpha_complex_of_molecular_model_application<ParticleTraits, ESBTLParticlesBuilder, AlphaComplex>::
get_options_description(void)const
{
  return this->m_description;
}
    
template <class ParticleTraits, class ESBTLParticlesBuilder, class AlphaComplex>
boost::program_options::options_description&
T_Alpha_complex_of_molecular_model_application<ParticleTraits, ESBTLParticlesBuilder, AlphaComplex>::
get_options_description(void)
{
  return this->m_description;
}

template <class ParticleTraits, class ESBTLParticlesBuilder, class AlphaComplex>
std::string
T_Alpha_complex_of_molecular_model_application<ParticleTraits, ESBTLParticlesBuilder, AlphaComplex>::
get_output_prefix(void)const
{
  std::ostringstream prefix_oss;
  if(this->m_model_selected > 1)
    prefix_oss << "_m_" << this->m_model_selected;
  if(this->m_water_radius > 1.4)
    prefix_oss << "_r_" << this->m_water_radius;
  if(this->m_alpha > 0)
    prefix_oss << "_alpha_" << this->m_alpha;

  return prefix_oss.str();
}

template <class ParticleTraits, class ESBTLParticlesBuilder, class AlphaComplex>
bool
T_Alpha_complex_of_molecular_model_application<ParticleTraits, ESBTLParticlesBuilder, AlphaComplex>::
is_valid_geometric_model(void)const
{
  return this->m_alpha_complex != NULL;
}

template <class ParticleTraits, class ESBTLParticlesBuilder, class AlphaComplex>
bool
T_Alpha_complex_of_molecular_model_application<ParticleTraits, ESBTLParticlesBuilder, AlphaComplex>::
is_valid_options(std::string& message)const
{
  std::ostringstream oss;
  oss << "Error: ";
  if(this->m_model_selected < 1)
    {
      oss << " You have to provide a valid model number (> 0).";
      message = oss.str();
      return false;
    }

  if(this->m_water_radius < 0)
    {
      oss << " You have to provide a positive water radius.";
      message = oss.str();
      return false;
    }

  return true;
}

template <class ParticleTraits, class ESBTLParticlesBuilder, class AlphaComplex>
template <class InputIterator>
void
T_Alpha_complex_of_molecular_model_application<ParticleTraits, ESBTLParticlesBuilder, AlphaComplex>::
build(InputIterator begin, InputIterator end)
{

  std::vector<typename ParticleTraits::Particle_base::Particle_ESBTL> particles_ESBTL;
  for(InputIterator it = begin; it != end; it++)
    this->m_particles_builder((*it).get_or_create_model(this->m_model_selected),
			      std::back_inserter(particles_ESBTL));

  //the construction of the alpha-complex allows to take a regular
  //triangulation: this is due to a faster computation when
  //constructing the alpha-complex from an existing triangulation
  //(avoiding the iterative calculation of status of simplices)
  Triangulation T(particles_ESBTL.begin(), particles_ESBTL.end(), 
		  this->m_water_radius);
  
  if(this->m_alpha_complex != NULL)
    delete this->m_alpha_complex;
  this->m_alpha_complex = new AlphaComplex(T, this->m_alpha);
}


#endif
