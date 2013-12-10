#ifndef _ABS_MODELS_ALPHA_COMPLEX_APPLICATION_HPP_
#define _ABS_MODELS_ALPHA_COMPLEX_APPLICATION_HPP_

/** \file Alpha_complex_application.hpp
   \brief Application filling the alpha-complex from a vector of CGAL objects.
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

//List of classes
template <class AlphaComplex> class T_Alpha_complex_of_molecular_model_application;

  /**
     \addPackageComponent{Intervor,
     
     \class T_Alpha_complex_application
     
     \brief Generic application allowing to fill the alpha-complex of input CGAL objects.

     }     
  */
template <class AlphaComplex>
class T_Alpha_complex_application
{

  //Types

public:
  
  typedef T_Alpha_complex_application<AlphaComplex> Self;

  typedef typename AlphaComplex::Triangulation      Triangulation;

  //! \name Attributes
  //! @{

private:

  //input

  boost::program_options::options_description m_description;
  
  double                                      m_alpha;

  //output

  AlphaComplex*                               m_alpha_complex;

  //! @}
  //! \name Constructors
  //! @{
    
public:

  inline T_Alpha_complex_application(void);

  inline ~T_Alpha_complex_application(void);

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

  //! build the alpha_complex of the input CGAL objects in the range [begin, end).
  template <class InputIterator>
  inline void build(InputIterator begin, InputIterator end);

};//end class T_Alpha_complex_application

//Implementation

template <class AlphaComplex>
T_Alpha_complex_application<AlphaComplex>::
T_Alpha_complex_application(void)
  : m_description("Alpha Complex"),
    m_alpha_complex(NULL)
{
  m_description.add_options()
    ("alpha",
     boost::program_options::value<double>(&this->m_alpha)->default_value(0),
     "Alpha shape value. (default is 0)");
}

template <class AlphaComplex>
T_Alpha_complex_application<AlphaComplex>::
~T_Alpha_complex_application(void)
{
  if(this->m_alpha_complex != NULL)
    delete this->m_alpha_complex;
}

template <class AlphaComplex>
const AlphaComplex&
T_Alpha_complex_application<AlphaComplex>::
get_geometric_model(void)const
{
  assert(this->m_alpha_complex != NULL);
  return *this->m_alpha_complex;
}

template <class AlphaComplex>
AlphaComplex&
T_Alpha_complex_application<AlphaComplex>::
get_geometric_model(void)
{
  assert(this->m_alpha_complex != NULL);
  return *this->m_alpha_complex;
}
    
template <class AlphaComplex>
const boost::program_options::options_description&
T_Alpha_complex_application<AlphaComplex>::
get_options_description(void)const
{
  return this->m_description;
}
    
template <class AlphaComplex>
boost::program_options::options_description&
T_Alpha_complex_application<AlphaComplex>::
get_options_description(void)
{
  return this->m_description;
}

template <class AlphaComplex>
std::string
T_Alpha_complex_application<AlphaComplex>::
get_output_prefix(void)const
{
  std::ostringstream prefix_oss;
  if(this->m_alpha > 0)
    prefix_oss << "_alpha_" << this->m_alpha;

  return prefix_oss.str();
}

template <class AlphaComplex>
bool
T_Alpha_complex_application<AlphaComplex>::
is_valid_geometric_model(void)const
{
  return this->m_alpha_complex != NULL;
}

template <class AlphaComplex>
bool
T_Alpha_complex_application<AlphaComplex>::
is_valid_options(std::string& message)const
{
  return true;
}

template <class AlphaComplex>
template <class InputIterator>
void
T_Alpha_complex_application<AlphaComplex>::
build(InputIterator begin, InputIterator end)
{
  //the construction of the alpha-complex allows to take a regular
  //triangulation: this is due to a faster computation when
  //constructing the alpha-complex from an existing triangulation
  //(avoiding the iterative calculation of status of simplices)
  Triangulation T(begin, end);
  
  if(this->m_alpha_complex != NULL)
    delete this->m_alpha_complex;
  this->m_alpha_complex = new AlphaComplex(T, this->m_alpha);
}


#endif
