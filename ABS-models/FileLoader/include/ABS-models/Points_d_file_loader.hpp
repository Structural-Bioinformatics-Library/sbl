#ifndef _ABS_MODELS_POINTS_D_FILE_LOADER_HPP_
#define _ABS_MODELS_POINTS_D_FILE_LOADER_HPP_

/** \file Points_d_file_loader.hpp
   \brief Application allowing to load a text file listing CGAL weighted points.
   \author Tom Dreyfus
   \details 
   <b>Namespace</b>: None\n

   <b>Dependency level</b>: 0\n

   <b>Dependency list</b>: None\n
 
   <b>External Dependency list</b> :
   
*/

#ifndef _BOOST_PROGRAM_OPTIONS_HPP_
#define _BOOST_PROGRAM_OPTIONS_HPP_
#include <boost/program_options.hpp>
#endif

#ifndef _STL_ASSERT_
#define _STL_ASSERT_
#include <assert.h>
#endif

#ifndef _STL_VECTOR_
#define _STL_VECTOR_
#include <vector>
#endif

#ifndef _STL_FSTREAM_
#define _STL_FSTREAM_
#include <fstream>
#endif

#ifndef _STL_IOSTREAM_
#define _STL_IOSTREAM_
#include <iostream>
#endif

//List of classes
template <class PointD> class T_Points_d_file_loader;

  /**
     \addPackageComponent{FileLoader,
     
     \class T_Points_d_file_loader
     
     \brief Generic application allowing to load a text file into a vector of CGAL objects.

     }     
  */
template <class PointD>
class T_Points_d_file_loader
{

  //Types

public:
  
  typedef T_Points_d_file_loader<PointD>            Self;

  typedef PointD                                    Point;

  typedef std::vector<PointD>                       Point_d_vector;

  //! \name Attributes
  //! @{

private:

  //input

  boost::program_options::options_description m_description;

  std::string                                 m_file_name;

  //output

  Point_d_vector                         m_points;

  //! @}
  //! \name Constructors
  //! @{
    
public:

  inline T_Points_d_file_loader(void);

  //! @}
  //! \name Accessors
  //! @{
    
public:

  inline const Point_d_vector& get_data(void)const;

  inline Point_d_vector& get_data(void);

  inline const boost::program_options::options_description& get_options_description(void)const;

  inline boost::program_options::options_description& get_options_description(void);

  inline std::string get_output_prefix(void)const;

  //! @}
  //! \name Query
  //! @{
    
public:

  inline bool is_valid_options(std::string& message)const;

  //! @}
  //! \name Builder
  //! @{
    
public:

  inline bool build(void);

  //! @}
  //! \name Statistics
  //! @{
    
public:

  inline void statistics(std::ostream& out)const;

  //! @}

};//end class T_Points_d_file_loader

//Implementation

template <class PointD>
T_Points_d_file_loader<PointD>::
T_Points_d_file_loader(void)
  : m_description("Points loader")
{
    this->m_description.add_options()
      ("filename,f",
       boost::program_options::value<std::string>(&this->m_file_name)->default_value(""), 
       "Input text file of d-dimensional points ");
}

template <class PointD>
const typename T_Points_d_file_loader<PointD>::Point_d_vector&
T_Points_d_file_loader<PointD>::
get_data(void)const
{
  return this->m_points;
}

template <class PointD>
typename T_Points_d_file_loader<PointD>::Point_d_vector&
T_Points_d_file_loader<PointD>::
get_data(void)
{
  return this->m_points;
}
    
template <class PointD>
const boost::program_options::options_description&
T_Points_d_file_loader<PointD>::
get_options_description(void)const
{
  return this->m_description;
}

template <class PointD>
boost::program_options::options_description&
T_Points_d_file_loader<PointD>::
get_options_description(void)
{
  return this->m_description;
}

template <class PointD>
std::string
T_Points_d_file_loader<PointD>::
get_output_prefix(void)const
{
  std::ostringstream prefix_oss;
  int i = this->m_file_name.find_last_of('/');
  if(i == std::string::npos) i = 0;
  else i+=1;
  int j = this->m_file_name.find_last_of('.');
  if(j == std::string::npos)  j = this->m_file_name.size();
  std::string sub_file_name = this->m_file_name.substr(i, j - i);
  prefix_oss << "_f_" << sub_file_name << "_";

  return prefix_oss.str();
}

template <class PointD>
bool
T_Points_d_file_loader<PointD>::
is_valid_options(std::string& message)const
{
  std::ostringstream oss;
  oss << "Error: ";
  if(this->m_file_name.compare("") == 0)
    {
      oss << " You have to provide a input file name.";
      message = oss.str();
      return false;
    }
  else
    {
      std::ifstream in(this->m_file_name.c_str());
      if(!in.is_open())
	{
	  oss << "Cannot open " << this->m_file_name << " .";
	  message = oss.str();
	  return false;
	}
      in.close();
    }

  return true;
}

template <class PointD>
bool
T_Points_d_file_loader<PointD>::
build(void)
{
  this->m_points.clear();
  std::ifstream in(this->m_file_name.c_str());
  while(!in.eof())
    {
      Point p;
      try
	{
	  //waiting that a better solution is implemented for checking a line format
	  std::string line;
	  std::getline(in, line);
	  if(line.size() < 2)
	    continue;
	  std::istringstream iss(line);
	  iss >> p;
	  this->m_points.push_back(p);
	}
      catch(std::exception e)
	{
	  return false;
	}
    }
  
  in.close();
  return true;
}

template <class PointD>
void
T_Points_d_file_loader<PointD>::
statistics(std::ostream& out)const
{
  out << "Number of loaded points: " << this->m_points.size() << std::endl;
}
#endif
