#ifndef _SBL_MODELS_SPHERES_3_FILE_LOADER_HPP_
#define _SBL_MODELS_SPHERES_3_FILE_LOADER_HPP_

/** \file Spheres_3_file_loader.hpp
   \brief Application allowing to load a text file listing CGAL constant size objects.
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

namespace SBL
{

  namespace Models
  {

    //List of classes
    template <class Sphere3, class Point3> class T_Spheres_3_file_loader;

    /**
       \addPackageComponent{FileLoader,
     
       \class T_Spheres_3_file_loader
     
       \brief Generic application allowing to load a text file into a vector of CGAL objects.

       }     
    */
    template <class Sphere3, class Point3>
    class T_Spheres_3_file_loader
    {

      //Types

    public:
  
      typedef T_Spheres_3_file_loader<Sphere3, Point3>                Self;

      typedef std::vector<Sphere3>                                    Sphere_3_vector;

      //! \name Attributes
      //! @{

    private:

      //input

      boost::program_options::options_description m_description;

      std::string                                 m_file_name;

      //output

      Sphere_3_vector                          m_spheres;

      //! @}
      //! \name Constructors
      //! @{
    
    public:

      inline T_Spheres_3_file_loader(void);

      //! @}
      //! \name Accessors
      //! @{
    
    public:

      inline const Sphere_3_vector& get_data(void)const;

      inline Sphere_3_vector& get_data(void);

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

      inline void statistics(std::ostream& out, bool verbose = true)const;

      //! @}

    };//end class T_Spheres_3_file_loader

    //Implementation

    template <class Sphere3, class Point3>
    T_Spheres_3_file_loader<Sphere3, Point3>::
    T_Spheres_3_file_loader(void)
      : m_description("CGAL objects loader")
    {
      this->m_description.add_options()
	("filename,f",
	 boost::program_options::value<std::string>(&this->m_file_name)->default_value(""), 
	 "Input text file of 3D spheres (center + radius)");
    }

    template <class Sphere3, class Point3>
    const typename T_Spheres_3_file_loader<Sphere3, Point3>::Sphere_3_vector&
    T_Spheres_3_file_loader<Sphere3, Point3>::
    get_data(void)const
    {
      return this->m_spheres;
    }

    template <class Sphere3, class Point3>
    typename T_Spheres_3_file_loader<Sphere3, Point3>::Sphere_3_vector&
    T_Spheres_3_file_loader<Sphere3, Point3>::
    get_data(void)
    {
      return this->m_spheres;
    }
    
    template <class Sphere3, class Point3>
    const boost::program_options::options_description&
    T_Spheres_3_file_loader<Sphere3, Point3>::
    get_options_description(void)const
    {
      return this->m_description;
    }

    template <class Sphere3, class Point3>
    boost::program_options::options_description&
    T_Spheres_3_file_loader<Sphere3, Point3>::
    get_options_description(void)
    {
      return this->m_description;
    }

    template <class Sphere3, class Point3>
    std::string
    T_Spheres_3_file_loader<Sphere3, Point3>::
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

    template <class Sphere3, class Point3>
    bool
    T_Spheres_3_file_loader<Sphere3, Point3>::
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

    template <class Sphere3, class Point3>
    bool
    T_Spheres_3_file_loader<Sphere3, Point3>::
    build(void)
    {
      this->m_spheres.clear();
      std::ifstream in(this->m_file_name.c_str());
      while(!in.eof())
	{
      
	  double x, y, z, r;
	  Point3 p;
	  try
	    {
	      in >> x >> y >> z >> r;
	      if(in.eof())
		continue;
	      this->m_spheres.push_back(Sphere3(Point3(x, y, z), r*r));
	    }
	  catch(std::exception e)
	    {
	      return false;
	    }
	}
      in.close();
      return true;
    }

    template <class Sphere3, class Point3>
    void
    T_Spheres_3_file_loader<Sphere3, Point3>::
    statistics(std::ostream& out, bool verbose)const
    {
      out << "Number of loaded spheres: " << this->m_spheres.size() << std::endl;
    }

  }//end namespace Models

}//end namespace SBL


#endif
