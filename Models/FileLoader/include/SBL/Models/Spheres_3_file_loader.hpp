#ifndef _SBL_MODELS_SPHERES_3_FILE_LOADER_HPP_
#define _SBL_MODELS_SPHERES_3_FILE_LOADER_HPP_

/** \file Spheres_3_file_loader.hpp
   \brief Loader for one or more txt files listing 3D spheres.
   \author Tom Dreyfus
   \details 
   <b>Namespace</b>: None\n

   <b>Dependency level</b>: 0\n

   <b>Dependency list</b>: None\n
 
   <b>External Dependency list</b> :\n

   \li boost/program_options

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
       \addPackageComponent{FileLoader, Spheres_3_file_loader,

       Spheres_3_file_loader.hpp,
       
       Loader for one or more txt files listing 3D spheres,

       \tparam Sphere3  Representation of a 3D sphere.
       
       \tparam Point3  Representation of the center of a 3D sphere.
       }
    */
    template <class Sphere3, class Point3>
    class T_Spheres_3_file_loader
    {

      //Types

    public:
  
      typedef T_Spheres_3_file_loader<Sphere3, Point3>                Self;

      //! List of 3D spheres in a file.
      typedef std::vector<Sphere3>                                    Sphere_3_vector;

      //! \name Attributes
      //! @{

    private:

      //! Description of the command line options.
      boost::program_options::options_description m_description;

      //! File names listing the spheres.
      std::vector<std::string>                    m_file_names;

      //! Containers for the spheres, one per file.
      std::vector<Sphere_3_vector>                m_spheres;

      //! @}
      //! \name Constructors
      //! @{
    
    public:

      //! Default constructor
      inline T_Spheres_3_file_loader(void);

      //! @}
      //! \name Options Descriptions
      //! @{
    
    public:

      //! Return the description of the command line options (const).
      inline const boost::program_options::options_description& get_options_description(void)const;

      //! Return the description of the command line options.
      inline boost::program_options::options_description& get_options_description(void);

      //! Check that the parsed options are valid for this loader.
      inline bool is_valid_options(std::string& message)const;

      //! @}
      //! \name Output Prefix
      //! @{
    
    public:

      //! Access to the output prefix of this loader.
      inline std::string get_output_prefix(void)const;

      //! @}
      //! \name Data Management
      //! @{
    
    public:

      //! Access to all the containers of spheres (const).
      inline const std::vector<Sphere_3_vector>& get_all_data(void)const;

      //! Access to all the containers of spheres.
      inline std::vector<Sphere_3_vector>& get_all_data(void);

      //! Number of containers of spheres.
      inline unsigned get_number_of_data(void)const;

      //! ith container of spheres corresponding to the ith input file (const).
      inline const Sphere_3_vector& get_data(unsigned i)const;

      //! ith container of spheres corresponding to the ith input file.
      inline Sphere_3_vector& get_data(unsigned i);

      //! Container of spheres (use only if one input file was provided) (const).
      inline const Sphere_3_vector& get_data(void)const;

      //! Container of spheres (use only if one input file was provided).
      inline Sphere_3_vector& get_data(void);

      //! Once the command line options were parsed, build the containers of spheres from the input files.
      inline bool build(void);

      //! Print high level statistics on the loaded spheres.
      inline void statistics(std::ostream& out, bool verbose = true)const;

      //! @}

    };//end class T_Spheres_3_file_loader

    //Implementation

    template <class Sphere3, class Point3>
    T_Spheres_3_file_loader<Sphere3, Point3>::
    T_Spheres_3_file_loader(void)
      : m_description("3D spheres loader")
    {
      this->m_description.add_options()
	("filename,f",
	  boost::program_options::value<std::vector<std::string> >(&this->m_file_names), 
	 "Input text file of 3D spheres (center + radius)");
    }

    template <class Sphere3, class Point3>
    const std::vector<typename T_Spheres_3_file_loader<Sphere3, Point3>::Sphere_3_vector>&
    T_Spheres_3_file_loader<Sphere3, Point3>::
    get_all_data(void)const
    {
      return this->m_spheres;
    }

    template <class Sphere3, class Point3>
    std::vector<typename T_Spheres_3_file_loader<Sphere3, Point3>::Sphere_3_vector>&
    T_Spheres_3_file_loader<Sphere3, Point3>::
    get_all_data(void)
    {
      return this->m_spheres;
    }

    template <class Sphere3, class Point3>
    unsigned
    T_Spheres_3_file_loader<Sphere3, Point3>::
    get_number_of_data(void)const
    {
      return this->m_spheres.size();
    }

    template <class Sphere3, class Point3>
    const typename T_Spheres_3_file_loader<Sphere3, Point3>::Sphere_3_vector&
    T_Spheres_3_file_loader<Sphere3, Point3>::
    get_data(unsigned i)const
    {
      assert(i < this->get_number_of_data());
      return this->m_spheres[i];
    }

    template <class Sphere3, class Point3>
    typename T_Spheres_3_file_loader<Sphere3, Point3>::Sphere_3_vector&
    T_Spheres_3_file_loader<Sphere3, Point3>::
    get_data(unsigned i)
    {
      assert(i < this->get_number_of_data());
      return this->m_spheres[i];
    }

    template <class Sphere3, class Point3>
    const typename T_Spheres_3_file_loader<Sphere3, Point3>::Sphere_3_vector&
    T_Spheres_3_file_loader<Sphere3, Point3>::
    get_data(void)const
    {
      assert(this->get_number_of_data() == 1);
      return this->m_spheres.front();
    }

    template <class Sphere3, class Point3>
    typename T_Spheres_3_file_loader<Sphere3, Point3>::Sphere_3_vector&
    T_Spheres_3_file_loader<Sphere3, Point3>::
    get_data(void)
    {
      assert(this->get_number_of_data() == 1);
      return this->m_spheres.front();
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
      for(unsigned index = 0; index < this->m_file_names.size(); index++)
	{
	  int i = this->m_file_names[index].find_last_of('/');
	  if(i == std::string::npos) i = 0;
	  else i+=1;
	  int j = this->m_file_names[index].find_last_of('.');
	  if(j == std::string::npos)  j = this->m_file_names[index].size();
	  std::string sub_file_name = this->m_file_names[index].substr(i, j - i);
	  prefix_oss << "_f_" << sub_file_name << "_";
	}

      return prefix_oss.str();
    }

    template <class Sphere3, class Point3>
    bool
    T_Spheres_3_file_loader<Sphere3, Point3>::
    is_valid_options(std::string& message)const
    {
      std::ostringstream oss;
      oss << "Error: ";
      for(unsigned i = 0; i < this->m_file_names.size(); i++)
	{
	  std::ifstream in(this->m_file_names[i].c_str());
	  if(!in.is_open())
	    {
	      oss << "Cannot open " << this->m_file_names[i] << " .";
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
      for(unsigned i = 0; i < this->m_file_names.size(); i++)
	{
	  std::ifstream in(this->m_file_names[i].c_str());
	  this->m_spheres.push_back(Sphere_3_vector());
	  while(!in.eof())
	    {
      
	      double x, y, z, r;
	      Point3 p;
	      try
		{
		  in >> x >> y >> z >> r;
		  if(in.eof())
		    continue;
		  this->m_spheres.back().push_back(Sphere3(Point3(x, y, z), r*r));
		}
	      catch(std::exception e)
		{
		  return false;
		}
	    }
	  in.close();
	}

      return true;
    }

    template <class Sphere3, class Point3>
    void
    T_Spheres_3_file_loader<Sphere3, Point3>::
    statistics(std::ostream& out, bool verbose)const
    {
      out << "Number of loaded data: " << this->m_spheres.size() << std::endl;
      for(unsigned i = 0; i < this->m_spheres.size(); i++)
	out << "-- Number of loaded spheres: " << this->m_spheres[i].size() << std::endl;
    }

  }//end namespace Models

}//end namespace SBL


#endif
