#ifndef _SBL_MODELS_CGAL_OBJECTS_FILE_LOADER_HPP_
#define _SBL_MODELS_CGAL_OBJECTS_FILE_LOADER_HPP_

/** \file CGAL_objects_file_loader.hpp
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
    template <class CGALObject> class T_CGAL_objects_file_loader;

    /**
       \addPackageComponent{FileLoader,
     
       \class T_CGAL_objects_file_loader
     
       \brief Generic application allowing to load a text file into a vector of CGAL objects.

       }     
    */
    template <class CGALObject>
    class T_CGAL_objects_file_loader
    {

      //Types

    public:
  
      typedef T_CGAL_objects_file_loader<CGALObject>                     Self;

      typedef std::vector<CGALObject>                                    CGAL_object_vector;

      //! \name Attributes
      //! @{

    private:

      //input

      boost::program_options::options_description m_description;

      std::string                                 m_file_name;

      //output

      CGAL_object_vector                          m_objects;

      //! @}
      //! \name Constructors
      //! @{
    
    public:

      inline T_CGAL_objects_file_loader(void);

      //! @}
      //! \name Accessors
      //! @{
    
    public:

      inline const CGAL_object_vector& get_data(void)const;

      inline CGAL_object_vector& get_data(void);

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

    };//end class T_CGAL_objects_file_loader

    //Implementation

    template <class CGALObject>
    T_CGAL_objects_file_loader<CGALObject>::
    T_CGAL_objects_file_loader(void)
      : m_description("CGAL objects loader")
    {
      this->m_description.add_options()
	("filename,f",
	 boost::program_options::value<std::string>(&this->m_file_name)->default_value(""), 
	 "Input text file");
    }

    template <class CGALObject>
    const typename T_CGAL_objects_file_loader<CGALObject>::CGAL_object_vector&
    T_CGAL_objects_file_loader<CGALObject>::
    get_data(void)const
    {
      return this->m_objects;
    }

    template <class CGALObject>
    typename T_CGAL_objects_file_loader<CGALObject>::CGAL_object_vector&
    T_CGAL_objects_file_loader<CGALObject>::
    get_data(void)
    {
      return this->m_objects;
    }
    
    template <class CGALObject>
    const boost::program_options::options_description&
    T_CGAL_objects_file_loader<CGALObject>::
    get_options_description(void)const
    {
      return this->m_description;
    }

    template <class CGALObject>
    boost::program_options::options_description&
    T_CGAL_objects_file_loader<CGALObject>::
    get_options_description(void)
    {
      return this->m_description;
    }

    template <class CGALObject>
    std::string
    T_CGAL_objects_file_loader<CGALObject>::
    get_output_prefix(void)const
    {
      std::ostringstream prefix_oss;
      int i = this->m_file_name.find_last_of('/');
      if(i == std::string::npos) i = 0;
      else i+=1;
      int j = this->m_file_name.find_last_of('.');
      if(j == std::string::npos)  j = this->m_file_name.size();
      std::string sub_file_name = this->m_file_name.substr(i, j - i);
      prefix_oss << "_f_" << sub_file_name;

      return prefix_oss.str();
    }

    template <class CGALObject>
    bool
    T_CGAL_objects_file_loader<CGALObject>::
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

    template <class CGALObject>
    bool
    T_CGAL_objects_file_loader<CGALObject>::
    build(void)
    {
      this->m_objects.clear();
      std::ifstream in(this->m_file_name.c_str());
      while(!in.eof())
	{
	  CGALObject O;
	  try
	    {
	      in >> O;
	      if(in.eof())
		continue;
	      this->m_objects.push_back(O);
	    }
	  catch(std::exception e)
	    {
	      return false;
	    }
	}
      in.close();
      return true;
    }

    template <class CGALObject>
    void
    T_CGAL_objects_file_loader<CGALObject>::
    statistics(std::ostream& out)const
    {
      out << "Number of loaded objects: " << this->m_objects.size() << std::endl;
    }

  }//end namespace Models

}//end namespace SBL


#endif
