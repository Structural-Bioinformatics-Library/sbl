#ifndef _SBL_MODELS_NUMBERS_FILE_LOADER_HPP_
#define _SBL_MODELS_NUMBERS_FILE_LOADER_HPP_

/** \file Numbers_file_loader.hpp
   \brief Just load numbers listed in a file
   \author Tom Dreyfus
   \details 
   <b>Namespace</b>: None\n

   <b>Dependency level</b>: 0\n

   <b>Dependency list</b>: None\n
 
   <b>External Dependency list</b> :\n

   \li boost/program_options

*/

#ifndef _SBL_MODULE_LOADER_BASE_HPP_
#include <SBL/Modules/Loader_base.hpp>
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
    template <class FT> class T_Numbers_file_loader;

    /**
       \sbl_add_package_main_class{FileLoader, T_Numbers_file_loader,  
       Just load numbers listed in a file,
       
       \tparam Sphere3  Representation of a 3D sphere.
       
       \tparam Point3  Representation of the center of a 3D sphere.
       }
    */
    template <class FT>
    class T_Numbers_file_loader : public SBL::Modules::Loader_base
    {

      //Types

    public:
  
      typedef T_Numbers_file_loader<FT>   Self;

      typedef SBL::Modules::Loader_base                             Base;

      //! List of serialized data.
      typedef std::vector<std::vector<FT> >                         Data_vector;

      //! \name Attributes
      //! @{

    private:

      //! Archive file names
      std::vector<std::string>                    m_file_names;

      //! data, one per file.
      Data_vector                                 m_data;
      
      std::string                                 m_tag;

      //! @}
      //! \name Constructors
      //! @{
    
    public:

      //! Default constructor
      inline T_Numbers_file_loader(const std::string& tag, const std::string& helper = "Numbers file name", const std::string& option_name = "numbers-file");

      //! @}
      //! \name Options Descriptions
      //! @{
    
    public:

      //! Check that the parsed options are valid for this loader.
      inline bool check_options(std::string& message)const;

      //! @}
      //! \name Output Prefix
      //! @{
    
    public:

      //! Access to the output prefix of this loader.
      inline std::string get_output_prefix(void)const;

      //! Access to the output prefix of this loader.
      inline std::string get_name(void)const
      {
	return "SBL::Models::T_Numbers_file_loader";
      }

      //! @}
      //! \name Data Management
      //! @{
    
    public:

      //! Access to all the containers of spheres (const).
      inline const Data_vector& get_all_data(void)const;

      //! Access to all the containers of spheres.
      inline Data_vector& get_all_data(void);

      //! Number of containers of spheres.
      inline unsigned get_number_of_data(void)const;

      //! ith container of spheres corresponding to the ith input file (const).
      inline const std::vector<FT>& get_data(unsigned i)const;

      //! ith container of spheres corresponding to the ith input file.
      inline std::vector<FT>& get_data(unsigned i);

      //! Container of spheres (use only if one input file was provided) (const).
      inline const std::vector<FT>& get_data(void)const;

      //! Container of spheres (use only if one input file was provided).
      inline std::vector<FT>& get_data(void);

      //! Once the command line options were parsed, build the containers of spheres from the input files.
      inline bool load(unsigned verbose = false, std::ostream& out = std::cout);

      //! Print high level statistics on the loaded spheres.
      inline void statistics(std::ostream& out)const;

      //! @}

    };//end class T_Numbers_file_loader

    //Implementation

    template <class FT>
    T_Numbers_file_loader<FT>::
    T_Numbers_file_loader(const std::string& tag, const std::string& helper, const std::string& option_name)
      : Base(tag),
	m_tag(tag)
    {
      this->get_options()->add_options()
	(option_name.c_str(),
	  boost::program_options::value<std::vector<std::string> >(&this->m_file_names), 
	 helper.c_str());
    }

    template <class FT>
    const typename T_Numbers_file_loader<FT>::Data_vector&
    T_Numbers_file_loader<FT>::
    get_all_data(void)const
    {
      return this->m_data;
    }

    template <class FT>
    typename T_Numbers_file_loader<FT>::Data_vector&
    T_Numbers_file_loader<FT>::
    get_all_data(void)
    {
      return this->m_data;
    }

    template <class FT>
    unsigned
    T_Numbers_file_loader<FT>::
    get_number_of_data(void)const
    {
      return this->m_data.size();
    }

    template <class FT>
    const std::vector<FT>&
    T_Numbers_file_loader<FT>::
    get_data(unsigned i)const
    {
      assert(i < this->get_number_of_data());
      return this->m_data[i];
    }

    template <class FT>
    std::vector<FT>&
    T_Numbers_file_loader<FT>::
    get_data(unsigned i)
    {
      assert(i < this->get_number_of_data());
      return this->m_data[i];
    }

    template <class FT>
    const std::vector<FT>&
    T_Numbers_file_loader<FT>::
    get_data(void)const
    {
      assert(this->get_number_of_data() == 1);
      return this->m_data.front();
    }

    template <class FT>
    std::vector<FT>&
    T_Numbers_file_loader<FT>::
    get_data(void)
    {
      assert(this->get_number_of_data() == 1);
      return this->m_data.front();
    }

    template <class FT>
    std::string
    T_Numbers_file_loader<FT>::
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

    template <class FT>
    bool
    T_Numbers_file_loader<FT>::
    check_options(std::string& message)const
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

    template <class FT>
    bool
    T_Numbers_file_loader<FT>::
    load(unsigned verbose, std::ostream& out)
    {
      this->m_data.clear();
      for(unsigned i = 0; i < this->m_file_names.size(); i++)
	{
	  try
	    {
	      std::ifstream in(this->m_file_names[i].c_str());
	      this->m_data.push_back(std::vector<FT>());
	      while(!in.eof())
		{
		  FT number;
		  in >> number;
		  this->m_data.back().push_back(number);
		}
	      in.close();
	    }
	  catch(std::exception e)
	    {
	      return false;
	    }
	}
      
      if(verbose)
	this->statistics(out);
      
      return true;
    }

    template <class FT>
    void
    T_Numbers_file_loader<FT>::
    statistics(std::ostream& out)const
    {
    }

  }//end namespace Models

}//end namespace SBL


#endif
