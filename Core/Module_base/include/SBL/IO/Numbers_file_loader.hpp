// Copyright (c) 2008-2014 Inria Sophia Antipolis - Méditerranée (France).
// All rights reserved.
//
// This file is part of the STRUCTURAL BIOINFORMATICS LIBRARY (SBL, see http://sbl.inria.fr).
// Inria freely grants, for the duration of the copyright, the worldwide non-exclusive right
// to use this file for non-commercial research purposes only.
// This file remains at your institution and is not published, distributed, 
// or otherwise transferred or made available to other than institution employees
// and students involved in research under your supervision.
//
// NO COMMERCIAL USE, EXPLOITATION NOR DISTRIBUTION IS AUTHORIZED BY THIS LICENSE. 
// PLEASE CONTACT Inria IF SUCH USE IS DESIRED (sbl-contact@inria.fr).
//
// This file is provided "as is" and user undertakes to use the file on its own and entire liability. 
// Any express or implied warranties, including, but not limited to, the implied warranties of merchantability 
// and fitness for a particular purpose are disclaimed.
//
// You should have received a copy of the license along with SBL (see LICENSE.txt). 
// If not, see <http://sbl.inria.fr/license>
//
// Author(s)     : Frédéric Cazals <frederic.cazals@inria.fr>
//                 Tom Dreyfus <tom.dreyfus@inria.fr>
//                
//

#ifndef _SBL_MODELS_NUMBERS_FILE_LOADER_HPP_
#define _SBL_MODELS_NUMBERS_FILE_LOADER_HPP_

/** \file Numbers_file_loader.hpp

   \brief Loader for files listing numbers

   \author Frederic Cazals and Tom Dreyfus
 */

#ifndef _SBL_IO_LOADER_BASE_HPP_
#include <SBL/IO/Loader_base.hpp>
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

  namespace IO
  {

    //List of classes
    template <class FT, class Tag> class T_Numbers_file_loader;

    /**
       \sbl_add_package_main_class{Module_base, T_Numbers_file_loader,  
       Loader for files listing numbers,
       
       \tparam FT  Type of the numbers to load.
       }
    */
    template <class FT, class Tag = void>
    class T_Numbers_file_loader : public SBL::IO::Loader_base
    {

      //Types

    public:
  
      typedef T_Numbers_file_loader<FT, Tag>   Self;

      typedef SBL::IO::Loader_base                             Base;

      //! List of serialized data.
      typedef std::vector<std::vector<FT> >                         Data_vector;

      //! \name Attributes
      //! @{

    private:

      //! Archive file names
      static std::vector<std::string>             s_file_names;

      //! data, one per file.
      Data_vector                                 m_data;
      
      std::string                                 m_tag;
      
      std::string                                 m_helper;
      
      std::string                                 m_option_name;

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
      inline bool check_options(std::string& message) const override;

      //! @}
      //! \name Output Prefix
      //! @{
    
    public:

      //! Access to the output prefix of this loader.
      inline std::string get_output_prefix(void) const override;

      inline std::string get_name(void) const override {return "SBL::IO::T_Numbers_file_loader";}

      //! @}
      //! \name Data Management
      //! @{
    
    public:

      //! Access to the input filenames.
      static inline std::vector<std::string>& get_file_names(void);
      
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
      inline bool load(unsigned verbose = false, std::ostream& out = std::cout) override;

      inline boost::program_options::options_description add_options(void) override;
      //! Print high level statistics on the loaded spheres.
      inline void statistics(std::ostream& out) const;

      //! @}

    };//end class T_Numbers_file_loader

    //Implementation

    template <class FT, class Tag>
    std::vector<std::string> T_Numbers_file_loader<FT, Tag>::s_file_names;

    template <class FT, class Tag>
    T_Numbers_file_loader<FT, Tag>::
    T_Numbers_file_loader(const std::string& tag, const std::string& helper, const std::string& option_name)
      : Base(),
	m_tag(tag),
	m_helper(helper),
	m_option_name(option_name)
    {
    }

    template <class FT, class Tag>
    boost::program_options::options_description
    T_Numbers_file_loader<FT, Tag>::
    add_options(void)
    {
      boost::program_options::options_description options(this->m_tag);
      this->get_options()->add_options()
	(this->m_option_name.c_str(),
	  boost::program_options::value<std::vector<std::string> >(&Self::s_file_names), 
	 this->m_helper.c_str());
      return options;
    }

    template <class FT, class Tag>
    std::vector<std::string>&
    T_Numbers_file_loader<FT, Tag>::
    get_file_names(void)
    {
      return Self::s_file_names;
    }
      
    template <class FT, class Tag>
    const typename T_Numbers_file_loader<FT, Tag>::Data_vector&
    T_Numbers_file_loader<FT, Tag>::
    get_all_data(void)const
    {
      return this->m_data;
    }

    template <class FT, class Tag>
    typename T_Numbers_file_loader<FT, Tag>::Data_vector&
    T_Numbers_file_loader<FT, Tag>::
    get_all_data(void)
    {
      return this->m_data;
    }

    template <class FT, class Tag>
    unsigned
    T_Numbers_file_loader<FT, Tag>::
    get_number_of_data(void)const
    {
      return this->m_data.size();
    }

    template <class FT, class Tag>
    const std::vector<FT>&
    T_Numbers_file_loader<FT, Tag>::
    get_data(unsigned i)const
    {
      assert(i < this->get_number_of_data());
      return this->m_data[i];
    }

    template <class FT, class Tag>
    std::vector<FT>&
    T_Numbers_file_loader<FT, Tag>::
    get_data(unsigned i)
    {
      assert(i < this->get_number_of_data());
      return this->m_data[i];
    }

    template <class FT, class Tag>
    const std::vector<FT>&
    T_Numbers_file_loader<FT, Tag>::
    get_data(void)const
    {
      assert(this->get_number_of_data() == 1);
      return this->m_data.front();
    }

    template <class FT, class Tag>
    std::vector<FT>&
    T_Numbers_file_loader<FT, Tag>::
    get_data(void)
    {
      assert(this->get_number_of_data() == 1);
      return this->m_data.front();
    }

    template <class FT, class Tag>
    std::string
    T_Numbers_file_loader<FT, Tag>::
    get_output_prefix(void)const
    {
      std::ostringstream prefix_oss;
      for(unsigned index = 0; index < Self::s_file_names.size(); index++)
	{
	  std::size_t i = Self::s_file_names[index].find_last_of('/');
	  if(i == std::string::npos) i = 0;
	  else i+=1;
	  std::size_t j = Self::s_file_names[index].find_last_of('.');
	  if(j == std::string::npos)  j = Self::s_file_names[index].size();
	  std::string sub_file_name = Self::s_file_names[index].substr(i, j - i);
	  prefix_oss << "_" << this->m_option_name << "_" << sub_file_name << "_";
	}

      return prefix_oss.str();
    }

    template <class FT, class Tag>
    bool
    T_Numbers_file_loader<FT, Tag>::
    check_options(std::string& message)const
    {
      std::ostringstream oss;
      oss << "Error: ";
      for(unsigned i = 0; i < Self::s_file_names.size(); i++)
	{
	  std::ifstream in(Self::s_file_names[i].c_str());
	  if(!in.is_open())
	    {
	      oss << "Cannot open " << Self::s_file_names[i] << " .";
	      message = oss.str();
	      return false;
	    }
	  in.close();
	}

      return true;
    }

    template <class FT, class Tag>
    bool
    T_Numbers_file_loader<FT, Tag>::
    load(unsigned verbose, std::ostream& out)
    {
      this->m_data.clear();
      for(unsigned i = 0; i < Self::s_file_names.size(); i++)
	{
	  try
	    {
	      std::ifstream in(Self::s_file_names[i].c_str());
	      this->m_data.push_back(std::vector<FT>());
	      while(!in.eof())
		{
		  FT number;
		  in >> number;
		  if(in.eof())
		    continue;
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

    template <class FT, class Tag>
    void
    T_Numbers_file_loader<FT, Tag>::
    statistics(std::ostream& out)const
    {
      out << "Number of loaded files: " << this->m_data.size() << std::endl;
    }

  }//end namespace IO

}//end namespace SBL


#endif
