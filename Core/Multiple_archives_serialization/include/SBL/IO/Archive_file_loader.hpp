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
#ifndef _SBL_IO_ARCHIVE_FILE_LOADER_HPP_
#define _SBL_IO_ARCHIVE_FILE_LOADER_HPP_

/** \file Archive_file_loader.hpp
   \brief Loader for one or more boost archive files
   \author Tom Dreyfus
   \details 
   <b>Namespace</b>: None\n

   <b>Dependency level</b>: 0\n

   <b>Dependency list</b>: None\n
 
   <b>External Dependency list</b> :\n

   \li boost/program_options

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

#ifndef _BOOST_ARCHIVE_XML_IARCHIVE_HPP_
#define _BOOST_ARCHIVE_XML_IARCHIVE_HPP_
#include <boost/archive/xml_iarchive.hpp>
#endif

#ifndef _BOOST_ARCHIVE_TEXT_IARCHIVE_HPP_
#define _BOOST_ARCHIVE_TEXT_IARCHIVE_HPP_
#include <boost/archive/text_iarchive.hpp>
#endif

#ifndef _BOOST_ARCHIVE_BINARY_IARCHIVE_HPP_
#define _BOOST_ARCHIVE_BINARY_IARCHIVE_HPP_
#include <boost/archive/binary_iarchive.hpp>
#endif

namespace SBL
{

  namespace IO
  {

    //List of classes
    template <class InputArchive, class SerializedData> class T_Archive_file_loader;

    /**
       \sbl_add_loader{MolecularGeometryLoader, T_Archive_file_loader,  
        Loader for one or more boost archive files,     
       
	\details Loader for one or more boost archive files.

	\tparam InputArchive Type of the boost archive from which the data structure will be loaded.
       
	\tparam SerializedData Type of the data serialized in the archive.
       }
    */
    template <class InputArchive, class SerializedData>
    class T_Archive_file_loader : public SBL::IO::Loader_base
    {

      //Types

    public:
  
      typedef T_Archive_file_loader<InputArchive, SerializedData>   Self;

      typedef SBL::IO::Loader_base                                  Base;

      //! List of serialized data.
      typedef std::vector<SerializedData*>                          Data_vector;

      //! \name Attributes
      //! @{

    private:

      //! Archive file names
      static std::vector<std::string>             s_file_names;

      //! data, one per file.
      Data_vector                                 m_data;
      
      std::string                                 m_tag;
      
      std::string                                 m_option_name;
      
      std::string                                 m_helper;

      //! @}
      //! \name Constructors
      //! @{
    
    public:

      //! Default constructor
      inline T_Archive_file_loader(const std::string& tag, const std::string& helper = "Archive file name", const std::string& option_name = "filename,f");

      inline ~T_Archive_file_loader(void);

      //! @}
      //! \name Options Descriptions
      //! @{
    
    public:

      inline boost::program_options::options_description add_options(void) override;

      //! Check that the parsed options are valid for this loader.
      inline bool check_options(std::string& message) const override;

      //! @}
      //! \name Output Prefix
      //! @{
    
    public:

      //! Access to the output prefix of this loader.
      inline std::string get_output_prefix(void) const override;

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
      inline const SerializedData& get_data(unsigned i)const;

      //! ith container of spheres corresponding to the ith input file.
      inline SerializedData& get_data(unsigned i);

      //! Container of spheres (use only if one input file was provided) (const).
      inline const SerializedData& get_data(void)const;

      //! Container of spheres (use only if one input file was provided).
      inline SerializedData& get_data(void);

      inline std::string get_name(void) const override;

      //! Once the command line options were parsed, build the containers of spheres from the input files.
      inline bool load(unsigned verbose = false, std::ostream& out = std::cout) override;

      //! Print high level statistics on the loaded spheres.
      inline void statistics(std::ostream& out);
      
      //! @}

    };//end class T_Archive_file_loader

    //Implementation

    template <class InputArchive, class SerializedData>
    std::vector<std::string> T_Archive_file_loader<InputArchive, SerializedData>::s_file_names;

    template <class InputArchive, class SerializedData>
    T_Archive_file_loader<InputArchive, SerializedData>::
    T_Archive_file_loader(const std::string& tag, const std::string& helper, const std::string& option_name)
      : Base(),
	m_tag(tag),
	m_option_name(option_name),
	m_helper(helper)
    {
    }

    template <class InputArchive, class SerializedData>
    T_Archive_file_loader<InputArchive, SerializedData>::
    ~T_Archive_file_loader(void)
    {
      for(unsigned i = 0; i < this->m_data.size(); i++)
	delete this->m_data[i];
      this->m_data.clear();
    }

    template <class InputArchive, class SerializedData>
    boost::program_options::options_description
    T_Archive_file_loader<InputArchive, SerializedData>::
    add_options(void)
    {
      boost::program_options::options_description options(this->m_helper);
      options.add_options()
	(this->m_option_name.c_str(),
	 boost::program_options::value<std::vector<std::string> >(&Self::s_file_names), 
	 this->m_helper.c_str());
      return options;
    }

    template <class InputArchive, class SerializedData>
    const typename T_Archive_file_loader<InputArchive, SerializedData>::Data_vector&
    T_Archive_file_loader<InputArchive, SerializedData>::
    get_all_data(void)const
    {
      return this->m_data;
    }

    template <class InputArchive, class SerializedData>
    typename T_Archive_file_loader<InputArchive, SerializedData>::Data_vector&
    T_Archive_file_loader<InputArchive, SerializedData>::
    get_all_data(void)
    {
      return this->m_data;
    }

    template <class InputArchive, class SerializedData>
    unsigned
    T_Archive_file_loader<InputArchive, SerializedData>::
    get_number_of_data(void)const
    {
      return this->m_data.size();
    }

    template <class InputArchive, class SerializedData>
    const SerializedData&
    T_Archive_file_loader<InputArchive, SerializedData>::
    get_data(unsigned i)const
    {
      assert(i < this->get_number_of_data());
      return *this->m_data[i];
    }

    template <class InputArchive, class SerializedData>
    SerializedData&
    T_Archive_file_loader<InputArchive, SerializedData>::
    get_data(unsigned i)
    {
      assert(i < this->get_number_of_data());
      return *this->m_data[i];
    }

    template <class InputArchive, class SerializedData>
    const SerializedData&
    T_Archive_file_loader<InputArchive, SerializedData>::
    get_data(void)const
    {
      assert(this->get_number_of_data() == 1);
      return *this->m_data.front();
    }

    template <class InputArchive, class SerializedData>
    SerializedData&
    T_Archive_file_loader<InputArchive, SerializedData>::
    get_data(void)
    {
      assert(this->get_number_of_data() == 1);
      return *this->m_data.front();
    }

    template <class InputArchive, class SerializedData>
    std::string
    T_Archive_file_loader<InputArchive, SerializedData>::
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
	  prefix_oss << "_f_" << sub_file_name << "_";
	}

      return prefix_oss.str();
    }

    template <class InputArchive, class SerializedData>
    bool
    T_Archive_file_loader<InputArchive, SerializedData>::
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

    template <class InputArchive, class SerializedData>
    std::string
    T_Archive_file_loader<InputArchive, SerializedData>::
    get_name(void)const
    {
      return "SBL::IO::T_Archive_file_loader";
    }

    template <class InputArchive, class SerializedData>
    bool
    T_Archive_file_loader<InputArchive, SerializedData>::
    load(unsigned verbose, std::ostream& out)
    {
      for(unsigned i = 0; i < this->m_data.size(); i++)
	delete this->m_data[i];
      this->m_data.clear();

      for(unsigned i = 0; i < Self::s_file_names.size(); i++)
	{
	  try
	    {
	      std::ifstream in(Self::s_file_names[i].c_str());
	      InputArchive* ar = new InputArchive(in);
	      this->m_data.push_back(new SerializedData());
	      *ar >> boost::serialization::make_nvp(this->m_tag.c_str(), *this->m_data.back());
	      delete ar;
	      in.close();
	    }
	  catch(std::exception e)
	    {
	      std::cerr << "Error while parsing the input files" << std::endl;
	      return false;
	    }
	}
      
      if(verbose)
	Self::statistics(out);
      
      return true;
    }

    template <class InputArchive, class SerializedData>
    void
    T_Archive_file_loader<InputArchive, SerializedData>::
    statistics(std::ostream& out)
    {
    }

  }//end namespace IO

}//end namespace SBL


#endif
