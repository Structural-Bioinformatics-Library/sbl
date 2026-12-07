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
#ifndef _SBL_IO_MULTIPLE_ARCHIVES_XML_ARCHIVE_FILE_LOADER_HPP_
#define _SBL_IO_MULTIPLE_ARCHIVES_XML_ARCHIVE_FILE_LOADER_HPP_

/** \file Multiple_archives_xml_archive_file_loader.hpp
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

#ifndef _SBL_IO_MULTIPLE_ARCHIVES_SERIALIZATION_XML_ARCHIVE_HPP_
#include <SBL/IO/Multiple_archives_serialization_xml_archive.hpp>
#endif

namespace SBL
{

  namespace IO
  {

    //List of classes
    template <class SecondaryArchive, class SecondaryData, class SerializedData> class T_Multiple_archives_xml_archive_file_loader;

    /**
       \sbl_add_loader{Multiple_archives_serialization, T_Multiple_archives_xml_archive_file_loader,  
        Loader for one or more multiple archives xml archive files,  
       
	\details Loader for one or more multiple archives xml archive files.

	\tparam SecondaryArchive Type of the secondary archive where the full data are stored.

	\tparam SecondaryData Type of the data fully stored in the secondary archive.
       
	\tparam SerializedData Type of the data serialized in the archive.   
       
       }
    */
    template <class SecondaryArchive, class SecondaryData, class SerializedData>
    class T_Multiple_archives_xml_archive_file_loader : public SBL::IO::Loader_base
    {

      //Types

    public:
  
      typedef T_Multiple_archives_xml_archive_file_loader<SecondaryArchive, SecondaryData, SerializedData>   Self;

      typedef SBL::IO::T_Multiple_archives_serialization_xml_iarchive<SecondaryData, SecondaryArchive>       Input_archive;

      typedef SBL::IO::Loader_base                             Base;

      //! List of serialized data.
      typedef std::vector<SerializedData>                           Data_vector;

      //! \name Attributes
      //! @{

    private:

      //! Archive file names
      std::vector<std::string>                    m_file_names;

      std::string                                 m_secondary_file_name;

      //! data, one per file.
      Data_vector                                 m_data;

      std::vector<SecondaryData*>                 m_secondary_data;
       
      std::string                                 m_tag;

      std::string                                 m_option_name;

      std::string                                 m_sec_option_name;

      //! @}
      //! \name Constructors
      //! @{
    
    public:

      //! Default constructor
      inline T_Multiple_archives_xml_archive_file_loader(const std::string& tag, const std::string& sec_helper = "Secondary archive file name", const std::string& sec_option_name = "secondary-archive", const std::string& helper = "", const std::string& option_name = "");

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

      //! Container of spheres (use only if one input file was provided) (const).
      inline const std::vector<SecondaryData*>& get_secondary_data(void)const;

      //! Container of spheres (use only if one input file was provided).
      inline std::vector<SecondaryData*>& get_secondary_data(void);

      //! Once the command line options were parsed, build the containers of spheres from the input files.
      inline bool load(unsigned verbose = false, std::ostream& out = std::cout);

      //! Print high level statistics on the loaded spheres.
      inline void statistics(std::ostream& out)const;

      //! @}

    };//end class T_Multiple_archives_xml_archive_file_loader

    //Implementation

    template <class SecondaryArchive, class SecondaryData, class SerializedData>
    T_Multiple_archives_xml_archive_file_loader<SecondaryArchive, SecondaryData, SerializedData>::
    T_Multiple_archives_xml_archive_file_loader(const std::string& tag, const std::string& sec_helper, const std::string& sec_option_name, const std::string& helper, const std::string& option_name)
      : Base(sec_helper),
	m_tag(tag),
	m_sec_option_name(sec_option_name),
	m_option_name(option_name)
    {
      if(option_name.size() == 0)
	this->get_options()->add_options()
	  (sec_option_name.c_str(),
	   boost::program_options::value<std::string>(&this->m_secondary_file_name), 
	   sec_helper.c_str());
      else
	this->get_options()->add_options()
	  (sec_option_name.c_str(),
	   boost::program_options::value<std::string>(&this->m_secondary_file_name), 
	   sec_helper.c_str())
	  (option_name.c_str(),
	   boost::program_options::value<std::vector<std::string> >(&this->m_file_names), 
	   helper.c_str());
    }

    template <class SecondaryArchive, class SecondaryData, class SerializedData>
    const typename T_Multiple_archives_xml_archive_file_loader<SecondaryArchive, SecondaryData, SerializedData>::Data_vector&
    T_Multiple_archives_xml_archive_file_loader<SecondaryArchive, SecondaryData, SerializedData>::
    get_all_data(void)const
    {
      return this->m_data;
    }

    template <class SecondaryArchive, class SecondaryData, class SerializedData>
    typename T_Multiple_archives_xml_archive_file_loader<SecondaryArchive, SecondaryData, SerializedData>::Data_vector&
    T_Multiple_archives_xml_archive_file_loader<SecondaryArchive, SecondaryData, SerializedData>::
    get_all_data(void)
    {
      return this->m_data;
    }

    template <class SecondaryArchive, class SecondaryData, class SerializedData>
    unsigned
    T_Multiple_archives_xml_archive_file_loader<SecondaryArchive, SecondaryData, SerializedData>::
    get_number_of_data(void)const
    {
      return this->m_data.size();
    }

    template <class SecondaryArchive, class SecondaryData, class SerializedData>
    const SerializedData&
    T_Multiple_archives_xml_archive_file_loader<SecondaryArchive, SecondaryData, SerializedData>::
    get_data(unsigned i)const
    {
      assert(i < this->get_number_of_data());
      return this->m_data[i];
    }

    template <class SecondaryArchive, class SecondaryData, class SerializedData>
    SerializedData&
    T_Multiple_archives_xml_archive_file_loader<SecondaryArchive, SecondaryData, SerializedData>::
    get_data(unsigned i)
    {
      assert(i < this->get_number_of_data());
      return this->m_data[i];
    }

    template <class SecondaryArchive, class SecondaryData, class SerializedData>
    const SerializedData&
    T_Multiple_archives_xml_archive_file_loader<SecondaryArchive, SecondaryData, SerializedData>::
    get_data(void)const
    {
      assert(this->get_number_of_data() == 1);
      return this->m_data.front();
    }

    template <class SecondaryArchive, class SecondaryData, class SerializedData>
    SerializedData&
    T_Multiple_archives_xml_archive_file_loader<SecondaryArchive, SecondaryData, SerializedData>::
    get_data(void)
    {
      assert(this->get_number_of_data() == 1);
      return this->m_data.front();
    }

    template <class SecondaryArchive, class SecondaryData, class SerializedData>
    const std::vector<SecondaryData>&
    T_Multiple_archives_xml_archive_file_loader<SecondaryArchive, SecondaryData, SerializedData>::
    get_secondary_data(void)const
    {
      return this->m_secondary_data;
    }

    template <class SecondaryArchive, class SecondaryData, class SerializedData>
    std::vector<SecondaryData>&
    T_Multiple_archives_xml_archive_file_loader<SecondaryArchive, SecondaryData, SerializedData>::
    get_secondary_data(void)
    {
      return this->m_secondary_data;
    }

    template <class SecondaryArchive, class SecondaryData, class SerializedData>
    std::string
    T_Multiple_archives_xml_archive_file_loader<SecondaryArchive, SecondaryData, SerializedData>::
    get_output_prefix(void)const
    {
      std::ostringstream prefix_oss;
      for(unsigned index = 0; index < this->m_file_names.size(); index++)
	{
	  std::size_t i = this->m_file_names[index].find_last_of('/');
	  if(i == std::string::npos) i = 0;
	  else i+=1;
	  std::size_t j = this->m_file_names[index].find_last_of('.');
	  if(j == std::string::npos)  j = this->m_file_names[index].size();
	  std::string sub_file_name = this->m_file_names[index].substr(i, j - i);
	  prefix_oss << "_" << this->m_option_name << "_" << sub_file_name << "_";
	}
      if(this->m_secondary_file_name.size() > 0)
	{
	  std::size_t i = this->m_secondary_file_name.find_last_of('/');
	  if(i == std::string::npos) i = 0;
	  else i+=1;
	  std::size_t j = this->m_secondary_file_name.find_last_of('.');
	  if(j == std::string::npos)  j = this->m_secondary_file_name.size();
	  std::string sub_file_name = this->m_secondary_file_name.substr(i, j - i);
	  prefix_oss << "_" << this->m_sec_option_name << "_" << sub_file_name << "_";
	}
      return prefix_oss.str();
    }

    template <class SecondaryArchive, class SecondaryData, class SerializedData>
    bool
    T_Multiple_archives_xml_archive_file_loader<SecondaryArchive, SecondaryData, SerializedData>::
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

      if(this->m_secondary_file_name.size() > 0)
	{
	  std::ifstream in(this->m_secondary_file_name.c_str());
	  if(!in.is_open())
	    {
	      oss << "Cannot open " << this->m_secondary_file_name << " .";
	      message = oss.str();
	      return false;
	    }
	  in.close();
	}
      return true;
    }

    template <class SecondaryArchive, class SecondaryData, class SerializedData>
    bool
    T_Multiple_archives_xml_archive_file_loader<SecondaryArchive, SecondaryData, SerializedData>::
    load(unsigned verbose, std::ostream& out)
    {
      this->m_data.clear();
      for(unsigned i = 0; i < this->m_secondary_data.size(); i++)
	delete this->m_secondary_data[i];
      this->m_secondary_data.clear();

      if(this->m_secondary_file_name.size() > 0)
	{
	  try
	    {
	      std::ifstream in(this->m_secondary_file_name.c_str());
	      Input_archive::get_data(in, std::back_inserter(this->m_secondary_data));
	      in.close();
	    }
	  catch(std::exception e)
	    {
	      return false;
	    }

	}

      for(unsigned i = 0; i < this->m_file_names.size(); i++)
	{
	  try
	    {
	      std::ifstream in(this->m_file_names[i].c_str());
	      Input_archive* ar = new Input_archive(in, this->m_secondary_data.begin(), this->m_secondary_data.end());
	      this->m_data.push_back(SerializedData());
	      *ar >> boost::serialization::make_nvp(this->m_tag.c_str(), this->m_data.back());
	      delete ar;
	      in.close();
	    }
	  catch(std::exception e)
	    {
	      return false;
	    }
	}
      
      if(verbose)
	Base::statistics(out);
      
      return true;
    }

  }//end namespace IO

}//end namespace SBL


#endif
