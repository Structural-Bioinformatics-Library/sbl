#ifndef _SBL_IO_TRANSITION_GRAPH_LOADER_HPP_
#define _SBL_IO_TRANSITION_GRAPH_LOADER_HPP_

/** \file Transition_graph_loader.hpp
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

#include <SBL/IO/Transition_graph_serialize.hpp>

namespace SBL
{

  namespace IO
  {

    //List of classes
    template <class InputArchive, class TransitionGraphTraits> class T_Transition_graph_loader;

    /**
       \sbl_add_package_main_class{Transition_graph_traits, T_Transition_graph_loader,  
        Loader for one or more boost archive files,     
       
       \tparam Sphere3  Representation of a 3D sphere.
       
       \tparam Point3  Representation of the center of a 3D sphere.
       }
    */
    template <class InputArchive, class TransitionGraphTraits>
    class T_Transition_graph_loader : public SBL::IO::Loader_base
    {

      //Types

    public:
  
      typedef T_Transition_graph_loader<InputArchive, TransitionGraphTraits>   Self;

      typedef SBL::IO::Loader_base                                        Base;

      //! List of serialized data.
      typedef std::vector<typename TransitionGraphTraits::Graph*>              Data_vector;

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
      inline T_Transition_graph_loader(const std::string& tag = "Transition Graph Loader",
				       const std::string& helper = "Transition graph archive",
				       const std::string& option_name = "transition-graph");

      //! @}
      //! \name Options Descriptions
      //! @{
    
    public:

      //! \copydoc SBL::Modules::Module_base::check_options
      inline bool check_options(std::string& message) const override;

      //! @}
      //! \name Output Prefix
      //! @{
    
    public:

      //! \copydoc SBL::Modules::Module_base::add_options(void)const
      inline boost::program_options::options_description add_options(void) override;

      //! \copydoc SBL::Modules::Module_base::get_output_prefix
      inline std::string get_output_prefix(void) const override;

      //! \copydoc SBL::Modules::Module_base::get_name
      inline std::string get_name(void) const override
      {
	return "SBL::IO::T_Transition_graph_loader";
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
      inline const typename TransitionGraphTraits::Graph& get_data(unsigned i)const;

      //! ith container of spheres corresponding to the ith input file.
      inline typename TransitionGraphTraits::Graph& get_data(unsigned i);

      //! Container of spheres (use only if one input file was provided) (const).
      inline const typename TransitionGraphTraits::Graph& get_data(void)const;

      //! Container of spheres (use only if one input file was provided).
      inline typename TransitionGraphTraits::Graph& get_data(void);

      //! Once the command line options were parsed, build the containers of spheres from the input files.
      inline bool load(unsigned verbose = false, std::ostream& out = std::cout) override;

      //! Print high level statistics on the loaded spheres.
      inline void statistics(std::ostream& out) const;

      //! @}

    };//end class T_Transition_graph_loader

    //Implementation

    template <class InputArchive, class TransitionGraphTraits>
    std::vector<std::string> T_Transition_graph_loader<InputArchive, TransitionGraphTraits>::s_file_names;

    template <class InputArchive, class TransitionGraphTraits>
    T_Transition_graph_loader<InputArchive, TransitionGraphTraits>::
    T_Transition_graph_loader(const std::string& tag, const std::string& helper, const std::string& option_name)
      : Base(),
	m_tag(tag),
	m_helper(helper),
	m_option_name(option_name)
    {
    }

    template <class InputArchive, class TransitionGraphTraits>
    boost::program_options::options_description
    T_Transition_graph_loader<InputArchive, TransitionGraphTraits>::
    add_options(void)
    {
      boost::program_options::options_description options(this->m_tag.c_str());
      options.add_options()
	(this->m_option_name.c_str(),
	 boost::program_options::value<std::vector<std::string> >(&Self::s_file_names), 
	 this->m_helper.c_str());
      return options;
    }

    template <class InputArchive, class TransitionGraphTraits>
    const typename T_Transition_graph_loader<InputArchive, TransitionGraphTraits>::Data_vector&
    T_Transition_graph_loader<InputArchive, TransitionGraphTraits>::
    get_all_data(void)const
    {
      return this->m_data;
    }

    template <class InputArchive, class TransitionGraphTraits>
    typename T_Transition_graph_loader<InputArchive, TransitionGraphTraits>::Data_vector&
    T_Transition_graph_loader<InputArchive, TransitionGraphTraits>::
    get_all_data(void)
    {
      return this->m_data;
    }

    template <class InputArchive, class TransitionGraphTraits>
    unsigned
    T_Transition_graph_loader<InputArchive, TransitionGraphTraits>::
    get_number_of_data(void)const
    {
      return this->m_data.size();
    }

    template <class InputArchive, class TransitionGraphTraits>
    const typename TransitionGraphTraits::Graph&
    T_Transition_graph_loader<InputArchive, TransitionGraphTraits>::
    get_data(unsigned i)const
    {
      assert(i < this->get_number_of_data());
      return *this->m_data[i];
    }

    template <class InputArchive, class TransitionGraphTraits>
    typename TransitionGraphTraits::Graph&
    T_Transition_graph_loader<InputArchive, TransitionGraphTraits>::
    get_data(unsigned i)
    {
      assert(i < this->get_number_of_data());
      return *this->m_data[i];
    }

    template <class InputArchive, class TransitionGraphTraits>
    const typename TransitionGraphTraits::Graph&
    T_Transition_graph_loader<InputArchive, TransitionGraphTraits>::
    get_data(void)const
    {
      assert(this->get_number_of_data() == 1);
      return *this->m_data.front();
    }

    template <class InputArchive, class TransitionGraphTraits>
    typename TransitionGraphTraits::Graph&
    T_Transition_graph_loader<InputArchive, TransitionGraphTraits>::
    get_data(void)
    {
      assert(this->get_number_of_data() == 1);
      return *this->m_data.front();
    }

    template <class InputArchive, class TransitionGraphTraits>
    std::string
    T_Transition_graph_loader<InputArchive, TransitionGraphTraits>::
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

    template <class InputArchive, class TransitionGraphTraits>
    bool
    T_Transition_graph_loader<InputArchive, TransitionGraphTraits>::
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

    template <class InputArchive, class TransitionGraphTraits>
    bool
    T_Transition_graph_loader<InputArchive, TransitionGraphTraits>::
    load(unsigned verbose, std::ostream& out)
    {
      this->m_data.clear();
      for(unsigned i = 0; i < Self::s_file_names.size(); i++)
	{
	  try
	    {
	      std::ifstream in(Self::s_file_names[i].c_str());
	      InputArchive* ar = new InputArchive(in);
	      this->m_data.push_back(new typename TransitionGraphTraits::Graph());
	      *ar & boost::serialization::make_nvp("transition_graph", *this->m_data.back());
	      // SBL::IO::load<typename TransitionGraphTraits::Sample_rep, 
	      // 		    typename TransitionGraphTraits::Sample_weight, 
	      // 		    typename TransitionGraphTraits::Vertex_container, 
	      // 		    typename TransitionGraphTraits::Edge_container>(*ar, *this->m_data.back());

	      delete ar;
	      in.close();
	    }
	  catch(std::exception e)
	    {
	      out << "Problem while loading the transition graph !" << std::endl;
	      return false;
	    }
	}
      
      if(verbose)
	this->statistics(out);
      
      return true;
    }

    template <class InputArchive, class TransitionGraphTraits>
    void
    T_Transition_graph_loader<InputArchive, TransitionGraphTraits>::
    statistics(std::ostream& out)const
    {
    }

  }//end namespace IO

}//end namespace SBL


#endif
