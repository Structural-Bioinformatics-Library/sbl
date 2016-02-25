#ifndef _SBL_MODELS_TRANSITION_PATHS_FILE_LOADER_HPP_
#define _SBL_MODELS_TRANSITION_PATHS_FILE_LOADER_HPP_

/** \file Transition_paths_file_loader.hpp
   \brief Loader for one or more txt files listing transition paths.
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

#ifndef _BOOST_TUPLE_TUPLE_HPP_
#define _BOOST_TUPLE_TUPLE_HPP_
#include <boost/tuple/tuple.hpp>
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
    template <class SampleRep> class T_Transition_paths_file_loader;


    /**
       \sbl_add_package_main_class{FileLoader, T_Transition_paths_file_loader,
       Loader for one or more txt files listing dD points,

       \tparam SampleRep  Representation of a points in dimension D.
       }
    */
    template <class SampleRep>
    class T_Transition_paths_file_loader
    {

      //Types

    public:
  
      typedef T_Transition_paths_file_loader<SampleRep> Self;

      //! Representation of a sample.
      typedef SampleRep                                 Sample_rep;

      //! a path: (min, min, saddle).
      typedef boost::tuple<Sample_rep, Sample_rep, Sample_rep> Transition_path;

      //! loaded paths
      typedef std::vector<Transition_path>                      Transition_path_vector;

      //! \name Attributes
      //! @{

    public:

      //! Description of the command line options.
      boost::program_options::options_description m_description;

      //! File names listing the points.
      std::vector<std::string>                    m_file_names;

      //! Containers for the points, one per file.
      std::vector<Transition_path_vector>         m_paths;

      //! @}
      //! \name Constructors
      //! @{
    
    public:

      //! Default constructor
      inline T_Transition_paths_file_loader(void);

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

      //! Access to all the containers of points (const).
      inline const std::vector<Transition_path_vector>& get_all_data(void)const;

      //! Access to all the containers of points.
      inline std::vector<Transition_path_vector>& get_all_data(void);

      //! Number of containers of points.
      inline unsigned get_number_of_data(void)const;

      //! ith container of points corresponding to the ith input file (const).
      inline const Transition_path_vector& get_data(unsigned i)const;

      //! ith container of points corresponding to the ith input file.
      inline Transition_path_vector& get_data(unsigned i);

      //! Container of points (use only if one input file was provided) (const).
      inline const Transition_path_vector& get_data(void)const;

      //! Container of points (use only if one input file was provided).
      inline Transition_path_vector& get_data(void);

      //! Once the command line options were parsed, build the containers of points from the input files.
      inline bool build(void);

      //! Print high level statistics on the loaded points.
      inline void statistics(std::ostream& out, unsigned verbose = 0)const;

      //! @}

    };//end class T_Transition_paths_file_loader

    //Implementation

    template <class SampleRep>
    T_Transition_paths_file_loader<SampleRep>::
    T_Transition_paths_file_loader(void)
      : m_description("Transition Paths loader")
    {
      this->m_description.add_options()
	("transition-paths",
	 boost::program_options::value<std::vector<std::string> >(&this->m_file_names), 
	 "Input text file of transition paths between samples ");
    }

    template <class SampleRep>
    const std::vector<typename T_Transition_paths_file_loader<SampleRep>::Transition_path_vector>&
    T_Transition_paths_file_loader<SampleRep>::
    get_all_data(void)const
    {
      return this->m_paths;
    }

    template <class SampleRep>
    std::vector<typename T_Transition_paths_file_loader<SampleRep>::Transition_path_vector>&
    T_Transition_paths_file_loader<SampleRep>::
    get_all_data(void)
    {
      return this->m_paths;
    }

    template <class SampleRep>
    unsigned
    T_Transition_paths_file_loader<SampleRep>::
    get_number_of_data(void)const
    {
      return this->m_paths.size();
    }

    template <class SampleRep>
    const typename T_Transition_paths_file_loader<SampleRep>::Transition_path_vector&
    T_Transition_paths_file_loader<SampleRep>::
    get_data(unsigned i)const
    {
      assert(i < this->get_number_of_data());
      return this->m_paths[i];
    }

    template <class SampleRep>
    typename T_Transition_paths_file_loader<SampleRep>::Transition_path_vector&
    T_Transition_paths_file_loader<SampleRep>::
    get_data(unsigned i)
    {
      assert(i < this->get_number_of_data());
      return this->m_paths[i];
    }

    template <class SampleRep>
    const typename T_Transition_paths_file_loader<SampleRep>::Transition_path_vector&
    T_Transition_paths_file_loader<SampleRep>::
    get_data(void)const
    {
      assert(this->get_number_of_data() == 1);
      return this->m_paths[0];
    }

    template <class SampleRep>
    typename T_Transition_paths_file_loader<SampleRep>::Transition_path_vector&
    T_Transition_paths_file_loader<SampleRep>::
    get_data(void)
    {
      assert(this->get_number_of_data() == 1);
      return this->m_paths[0];
    }
    
    template <class SampleRep>
    const boost::program_options::options_description&
    T_Transition_paths_file_loader<SampleRep>::
    get_options_description(void)const
    {
      return this->m_description;
    }

    template <class SampleRep>
    boost::program_options::options_description&
    T_Transition_paths_file_loader<SampleRep>::
    get_options_description(void)
    {
      return this->m_description;
    }

    template <class SampleRep>
    std::string
    T_Transition_paths_file_loader<SampleRep>::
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

    template <class SampleRep>
    bool
    T_Transition_paths_file_loader<SampleRep>::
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

    template <class SampleRep>
    bool
    T_Transition_paths_file_loader<SampleRep>::
    build(void)
    {
      this->m_paths.clear();
      for(unsigned i = 0; i < this->m_file_names.size(); i++)
	{
	  std::ifstream in(this->m_file_names[i].c_str());
	  this->m_paths.push_back(Transition_path_vector());
	  while(!in.eof())
	    {
	      Sample_rep min1, min2, saddle;
	      try
		{
		  //waiting that a better solution is implemented for checking a line format
		  std::string line;
		  std::getline(in, line);
		  if(line.size() < 2)
		    continue;
		  std::istringstream iss(line);
		  iss >> min1 >> min2 >> saddle;
		  this->m_paths.back().push_back(boost::make_tuple(min1, min2, saddle));
		}
	      catch(std::exception e)
		{
		  std::cerr << "Error while parsing the file " << this->m_file_names[i] << std::endl;
		  return false;
		}
	    }
  
	  in.close();
	}
      return true;
    }

    template <class SampleRep>
    void
    T_Transition_paths_file_loader<SampleRep>::
    statistics(std::ostream& out, unsigned verbose)const
    {
      out << "Number of loaded data: " << this->m_paths.size() << std::endl;
      for(unsigned i = 0; i < this->m_paths.size(); i++)
	out << "-- Number of loaded transition paths: " << this->m_paths[i].size() << std::endl;
    }

  }//end namespace Models

}//end namespace SBL


#endif
