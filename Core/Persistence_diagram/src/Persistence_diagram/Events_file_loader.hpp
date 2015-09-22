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
#ifndef _SBL_MODELS_EVENTS_FILE_LOADER_HPP_
#define _SBL_MODELS_EVENTS_FILE_LOADER_HPP_

/** \file Events_file_loader.hpp
   \brief Loader for one or more txt files listing events.
   \author Tom Dreyfus
   \details 
   <b>Namespace</b>: None\n

   <b>Dependency level</b>: 0\n

   <b>Dependency list</b>: None\n
 
   <b>External Dependency list</b> :\n

   \li boost/program_options
   
*/

#ifndef _SBL_MODULE_LOADER_BASE_HPP_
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

  namespace Models
  {

    //List of classes
    template <class IndexType, class FT> class T_Events_file_loader;


    /**
       \sbl_add_package_main_class{MolecularGeometryLoader, T_Events_file_loader,
       Loader for one or more txt files listing events,

       \tparam FT  Representation of a weight.
       }
    */
    template <class IndexType, class FT>
    class T_Events_file_loader : public SBL::IO::Loader_base
    {

      //Types

    public:
  
      typedef T_Events_file_loader<IndexType, FT>            Self;

      typedef SBL::IO::Loader_base                   Base;

      typedef std::pair<IndexType, IndexType>             Edge;

      typedef std::pair<FT, IndexType>                    Weighted_vertex;

      typedef std::pair<FT, Edge>                         Weighted_edge; 

      //! List of events in a file.
      typedef std::vector<Weighted_vertex>                Weighted_vertex_vector;

      typedef std::vector<Weighted_edge>                  Weighted_edge_vector;

      //! \name Attributes
      //! @{

    private:

      //! File names listing the events.
      std::vector<std::string>                    m_file_names;

      //! Containers for the events, one per file.
      std::vector<Weighted_vertex_vector>         m_new_events;

      std::vector<Weighted_edge_vector>           m_union_events;

      FT                                          m_remove_before;

      FT                                          m_remove_after;

      //! @}
      //! \name Constructors
      //! @{
    
    public:

      //! Default constructor
      inline T_Events_file_loader(void);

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

      //! @}
      //! \name Data Management
      //! @{
    
    public:

      //! Access to all the containers of events (const).
      inline const std::vector<Weighted_edge_vector>& get_all_data(void)const;

      //! Access to all the containers of events.
      inline std::vector<Weighted_edge_vector>& get_all_data(void);

      //! Number of containers of events.
      inline unsigned get_number_of_data(void)const;

      //! ith container of events corresponding to the ith input file (const).
      inline const Weighted_edge_vector& get_data(unsigned i)const;

      //! ith container of events corresponding to the ith input file.
      inline Weighted_edge_vector& get_data(unsigned i);

      //! Container of events (use only if one input file was provided) (const).
      inline const Weighted_vertex_vector& get_new_events(void)const;

      //! Container of events (use only if one input file was provided).
      inline Weighted_vertex_vector& get_new_events(void);

      //! Container of events (use only if one input file was provided) (const).
      inline const Weighted_edge_vector& get_union_events(void)const;

      //! Container of events (use only if one input file was provided).
      inline Weighted_edge_vector& get_union_events(void);

      inline std::string get_name(void)const {return "T_Events_file_loader";}

      //! Once the command line options were parsed, build the containers of events from the input files.
      inline bool load(bool verbose = false, std::ostream& out = std::cout);

      //! Print high level statistics on the loaded events.
      inline void statistics(std::ostream& out)const;

      //! @}

    };//end class T_Events_file_loader

    //Implementation

    template <class IndexType, class FT>
    T_Events_file_loader<IndexType, FT>::
    T_Events_file_loader(void)
      : Base("Weighted edges loader"),
	m_remove_before(0),
	m_remove_after(0)
    {
      Base::get_options()->add_options()
	("events-file",
	 boost::program_options::value<std::vector<std::string> >(&this->m_file_names), 
	 "Input text file of events ")
	("remove-below",
	 boost::program_options::value<FT>(&this->m_remove_before), 
	 "Remove events whose weight is smaller than the specification (cannot be 0)")
	("remove-above",
	 boost::program_options::value<FT>(&this->m_remove_after), 
	 "Remove events whose weight is larger than the specification (cannot be 0)");
    }

    template <class IndexType, class FT>
    const std::vector<typename T_Events_file_loader<IndexType, FT>::Weighted_edge_vector>&
    T_Events_file_loader<IndexType, FT>::
    get_all_data(void)const
    {
      return this->m_union_events;
    }

    template <class IndexType, class FT>
    std::vector<typename T_Events_file_loader<IndexType, FT>::Weighted_edge_vector>&
    T_Events_file_loader<IndexType, FT>::
    get_all_data(void)
    {
      return this->m_union_events;
    }

    template <class IndexType, class FT>
    unsigned
    T_Events_file_loader<IndexType, FT>::
    get_number_of_data(void)const
    {
      return this->m_union_events.size();
    }

    template <class IndexType, class FT>
    const typename T_Events_file_loader<IndexType, FT>::Weighted_edge_vector&
    T_Events_file_loader<IndexType, FT>::
    get_data(unsigned i)const
    {
      assert(i < this->get_number_of_data());
      return this->m_union_events[i];
    }

    template <class IndexType, class FT>
    typename T_Events_file_loader<IndexType, FT>::Weighted_edge_vector&
    T_Events_file_loader<IndexType, FT>::
    get_data(unsigned i)
    {
      assert(i < this->get_number_of_data());
      return this->m_union_events[i];
    }

    template <class IndexType, class FT>
    const typename T_Events_file_loader<IndexType, FT>::Weighted_vertex_vector&
    T_Events_file_loader<IndexType, FT>::
    get_new_events(void)const
    {
      assert(this->get_number_of_data() == 1);
      return this->m_new_events[0];
    }

    template <class IndexType, class FT>
    typename T_Events_file_loader<IndexType, FT>::Weighted_vertex_vector&
    T_Events_file_loader<IndexType, FT>::
    get_new_events(void)
    {
      assert(this->get_number_of_data() == 1);
      return this->m_new_events[0];
    }

    template <class IndexType, class FT>
    const typename T_Events_file_loader<IndexType, FT>::Weighted_edge_vector&
    T_Events_file_loader<IndexType, FT>::
    get_union_events(void)const
    {
      assert(this->get_number_of_data() == 1);
      return this->m_union_events[0];
    }

    template <class IndexType, class FT>
    typename T_Events_file_loader<IndexType, FT>::Weighted_edge_vector&
    T_Events_file_loader<IndexType, FT>::
    get_union_events(void)
    {
      assert(this->get_number_of_data() == 1);
      return this->m_union_events[0];
    }

    template <class IndexType, class FT>
    std::string
    T_Events_file_loader<IndexType, FT>::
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

    template <class IndexType, class FT>
    bool
    T_Events_file_loader<IndexType, FT>::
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

    template <class IndexType, class FT>
    bool
    T_Events_file_loader<IndexType, FT>::
    load(bool verbose, std::ostream& out)
    {
      this->m_union_events.clear();
      this->m_new_events.clear();
      for(unsigned i = 0; i < this->m_file_names.size(); i++)
	{
	  this->m_union_events.push_back(Weighted_edge_vector());
	  this->m_new_events.push_back(Weighted_vertex_vector());
	  std::ifstream in(this->m_file_names[i].c_str());
	  while(!in.eof())
	    {
	      IndexType id1, id2;
	      FT w;
	      try
		{
		  std::string line;
		  std::getline(in, line);
		  if(in.eof())
		    continue;
		  std::istringstream iss1(line);
		  std::istringstream iss2(line);
		  std::vector<std::string> pieces;
		  std::copy(std::istream_iterator<std::string>(iss1), std::istream_iterator<std::string>(), std::back_inserter(pieces));
		  if(pieces.size() == 2)
		    {
		      iss2 >> id1 >> w;	      
		      if(this->m_remove_before != 0 && w <= this->m_remove_before)
			continue;
		      
		      if(this->m_remove_after != 0 && w >= this->m_remove_after)
			continue;
		      
		      this->m_new_events.back().push_back(Weighted_vertex(w, id1));
		    }
		  else
		    {
		      iss2 >> id1 >> id2 >> w;
		      
		      if(this->m_remove_before != 0 && w <= this->m_remove_before)
			continue;
		      
		      if(this->m_remove_after != 0 && w >= this->m_remove_after)
			continue;
		      
		      this->m_union_events.back().push_back(Weighted_edge(w, Edge(id1, id2)));
		    }
		}
	      catch(std::exception e)
		{
		  std::cerr << "Error while parsing the file " << this->m_file_names[i] << std::endl;
		  return false;
		}
	      
	    }
  
	  in.close();
	}

      if(verbose)
	this->statistics(out);

      return true;
    }

    template <class IndexType, class FT>
    void
    T_Events_file_loader<IndexType, FT>::
    statistics(std::ostream& out)const
    {
      out << "Number of loaded data: " << this->m_union_events.size() << std::endl;
      for(unsigned i = 0; i < this->m_union_events.size(); i++)
	{
	  out << "-- Number of loaded new events: " << this->m_new_events[i].size() << std::endl;
	  out << "-- Number of loaded union events: " << this->m_union_events[i].size() << std::endl;
	}
    }

  }//end namespace Models

}//end namespace SBL


#endif
