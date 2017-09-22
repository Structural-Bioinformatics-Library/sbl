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


#ifndef _SBL_IO_GRAPH_LOADER_HPP_
#define _SBL_IO_GRAPH_LOADER_HPP_


/**
   \file SBL/IO/Graph_loader.hpp

   \brief A loader for graphs. Loads the so called weighted graph of intersections for two clusterings.

   \author Frederic Cazals, Tom Dreyfus and Romain Tetley

   <b>Namespace</b>: IO\n

   <b>Dependency level</b>: 0\n

   <b>Dependency list</b>: None\n
 
   <b>External Dependency list</b> :

*/

#ifndef _BOOST_ARCHIVE_XML_OARCHIVE_HPP_
#define _BOOST_ARCHIVE_XML_OARCHIVE_HPP_
#include <boost/archive/xml_oarchive.hpp>
#endif

#ifndef _BOOST_ARCHIVE_XML_IARCHIVE_HPP_
#define _BOOST_ARCHIVE_XML_IARCHIVE_HPP_
#include <boost/archive/xml_iarchive.hpp>
#endif
       
#ifndef _SBL_MODELS_PDB_FILE_LOADER_HPP_
#define _SBL_MODELS_PDB_FILE_LOADER_HPP_


#ifndef _SBL_MODULE_LOADER_BASE_HPP_
#include <SBL/IO/Loader_base.hpp>
#endif


#ifndef _BOOST_GRAPH_ADJACENCY_LIST_HPP_
#define _BOOST_GRAPH_ADJACENCY_LIST_HPP_
#include <boost/graph/adjacency_list.hpp>
#endif


#ifndef _BOOST_GRAPH_GRAPHVIZ_HPP_
#define _BOOST_GRAPH_GRAPHVIZ_HPP_
#include <boost/graph/graphviz.hpp>
#endif

#include <string>     
#include <fstream>     


namespace SBL
{
  namespace IO
  {

    template <class Graph>
    class T_Graph_loader;

    template <class Graph>
    class T_Graph_loader : public SBL::IO::Loader_base
    {

    public:
  
      typedef T_Graph_loader<Graph>     Self;

      typedef SBL::IO::Loader_base        Base;
  
      //! \name Attributes
      //! @{


    private:

      // The loaded clusterings will be stored here
      Graph                   m_graph;

      static std::string      s_filename;

    public:

      T_Graph_loader(void);

      T_Graph_loader(const Self& other);
  
      //! @}
      //! \name Mandatory Requirements
      //! @{
  
    public:
  
      //! \copydoc SBL::IO::Loader_base::add_options
      inline boost::program_options::options_description add_options(void)const;
  
      //! \copydoc SBL::IO::Loader_base::load
      inline bool load(unsigned verbose, std::ostream& out);

      //! \copydoc SBL::IO::Loader_base::check_options
      inline bool check_options(std::string& message)const;
  
      //! \copydoc SBL::IO::Loader_base::get_output_prefix
      inline std::string get_output_prefix(void)const;
  
      //! \copydoc SBL::IO::Loader_base::get_name
      inline std::string get_name(void)const;

      inline bool build();

      inline Graph* get_graph(){return &this->m_graph; };

      //! Print high level statistics on the loaded files.
      inline void statistics(std::ostream& out);

  
    };
    // end T_Graph_loader


    template <class Graph>
    std::string T_Graph_loader<Graph>::s_filename;

    template <class Graph>
    T_Graph_loader<Graph>::
    T_Graph_loader(void)
      : Base()
    {
    };

    template <class Graph>
    T_Graph_loader<Graph>::
    T_Graph_loader(const Self& other)
      : Base(other)
    {
    };

    template <class Graph>
    boost::program_options::options_description
    T_Graph_loader<Graph>::
    add_options(void)const
    {
      boost::program_options::options_description options("Graph loader");
      options.add_options()
        ("filename,f",
         boost::program_options::value<std::string>(&this->s_filename)->default_value(""),
         "Graph file name (dot file).")
        ;

      return options;
    };

    template <class Graph>
    std::string
    T_Graph_loader<Graph>::
    get_output_prefix(void)const
    {
      std::ostringstream prefix_oss;
      prefix_oss << "_f_" << this->s_filename;
      return prefix_oss.str();
    }

    template <class Graph>
    std::string
    T_Graph_loader<Graph>::
    get_name(void)const
    {
      return "T_Graph_loader";
    };

    template <class Graph>
    bool
    T_Graph_loader<Graph>::
    check_options(std::string& message)const
    {

      if(Self::s_filename.compare("") == 0)
        {
          message = "You must specify a file containing the graph...";
          return false;
        }
      return true;
    };

    template <class Graph>
    bool
    T_Graph_loader<Graph>::
    load(unsigned verbose, std::ostream &out)
    {
      std::string message;
      if(!this->check_options(message))
        {
          std::cerr << message << std::endl;
          return false;
        };

      bool ok = this->build();
      if(!ok)
        {
          std::cerr << "Problem while parsing input file..." << std::endl;
          return false;
        };

      if(verbose)
        this->statistics(out);
      return true;
  
    };

    template <class Graph>
    bool
    T_Graph_loader<Graph>::
    build()
    {
      Graph proxy;
      std::ifstream input_file;
      input_file.open(this->s_filename.c_str());
  
      boost::dynamic_properties dp(boost::ignore_other_properties);
  
      typename boost::property_map<Graph, boost::edge_weight_t>::type weight =
        boost::get(boost::edge_weight, proxy);
      dp.property("weight", weight);

      bool status = boost::read_graphviz(input_file, proxy, dp);

      this->m_graph = proxy;
      typename boost::graph_traits <Graph>::vertex_iterator vi, vend;
      boost::tie(vi, vend) = boost::vertices(this->m_graph);
      for(; vi != vend; vi++)
        this->m_graph[*vi].meta_index = -1;
	
      return status;
    };


    template <class Graph>
    void
    T_Graph_loader<Graph>::
    statistics(std::ostream& out)
    {
    };
    
  }//end namespace IO
}//end namespace SBL
#endif
