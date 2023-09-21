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
#ifndef _SBL_MODELS_GRAPH_LOADER_HPP_
#define _SBL_MODELS_GRAPH_LOADER_HPP_

/** \file src/Morse_theory_based_analyzer/Graph_loader.hpp
   \brief Loader for one or more txt files listing weights.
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
    template <class GraphType, class FT> class T_Graph_loader;


    /**
       \sbl_add_package_main_class{MolecularGeometryLoader, T_Graph_loader,
       Loader for one or more txt files listing weights,
       \tparam FT  Representation of a weight.
       }
    */
    template <class GraphType, class FT>
    class T_Graph_loader : public SBL::IO::Loader_base
    {

      //Types

    public:
  
      typedef T_Graph_loader<GraphType, FT>                              Self;

      typedef SBL::IO::Loader_base                                  Base;

      typedef typename boost::graph_traits<GraphType>::vertex_descriptor Vertex;

      typedef typename boost::graph_traits<GraphType>::edge_descriptor   Edge;

      typedef typename boost::graph_traits<GraphType>::edge_iterator     Edges_iterator;

      //! \name Attributes
      //! @{

    public:

      static std::string                          s_vertex_weights_file_name;

      static std::string                          s_edges_file_name;

      static std::string                          s_edge_weights_file_name;

      GraphType                                   m_graph;

      //! @}
      //! \name Constructors
      //! @{
    
    public:

      //! Default constructor
      inline T_Graph_loader(void);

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
      inline std::string get_name(void) const override
      {
	return "SBL::Modules::T_Graph_loader";
      }

      //! Access to the output prefix of this loader.
      inline std::string get_output_prefix(void) const override;

      //! @}
      //! \name Data Management
      //! @{
    
    public:

      inline boost::program_options::options_description add_options(void) override;

      //! Container of weights (use only if one input file was provided) (const).
      inline const GraphType& get_graph(void)const;

      //! Container of weights (use only if one input file was provided).
      inline GraphType& get_graph(void);

      //! Once the command line options were parsed, build the containers of weights from the input files.
      inline bool load(unsigned verbose = false, std::ostream& out = std::cout) override;

      //! Print high level statistics on the loaded weights.
      inline void statistics(std::ostream& out) const;

      //! @}

    };//end class T_Graph_loader

    //Implementation

    template <class GraphType, class FT>
    std::string T_Graph_loader<GraphType, FT>::s_vertex_weights_file_name = "";

    template <class GraphType, class FT>
    std::string T_Graph_loader<GraphType, FT>::s_edges_file_name = "";

    template <class GraphType, class FT>
    std::string T_Graph_loader<GraphType, FT>::s_edge_weights_file_name = "";

    template <class GraphType, class FT>
    T_Graph_loader<GraphType, FT>::
    T_Graph_loader(void)
      : Base()
    {
    }

    template <class GraphType, class FT>
    boost::program_options::options_description
    T_Graph_loader<GraphType, FT>::
    add_options(void)
    {
      boost::program_options::options_description options("Graph loader");
      options.add_options()
	("vertex-weights-file",
	 boost::program_options::value<std::string>(&Self::s_vertex_weights_file_name), "Weights over the vertices")
	("edges-file",
	 boost::program_options::value<std::string>(&Self::s_edges_file_name), "List of pairs of vertices")
	("edge-weights-file",
	 boost::program_options::value<std::string>(&Self::s_edge_weights_file_name), "Weights over the edges");
      return options;
    }

    template <class GraphType, class FT>
    const GraphType&
    T_Graph_loader<GraphType, FT>::
    get_graph(void)const
    {
      return this->m_graph;
    }

    template <class GraphType, class FT>
    GraphType&
    T_Graph_loader<GraphType, FT>::
    get_graph(void)
    {
      return this->m_graph;
    }

    template <class GraphType, class FT>
    std::string
    T_Graph_loader<GraphType, FT>::
    get_output_prefix(void)const
    {
      std::ostringstream prefix_oss;
      if(Self::s_vertex_weights_file_name.compare("") != 0)
	{
	  std::size_t i = Self::s_vertex_weights_file_name.find_last_of('/');
	  if(i == std::string::npos) i = 0;
	  else i+=1;
	  std::size_t j = Self::s_vertex_weights_file_name.find_last_of('.');
	  if(j == std::string::npos)  j = Self::s_vertex_weights_file_name.size();
	  std::string sub_file_name = Self::s_vertex_weights_file_name.substr(i, j - i);
	  prefix_oss << "_vertex_weights_" << sub_file_name << "_";
	}
      if(Self::s_edge_weights_file_name.compare("") != 0)
	{
	  std::size_t i = Self::s_edge_weights_file_name.find_last_of('/');
	  if(i == std::string::npos) i = 0;
	  else i+=1;
	  std::size_t j = Self::s_edge_weights_file_name.find_last_of('.');
	  if(j == std::string::npos)  j = Self::s_edge_weights_file_name.size();
	  std::string sub_file_name = Self::s_edge_weights_file_name.substr(i, j - i);
	  prefix_oss << "_edge_weights_" << sub_file_name << "_";
	}
      std::size_t i = Self::s_edges_file_name.find_last_of('/');
      if(i == std::string::npos) i = 0;
      else i+=1;
      std::size_t j = Self::s_edges_file_name.find_last_of('.');
      if(j == std::string::npos)  j = Self::s_edges_file_name.size();
      std::string sub_file_name = Self::s_edges_file_name.substr(i, j - i);
      prefix_oss << "_edges_" << sub_file_name << "_";
  

      return prefix_oss.str();
    }

    template <class GraphType, class FT>
    bool
    T_Graph_loader<GraphType, FT>::
    check_options(std::string& message)const
    {
      std::ostringstream oss;
      oss << "Error: ";

      if(Self::s_edges_file_name.compare("") == 0)
	{
	  oss << "You have to provide a file for the edges.";
	  message = oss.str();
	  return false;
	}
      
      if(Self::s_vertex_weights_file_name.compare("") != 0)
	{
	  std::ifstream in(Self::s_vertex_weights_file_name.c_str());
	  if(!in.is_open())
	    {
	      oss << "Cannot open " << Self::s_vertex_weights_file_name << " .";
	      message = oss.str();
	      return false;
	    }
	  in.close();
	}
      
      if(Self::s_edge_weights_file_name.compare("") != 0)
	{
	  std::ifstream in(Self::s_edge_weights_file_name.c_str());
	  if(!in.is_open())
	    {
	      oss << "Cannot open " << Self::s_edge_weights_file_name << " .";
	      message = oss.str();
	      return false;
	    }
	  in.close();
	}
      
      std::ifstream in(Self::s_edges_file_name.c_str());
      if(!in.is_open())
	{
	  oss << "Cannot open " << Self::s_edges_file_name << " .";
	  message = oss.str();
	  return false;
	}
      in.close();

      return true;
    }

    template <class GraphType, class FT>
    bool
    T_Graph_loader<GraphType, FT>::
    load(unsigned verbose, std::ostream& out)
    {
      this->m_graph.clear();

      if(Self::s_vertex_weights_file_name.compare("") != 0)
	{
	  std::ifstream in(Self::s_vertex_weights_file_name.c_str());
	  while(!in.eof())
	    {
	      FT w;
	      in >> w;
	      if(in.eof())
		continue;
	      boost::add_vertex(w, this->m_graph);
	    }
	  in.close();
	}
      
      std::ifstream in(Self::s_edges_file_name.c_str());
      while(!in.eof())
	{
	  Vertex u, v;
	  in >> u >> v;
	  if(in.eof())
	    continue;
	  if(u == v)
	    continue;
	  while(boost::num_vertices(this->m_graph) <= std::max(u, v))
	    boost::add_vertex(this->m_graph);
	  
	  boost::add_edge(u, v, this->m_graph);
	}
      in.close();

      if(Self::s_edge_weights_file_name.compare("") != 0)
	{
	  std::ifstream in(this->s_edge_weights_file_name.c_str());
	  Edges_iterator it = boost::edges(this->m_graph).first;
	  while(!in.eof() && it != boost::edges(this->m_graph).second)
	    {
	      FT w;
	      in >> w;
	      if(in.eof())
		continue;
	      boost::put(boost::edge_weight, this->m_graph, *it, w);
	      it++;
	    }
	  in.close();
	}

      if(verbose)
	this->statistics(out);

      return true;
    }

    template <class GraphType, class FT>
    void
    T_Graph_loader<GraphType, FT>::
    statistics(std::ostream& out)const
    {
      out << "Number of loaded vertices / edges: " << boost::num_vertices(this->m_graph) << " / " << boost::num_edges(this->m_graph) << std::endl;
    }

  }//end namespace Models

}//end namespace SBL


#endif
