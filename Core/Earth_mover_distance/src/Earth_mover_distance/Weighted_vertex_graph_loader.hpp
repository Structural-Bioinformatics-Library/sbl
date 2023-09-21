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
#ifndef _WEIGHTED_VERTEX_GRAPH_LOADER_HPP_
#define _WEIGHTED_VERTEX_GRAPH_LOADER_HPP_

/** \file src/Earth_mover_distance/Weighted_vertex_graph_loader.hpp
   \brief Loader for a graph whose vertices are weighted points.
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

  namespace IO
  {

    //List of classes
    template <class PointD, class WeightType, class GraphType> class T_Weighted_vertex_graph_loader;


    /**
       \sbl_add_package_main_class{MolecularGeometryLoader, T_Weighted_vertex_graph_loader,
       Loader for one or more txt files listing weights,

       \tparam FT  Representation of a weight.
       }
    */
    template <class PointD, class WeightType, class GraphType>
    class T_Weighted_vertex_graph_loader : public SBL::IO::Loader_base
    {

      //Types

    public:
  
      typedef T_Weighted_vertex_graph_loader<PointD, WeightType, GraphType>                              Self;

      typedef SBL::IO::Loader_base                                       Base;

      typedef typename boost::graph_traits<GraphType>::vertex_descriptor Vertex;

      typedef typename boost::graph_traits<GraphType>::edge_descriptor   Edge;

      typedef typename boost::graph_traits<GraphType>::edge_iterator     Edges_iterator;

      //! \name Attributes
      //! @{

    private:
      
      static std::vector<std::string>             s_vertex_points_file_names;

      static std::vector<std::string>             s_vertex_weights_file_names;
      
      static std::vector<std::string>             s_edges_file_names;

      std::vector<GraphType>                      m_graphs;

      //! @}
      //! \name Constructors
      //! @{
    
    public:

      //! Default constructor
      inline T_Weighted_vertex_graph_loader(void);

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
	return "SBL::Modules::T_Weighted_vertex_graph_loader";
      }

      //! Access to the output prefix of this loader.
      inline std::string get_output_prefix(void) const override;

      //! @}
      //! \name Data Management
      //! @{
    
    public:

      inline boost::program_options::options_description add_options(void) override;

      inline const GraphType& get_data(unsigned i)const;

      inline GraphType& get_data(unsigned i);

      inline const GraphType& get_data(void)const;

      inline GraphType& get_data(void);

      //! Once the command line options were parsed, build the containers of weights from the input files.
      inline bool load(unsigned verbose = false, std::ostream& out = std::cout) override;

      //! Print high level statistics on the loaded weights.
      inline void statistics(std::ostream& out)const;

      //! @}

    };//end class T_Weighted_vertex_graph_loader

    //Implementation

    template <class PointD, class WeightType, class GraphType>
    std::vector<std::string> T_Weighted_vertex_graph_loader<PointD, WeightType, GraphType>::s_vertex_points_file_names;

    template <class PointD, class WeightType, class GraphType>
    std::vector<std::string> T_Weighted_vertex_graph_loader<PointD, WeightType, GraphType>::s_vertex_weights_file_names;

    template <class PointD, class WeightType, class GraphType>
    std::vector<std::string>T_Weighted_vertex_graph_loader<PointD, WeightType, GraphType>::s_edges_file_names;

    template <class PointD, class WeightType, class GraphType>
    T_Weighted_vertex_graph_loader<PointD, WeightType, GraphType>::
    T_Weighted_vertex_graph_loader(void)
      : Base()
    {
    }

    template <class PointD, class WeightType, class GraphType>
    boost::program_options::options_description
    T_Weighted_vertex_graph_loader<PointD, WeightType, GraphType>::
    add_options(void)
    {
      boost::program_options::options_description options("Graph loader");
      options.add_options()
	("vertex-points-file",
	 boost::program_options::value<std::vector<std::string> >(&Self::s_vertex_points_file_names), "Points associated to the vertices")
	("vertex-weights-file",
	 boost::program_options::value<std::vector<std::string> >(&Self::s_vertex_weights_file_names), "Weights over the vertices")
	("edges-file",
	 boost::program_options::value<std::vector<std::string> >(&Self::s_edges_file_names), "List of pairs of vertices");
      return options;
    }

    template <class PointD, class WeightType, class GraphType>
    const GraphType&
    T_Weighted_vertex_graph_loader<PointD, WeightType, GraphType>::
    get_data(unsigned i)const
    {
      assert(i < this->m_graphs.size());
      return this->m_graphs[i];
    }

    template <class PointD, class WeightType, class GraphType>
    GraphType&
    T_Weighted_vertex_graph_loader<PointD, WeightType, GraphType>::
    get_data(unsigned i)
    {
      assert(i < this->m_graphs.size());
      return this->m_graphs[i];
    }

    template <class PointD, class WeightType, class GraphType>
    const GraphType&
    T_Weighted_vertex_graph_loader<PointD, WeightType, GraphType>::
    get_data(void)const
    {
      assert(this->m_graphs.size() == 1);
      return this->m_graphs.front();
    }

    template <class PointD, class WeightType, class GraphType>
    GraphType&
    T_Weighted_vertex_graph_loader<PointD, WeightType, GraphType>::
    get_data(void)
    {
      assert(this->m_graphs.size() == 1);
      return this->m_graphs.front();
    }

    template <class PointD, class WeightType, class GraphType>
    std::string
    T_Weighted_vertex_graph_loader<PointD, WeightType, GraphType>::
    get_output_prefix(void)const
    {
      std::ostringstream prefix_oss;
      for(unsigned index = 0; index < Self::s_vertex_points_file_names.size(); index++)
	{
	  std::size_t i = Self::s_vertex_points_file_names[index].find_last_of('/');
	  if(i == std::string::npos) i = 0;
	  else i+=1;
	  std::size_t j = Self::s_vertex_points_file_names[index].find_last_of('.');
	  if(j == std::string::npos)  j = Self::s_vertex_points_file_names[index].size();
	  std::string sub_file_name = Self::s_vertex_points_file_names[index].substr(i, j - i);
	  prefix_oss << "_vertex_points_" << sub_file_name << "_";
	  
	  i = Self::s_vertex_weights_file_names[index].find_last_of('/');
	  if(i == std::string::npos) i = 0;
	  else i+=1;
	  j = Self::s_vertex_weights_file_names[index].find_last_of('.');
	  if(j == std::string::npos)  j = Self::s_vertex_weights_file_names[index].size();
	  sub_file_name = Self::s_vertex_weights_file_names[index].substr(i, j - i);
	  prefix_oss << "_vertex_weights_" << sub_file_name << "_";

	  
	  i = Self::s_edges_file_names[index].find_last_of('/');
	  if(i == std::string::npos) i = 0;
	  else i+=1;
	  j = Self::s_edges_file_names[index].find_last_of('.');
	  if(j == std::string::npos)  j = Self::s_edges_file_names[index].size();
	  sub_file_name = Self::s_edges_file_names[index].substr(i, j - i);
	  prefix_oss << "_edges_" << sub_file_name << "_";
	  
	}

      return prefix_oss.str();
    }

    template <class PointD, class WeightType, class GraphType>
    bool
    T_Weighted_vertex_graph_loader<PointD, WeightType, GraphType>::
    check_options(std::string& message)const
    {
      std::ostringstream oss;
      oss << "Error: ";

      if(Self::s_vertex_points_file_names.size() != Self::s_vertex_weights_file_names.size() ||
	 Self::s_vertex_points_file_names.size() != Self::s_edges_file_names.size())
	{
	  oss << "Number of points files (" << Self::s_vertex_points_file_names.size() << ") , weights files (" << Self::s_vertex_weights_file_names.size() << ") and edges files (" << Self::s_edges_file_names.size() << ") does not match";
	  message = oss.str();
	  return false;
	}
      
      for(unsigned i = 0; i < Self::s_vertex_points_file_names.size(); i++)
	{
	  std::ifstream in(Self::s_vertex_points_file_names[i].c_str());
	  if(!in.is_open())
	    {
	      oss << "Cannot open " << Self::s_vertex_points_file_names[i] << " .";
	      message = oss.str();
	      return false;
	    }
	  in.close();
	}
      
      return true;
    }

    template <class PointD, class WeightType, class GraphType>
    bool
    T_Weighted_vertex_graph_loader<PointD, WeightType, GraphType>::
    load(unsigned verbose, std::ostream& out)
    {
      this->m_graphs.clear();

      for(unsigned i = 0; i < Self::s_vertex_points_file_names.size(); i++)
	{
	  this->m_graphs.push_back(GraphType());
	  std::ifstream win(Self::s_vertex_weights_file_names[i].c_str());
	  std::ifstream pin(Self::s_vertex_points_file_names[i].c_str());

	  while(!win.eof())
	    {
	      std::pair<PointD, WeightType> wp;
	      pin >> wp.first;
	      win >> wp.second;
	      if(win.eof())
		continue;
	      
	      boost::add_vertex(wp, this->m_graphs[i]);
	    }
	  win.close();
	  pin.close();


	  std::ifstream in(Self::s_edges_file_names[i].c_str());
	  while(!in.eof())
	    {
	      Vertex u, v;
	      in >> u >> v;
	      if(in.eof())
		continue;
	      if(u == v)
		continue;

	      boost::add_edge(u, v, this->m_graphs[i]);
	    }
	  in.close();  
	}
      
      if(verbose)
	this->statistics(out);

      return true;
    }

    template <class PointD, class WeightType, class GraphType>
    void
    T_Weighted_vertex_graph_loader<PointD, WeightType, GraphType>::
    statistics(std::ostream& out)const
    {
      out << "Number of loaded data: " << this->m_graphs.size() << std::endl;
      for(unsigned i = 0; i < this->m_graphs.size(); i++)
	out << "-- Number of loaded vertices / edges: " << boost::num_vertices(this->m_graphs[i]) << " / " << boost::num_edges(this->m_graphs[i]) << std::endl;
    }

  }//end namespace IO

}//end namespace SBL


#endif
