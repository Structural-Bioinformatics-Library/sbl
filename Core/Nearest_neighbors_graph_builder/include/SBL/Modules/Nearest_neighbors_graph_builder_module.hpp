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
// Author(s)     : Frédéric Cazals
//                 Tom Dreyfus
// Contact       : sbl-contact@inria.fr
//                
//                
#ifndef _SBL_MODULES_NEAREST_NEIGHBORS_GRAPH_BUILDER_MODULE_HPP_
#define _SBL_MODULES_NEAREST_NEIGHBORS_GRAPH_BUILDER_MODULE_HPP_

/**
   \file Nearest_neighbors_graph_builder_module.hpp

   \brief Generic manager for reading arguments of the program and running the calculations.

   \author Tom Dreyfus
 */

#ifndef _SBL_MODULES_MODULE_BASE_HPP_
#include <SBL/Modules/Module_base.hpp>
#endif

#ifndef _SBL_GT_NEAREST_NEIGHBORS_GRAPH_BUILDER_HPP_
#include <SBL/GT/Nearest_neighbors_graph_builder.hpp>
#endif

#ifndef _BOOST_ARCHIVE_XML_IARCHIVE_HPP_
#define _BOOST_ARCHIVE_XML_IARCHIVE_HPP_
#include <boost/archive/xml_iarchive.hpp>
#endif

#ifndef _BOOST_ARCHIVE_XML_OARCHIVE_HPP_
#define _BOOST_ARCHIVE_XML_OARCHIVE_HPP_
#include <boost/archive/xml_oarchive.hpp>
#endif

#ifndef _BOOST_SERIALIZATION_LIST_HPP_
#define _BOOST_SERIALIZATION_LIST_HPP_
#include <boost/serialization/list.hpp>
#endif

#ifndef _BOOST_GRAPH_ADJ_LIST_SERIALIZE_HPP_
#define _BOOST_GRAPH_ADJ_LIST_SERIALIZE_HPP_
#include <boost/graph/adj_list_serialize.hpp>
#endif

#ifndef _BOOST_GRAPH_CONNECTED_COMPONENTS_HPP_
#define _BOOST_GRAPH_CONNECTED_COMPONENTS_HPP_
#include <boost/graph/connected_components.hpp>
#endif

#ifndef _BOOST_PROGRESS_HPP_
#define _BOOST_PROGRESS_HPP_
#include <boost/timer/progress_display.hpp>
#endif

#ifndef _BOOST_FILESYSTEM_HPP_
#define _BOOST_FILESYSTEM_HPP_
#include <boost/filesystem.hpp>
#endif

#ifndef _STL_IOSTREAM_
#define _STL_IOSTREAM_
#include <iostream>
#endif

#ifndef _STL_FSTREAM_
#define _STL_FSTREAM_
#include <fstream>
#endif

//TODO: simplify the way to use the NN query engine

//TODO: the nn query engine should be initializible

namespace SBL
{

  namespace Modules
  {


    //List of classes
    template <class ModuleTraits> class T_Nearest_neighbors_graph_builder_module;


    /**
       \sbl_add_package_main_class{Nearest_neighbors_graph_builder, T_Nearest_neighbors_graph_builder_module,
       Generic manager for reading arguments of the program and run the calculations,

       \tparam ModuleTraits Model of a traits class
       defining the types used in the manager (see
       T_Conformational_clustering_traits).

       \tparam ModuleInput should define points_begin and points_end
       }
    */
    template <class ModuleTraits>
    class T_Nearest_neighbors_graph_builder_module : public SBL::Modules::Module_base
    {

      //Types

    public:

      typedef T_Nearest_neighbors_graph_builder_module<ModuleTraits>  Self;

      typedef SBL::Modules::Module_base                         Base;

      typedef typename ModuleTraits::Nearest_neighbors_graph          Nearest_neighbors_graph;

      typedef typename ModuleTraits::Nearest_neighbors_distance       Nearest_neighbors_distance;

      typedef typename Nearest_neighbors_distance::Point        Point;

      typedef typename ModuleTraits::FT           FT;

      typedef typename std::vector<Point>                       Points_vector;

      class Distance;

      typedef typename ModuleTraits::template Nearest_neighbors_query<Distance> Nearest_neighbors_query;

    private:

      typedef typename SBL::GT::Nearest_neighbors_graph_builder_with_edge_weight NNG_builder;

      //! \name Attributes
      //! @{

    private:

      //! Nearest neighbors graph.
      Nearest_neighbors_graph        m_graph;

      //! Nearest neighbors graph builder.
      NNG_builder                    m_builder;
  
      Distance                       m_distance;

      Nearest_neighbors_query        m_nn_query;

      bool                           m_is_full_nn_query;

      //! Number of nearest neighbors to search for building the neaerst neighbors graph.
      static unsigned                s_number_of_neighbors;

      static FT                      s_range_of_neighbors;

      static bool                    s_is_nng_sym;
      
      static unsigned                s_is_connected;

      static std::string             s_graph_file_name;

      //Input

      Points_vector*                 m_points;

      //! @}
      //! \name Constructors / Destructors
      //! @{
    
    public:

      inline T_Nearest_neighbors_graph_builder_module(void);

      inline T_Nearest_neighbors_graph_builder_module(const Self& other);

      inline ~T_Nearest_neighbors_graph_builder_module(void);

      //! @}
      //! \name Requirements
      //! @{
    
    public:

      //! \copydoc SBL::Modules::Module_base::get_name
      inline std::string get_name(void) const override;

      //! \copydoc SBL::Modules::Module_base::add_options(void)
      inline boost::program_options::options_description add_options(void) override;

      //! \copydoc SBL::Modules::Module_base::check_options
      inline bool check_options(std::string& message) const override;

      //! \copydoc SBL::Modules::Module_base::is_runnable
      inline bool is_runnable(void) const override;

      //! \copydoc SBL::Modules::Module_base::run
      inline void run(unsigned verbose, std::ostream& out) override;

      //! \copydoc SBL::Modules::Module_base::get_output_prefix
      inline std::string get_output_prefix(void) const override;

      //! \copydoc SBL::Modules::Module_base::statistics
      inline void statistics(std::ostream& out) override;

      //! \copydoc SBL::Modules::Module_base::report
      inline void report(const std::string& prefix) override;

      inline void reset(void);

      //! @}
      //! \name Parameters
      //! @{
    
    public:

      //! @}
      //! \name Access
      //! @{
    
    public:

      inline Points_vector*& get_points(void);

      inline Nearest_neighbors_graph& get_nearest_neighbors_graph(void);

      inline const Nearest_neighbors_graph& get_nearest_neighbors_graph(void)const;

      inline Nearest_neighbors_query& get_nearest_neighbors_query(void);

      inline const Nearest_neighbors_query& get_nearest_neighbors_query(void)const;
    
    private:

      inline void load_nng(void);

      template <class InputIterator>
      inline void build_nn_query(InputIterator begin, InputIterator end, unsigned verbose, std::ostream& out);

      template <class InputIterator>
      inline void build_nng(InputIterator begin, InputIterator end, unsigned verbose, std::ostream& out);
    
    public:

      inline bool is_nng_connected(void)const;

      //! @}

    };

    //Implementation

    template <class ModuleTraits>
    unsigned T_Nearest_neighbors_graph_builder_module<ModuleTraits>::s_number_of_neighbors = 0;

    template <class ModuleTraits>
    typename  T_Nearest_neighbors_graph_builder_module<ModuleTraits>::FT
    T_Nearest_neighbors_graph_builder_module<ModuleTraits>::s_range_of_neighbors = 0;

    template <class ModuleTraits>
    bool T_Nearest_neighbors_graph_builder_module<ModuleTraits>::s_is_nng_sym = false;

    template <class ModuleTraits>
    unsigned T_Nearest_neighbors_graph_builder_module<ModuleTraits>::s_is_connected = 0;

    template <class ModuleTraits>
    std::string T_Nearest_neighbors_graph_builder_module<ModuleTraits>::s_graph_file_name = "";

    template <class ModuleTraits>
    class T_Nearest_neighbors_graph_builder_module<ModuleTraits>::
      Distance : public Nearest_neighbors_distance
    {

    public:

      typedef typename boost::graph_traits<Nearest_neighbors_graph>::vertex_descriptor Point;

      typedef typename ModuleTraits::FT                                   FT;

    private:

      Nearest_neighbors_graph* m_graph;

    public:

      inline Distance(Nearest_neighbors_graph* graph = NULL)
	: Nearest_neighbors_distance(),
	  m_graph(graph)
      {
	assert(this->m_graph != NULL);
      }
      
      FT operator()(const Point& u, const Point& v)
      {
	assert(this->m_graph != NULL);
	return Nearest_neighbors_distance::operator()((*this->m_graph)[u], (*this->m_graph)[v]);
      }

    };//end class Distance

    template <class ModuleTraits>
    T_Nearest_neighbors_graph_builder_module<ModuleTraits>::
    T_Nearest_neighbors_graph_builder_module(void)
      : Base(),
	m_graph(),
	m_builder(),
	m_distance(&this->m_graph),
	m_nn_query(this->m_distance),
	m_is_full_nn_query(false),
	m_points(NULL)
    {
    }

    template <class ModuleTraits>
    T_Nearest_neighbors_graph_builder_module<ModuleTraits>::
    T_Nearest_neighbors_graph_builder_module(const Self& other)
      : Base(),
	m_graph(),
	m_builder(),
	m_distance(&this->m_graph),
	m_nn_query(this->m_distance),
	m_is_full_nn_query(false),
	m_points(NULL)
    {
    }

    template <class ModuleTraits>
    T_Nearest_neighbors_graph_builder_module<ModuleTraits>::
    ~T_Nearest_neighbors_graph_builder_module()
    {
      this->m_nn_query.clear();
      this->m_points = NULL;
      this->m_graph.clear();
    }

    template <class ModuleTraits>
    boost::program_options::options_description
    T_Nearest_neighbors_graph_builder_module<ModuleTraits>::
    add_options(void)
    {
      boost::program_options::options_description options("Nearest Neighbors Graph");
      options.add_options()
	("num-neighbors", boost::program_options::value<unsigned>(&Self::s_number_of_neighbors),"Target number of neighbors for each vertex.")
	("distance-range", boost::program_options::value<FT>(&Self::s_range_of_neighbors),"Distance range specification.")
	("nng-sym", boost::program_options::value<bool>(&Self::s_is_nng_sym)->default_value(false)->implicit_value(true),"Connects two vertices iff they are nearest neighbors of each other.")
	("nng-connected", boost::program_options::value<unsigned>(&Self::s_is_connected),"Attempt connecting the NNG by iteratively increasing the number of neighbors; halt if NNG is connected, or if the prescribed num of neighbors is reached.")
	("nng-file", boost::program_options::value<std::string>(&Self::s_graph_file_name),"Skip calculations by loading the NNG from a file.");
      return options;
    }
    template <class ModuleTraits>
    bool T_Nearest_neighbors_graph_builder_module<ModuleTraits>::
    check_options(std::string& message)const
    {
      if(Self::s_number_of_neighbors > 0 && Self::s_range_of_neighbors > 0)
	{
	  message = "Error: select only one method: by number or by range";
	  return false;
	}
      if(Self::s_range_of_neighbors < 0)
	{
	  message = "Error: range should be a positive value";
	  return false;
	}
      // if((Self::s_number_of_neighbors > 0 || Self::s_range_of_neighbors > 0) == 
      // 	 (Self::s_graph_file_name.compare("") != 0))
      // 	{
      // 	  message = "Error: load a graph XOR build it";
      // 	  return false;
      // 	}
      if(Self::s_graph_file_name.compare("") != 0)
	{
	  std::ifstream in(Self::s_graph_file_name.c_str());
	  if(!in.is_open())
	    {
	      message = "Error: cannot open graph file: " + Self::s_graph_file_name;
	      return false;
	    }
	  in.close();
	}

      return true;
    }

    template <class ModuleTraits>
    std::string T_Nearest_neighbors_graph_builder_module<ModuleTraits>::
    get_name(void)const
    {
      return "Nearest_neighbors_graph_builder";
    }

    template <class ModuleTraits>
    std::string T_Nearest_neighbors_graph_builder_module<ModuleTraits>::
    get_output_prefix(void)const
    {
      std::string prefix;

      if(Self::s_number_of_neighbors > 0)
	{
	  std::ostringstream nb_oss;
	  nb_oss << Self::s_number_of_neighbors;
	  prefix += "_number_neighbors_" + nb_oss.str() + "_";
	}
      if(Self::s_range_of_neighbors > 0)
	{
	  std::ostringstream nb_oss;
	  nb_oss << Self::s_range_of_neighbors;
	  prefix += "_range_neighbors_" + nb_oss.str() + "_";
	}
      if(Self::s_graph_file_name.compare("") != 0)
	{
	  boost::filesystem::path path(Self::s_graph_file_name);
	  std::ostringstream file_oss;
	  file_oss << "_nng_file_"  << path.stem().string() << "_";
	  prefix += file_oss.str();
	}

      if(Self::s_is_connected > 0)
	{
	  std::ostringstream nb_oss;
	  nb_oss << Self::s_is_connected;
	  prefix += "_nng_connected_" + nb_oss.str() + "_";
	}

      if(Self::s_is_nng_sym)
	{
	  prefix += "_nng_sym_";
	}

      return prefix;
    }

    template <class ModuleTraits>
    bool 
    T_Nearest_neighbors_graph_builder_module<ModuleTraits>::
    is_runnable(void)const
    {
      return true;
    }

    template <class ModuleTraits>
    void T_Nearest_neighbors_graph_builder_module<ModuleTraits>::
    run(unsigned verbose, std::ostream& out)
    {
      if(Self::s_number_of_neighbors <= 0 && Self::s_range_of_neighbors <= 0  && Self::s_graph_file_name.compare("") == 0)
	return;

      this->m_builder.compute_sym = Self::s_is_nng_sym;
      this->m_graph.clear();
      this->m_nn_query.clear();
      this->m_is_full_nn_query = false;

      if(Self::s_graph_file_name.compare("") != 0)
	this->load_nng();
      else
	{
	  this->build_nng(this->get_points()->begin(), this->get_points()->end(), verbose, out);
	}

      if(Self::s_is_connected > 0)
	{	  
	  unsigned start = Self::s_number_of_neighbors;
	  if(start == 0)
	    {
	      for(typename boost::graph_traits<Nearest_neighbors_graph>::vertex_iterator 
		    it = boost::vertices(this->m_graph).first; it != boost::vertices(this->m_graph).second; it++)
		if(start == 0 || boost::out_degree(*it, this->m_graph) < start)
		  start = boost::out_degree(*it, this->m_graph);
	    }

	  this->m_nn_query.set_query_type(Nearest_neighbors_query::ANN_BY_K);
	  unsigned i = start + 1;
	  while(!this->is_nng_connected() && i <= Self::s_is_connected)
	    {
	      this->build_nn_query(boost::vertices(this->m_graph).first,
				   boost::vertices(this->m_graph).second,
				   verbose, out);

	      this->m_nn_query.set_number_of_neighbors(i);
	      
	      if(verbose)
		{
		  out << "Connecting with number of neighbors = " << i << " ..." << std::endl; 
		  boost::timer::progress_display show_progress(boost::num_vertices(this->m_graph), out);
		  for(typename boost::graph_traits<Nearest_neighbors_graph>::vertex_iterator 
			it = boost::vertices(this->m_graph).first; it != boost::vertices(this->m_graph).second; it++)
		    {
		      this->m_builder(*it, this->m_nn_query, this->m_graph);
		      ++show_progress;
		    }
		}
	      else
		{
		  for(typename boost::graph_traits<Nearest_neighbors_graph>::vertex_iterator 
			it = boost::vertices(this->m_graph).first; it != boost::vertices(this->m_graph).second; it++)
		    this->m_builder(*it, this->m_nn_query, this->m_graph);
		}

	      i++;
	    }//end while

	  if(verbose)
	    {
	      if(i <= Self::s_is_connected)
		out << "Connected !!" << std::endl; 
	      else
		out << "Connexion failed !!" << std::endl; 
	    }
	      
	  if(i > Self::s_is_connected)
	    exit(EXIT_FAILURE);
	  
	}
    }

    template <class ModuleTraits>
    void
    T_Nearest_neighbors_graph_builder_module<ModuleTraits>::
    reset(void)
    {
      this->get_points() = NULL;
      Self::s_graph_file_name = "";
    }

    template <class ModuleTraits>
    void T_Nearest_neighbors_graph_builder_module<ModuleTraits>::
    statistics(std::ostream& out)
    {
      if(Self::s_number_of_neighbors <= 0 && Self::s_range_of_neighbors <= 0  && Self::s_graph_file_name.compare("") == 0)
	return;

      out << "Nearest Neighbors Graph statistics..." << std::endl;
      out << "#vertices, #edges: " << boost::num_vertices(this->m_graph) << " " << boost::num_edges(this->m_graph) << std::endl;

      std::vector<FT> distances;
      for(typename boost::graph_traits<Nearest_neighbors_graph>::edge_iterator 
	    it = boost::edges(this->m_graph).first; it != boost::edges(this->m_graph).second; it++)
	distances.push_back(boost::get(boost::edge_weight, this->m_graph, *it));
      std::sort(distances.begin(), distances.end());

      out << "distances (min / median / max): " 
	  << distances.front() << " " 
	  << distances[distances.size()/2] << " " 
	  << distances.back() << std::endl;

      std::vector<unsigned> degrees;
      for(typename boost::graph_traits<Nearest_neighbors_graph>::vertex_iterator 
	    it = boost::vertices(this->m_graph).first; it != boost::vertices(this->m_graph).second; it++)
	degrees.push_back(boost::degree(*it, this->m_graph));
      std::sort(degrees.begin(), degrees.end());

      out << "vertices degree (min / median / max): " 
	  << degrees.front() << " " 
	  << degrees[degrees.size()/2] << " " 
	  << degrees.back() << std::endl;

    }

    template <class ModuleTraits>
    void T_Nearest_neighbors_graph_builder_module<ModuleTraits>::
    report(const std::string& prefix)
    {
      if(Self::s_is_connected == 0 && Self::s_graph_file_name.compare("") != 0)
	return;
      if(Self::s_number_of_neighbors <= 0 && Self::s_range_of_neighbors <= 0  && Self::s_graph_file_name.compare("") == 0)
	return;
      std::string file_name = prefix + "_nng.xml";
      std::ofstream out(file_name.c_str());
      boost::archive::xml_oarchive* archive = new boost::archive::xml_oarchive(out);
      *archive << boost::serialization::make_nvp("nng", this->m_graph);
      delete archive;
      out.close();

    }    

    template <class ModuleTraits>
    typename T_Nearest_neighbors_graph_builder_module<ModuleTraits>::Points_vector*&
    T_Nearest_neighbors_graph_builder_module<ModuleTraits>::
    get_points(void)
    {
      return this->m_points;
    }

    template <class ModuleTraits>
    typename T_Nearest_neighbors_graph_builder_module<ModuleTraits>::Nearest_neighbors_graph&
    T_Nearest_neighbors_graph_builder_module<ModuleTraits>::
    get_nearest_neighbors_graph(void)
    {
      return this->m_graph;
    }

    template <class ModuleTraits>
    const typename T_Nearest_neighbors_graph_builder_module<ModuleTraits>::Nearest_neighbors_graph&
    T_Nearest_neighbors_graph_builder_module<ModuleTraits>::
    get_nearest_neighbors_graph(void)const
    {
      return this->m_graph;
    }

    template <class ModuleTraits>
    typename T_Nearest_neighbors_graph_builder_module<ModuleTraits>::Nearest_neighbors_query&
    T_Nearest_neighbors_graph_builder_module<ModuleTraits>::
    get_nearest_neighbors_query(void)
    {
      return this->m_nn_query;
    }

    template <class ModuleTraits>
    const typename T_Nearest_neighbors_graph_builder_module<ModuleTraits>::Nearest_neighbors_query&
    T_Nearest_neighbors_graph_builder_module<ModuleTraits>::
    get_nearest_neighbors_query(void)const
    {
      return this->m_nn_query;
    }

    template <class ModuleTraits>
    void T_Nearest_neighbors_graph_builder_module<ModuleTraits>::
    load_nng(void)
    {
      std::ifstream in(Self::s_graph_file_name.c_str());
      boost::archive::xml_iarchive* archive = new boost::archive::xml_iarchive(in);
      *archive >> boost::serialization::make_nvp("nng", this->m_graph);
      delete archive;
      in.close();
    }

    template <class ModuleTraits>
    template <class InputIterator>
    void T_Nearest_neighbors_graph_builder_module<ModuleTraits>::
    build_nn_query(InputIterator begin, InputIterator end, unsigned verbose, std::ostream& out)
    {
      if(this->m_is_full_nn_query)
	return;
      else
	this->m_is_full_nn_query = true;

      if(verbose)
	{
	  out << "Constructing the NN Query engine..."<< std::endl;
	  boost::timer::progress_display show_progress(boost::num_vertices(this->m_graph), out);
	  for(InputIterator it = begin; it != end; it++)
	    {
	      this->m_nn_query.insert(*it);
	      ++show_progress;
	    }
	}
      else
	this->m_nn_query.insert(begin, end);
    }

    template <class ModuleTraits>
    template <class InputIterator>
    void T_Nearest_neighbors_graph_builder_module<ModuleTraits>::
    build_nng(InputIterator begin, InputIterator end, unsigned verbose, std::ostream& out)
    {
      if(verbose)
	out << "Constructing the vertices..."<< std::endl;
      this->m_builder(begin, end, this->m_graph);

      if(Self::s_number_of_neighbors > 0)
	{
	  this->m_nn_query.set_query_type(Nearest_neighbors_query::ANN_BY_K);
	  this->m_nn_query.set_number_of_neighbors(Self::s_number_of_neighbors);
	}
      else
	{
	  this->m_nn_query.set_query_type(Nearest_neighbors_query::ANN_BY_RANGE);
	  this->m_nn_query.set_range(Self::s_range_of_neighbors);
	}

      this->build_nn_query(boost::vertices(this->m_graph).first,
			   boost::vertices(this->m_graph).second,
			   verbose, out);
      if(verbose)
	{
	  out << "Constructing the edges..."<< std::endl; 
	  boost::timer::progress_display show_progress(boost::num_vertices(this->m_graph), out);
	  for(typename boost::graph_traits<Nearest_neighbors_graph>::vertex_iterator 
		it = boost::vertices(this->m_graph).first; it != boost::vertices(this->m_graph).second; it++)
	    {
	      this->m_builder(*it, this->m_nn_query, this->m_graph);
	      ++show_progress;
	    }
	}
      else
	{
	  for(typename boost::graph_traits<Nearest_neighbors_graph>::vertex_iterator 
		it = boost::vertices(this->m_graph).first; it != boost::vertices(this->m_graph).second; it++)
	    this->m_builder(*it, this->m_nn_query, this->m_graph);
	}

    }

    template <class ModuleTraits>
    bool T_Nearest_neighbors_graph_builder_module<ModuleTraits>::
    is_nng_connected(void)const
    {
      std::vector<int> component(boost::num_vertices(this->m_graph));
      return boost::connected_components(this->m_graph, &component[0]) == 1;
    }
  
  }//end namespace Modules

}//end namespace SBL

  

#endif
