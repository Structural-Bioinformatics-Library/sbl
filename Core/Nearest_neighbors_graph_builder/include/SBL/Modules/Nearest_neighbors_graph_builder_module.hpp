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

#ifndef _SBL_CADS_NEAREST_NEIGHBORS_GRAPH_BUILDER_HPP_
#include <SBL/CADS/Nearest_neighbors_graph_builder.hpp>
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
#include <boost/progress.hpp>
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
    template <class ModuleInput, class ModuleTraits> class T_Nearest_neighbors_graph_builder_module;


    /**
       \addPackageComponent{Nearest_neighbors_graph_builder, T_Nearest_neighbors_graph_builder_module
       ,    
       Generic manager for reading arguments of the program and run the calculations,

       \tparam ModuleTraits Model of a traits class
       defining the types used in the manager (see
       T_Conformational_clustering_traits).

       \tparam ModuleInput should define points_begin and points_end
       }
    */
    template <class ModuleInput, class ModuleTraits>
    class T_Nearest_neighbors_graph_builder_module : public SBL::Modules::Module_base
    {

      //Types

    public:

      typedef T_Nearest_neighbors_graph_builder_module<ModuleInput, ModuleTraits>  Self;

      typedef SBL::Modules::Module_base                         Base;

      typedef typename ModuleTraits::Nearest_neighbors_graph          Nearest_neighbors_graph;

      typedef typename ModuleTraits::Nearest_neighbors_distance       Nearest_neighbors_distance;

      typedef typename Nearest_neighbors_distance::Point        Point;

      struct Distance;

      typedef typename ModuleTraits::template Nearest_neighbors_query<Distance> Nearest_neighbors_query;

    private:

      typedef typename SBL::CADS::Nearest_neighbors_graph_builder_with_edge_weight NNG_builder;

      //! \name Attributes
      //! @{

    private:

      //! Number of nearest neighbors to search for building the neaerst neighbors graph.
      unsigned                       m_number_of_neighbors;

      typename Nearest_neighbors_distance::FT     m_range_of_neighbors;

      unsigned                       m_is_connected;

      std::string                    m_graph_file_name;

      //! Nearest neighbors graph.
      Nearest_neighbors_graph        m_graph;

      //! Nearest neighbors graph builder.
      NNG_builder                    m_builder;
  
      Distance                       m_distance;

      Nearest_neighbors_query        m_nn_query;

      bool                           m_is_full_nn_query;

      //! @}
      //! \name Constructors / Destructors
      //! @{
    
    public:

      inline T_Nearest_neighbors_graph_builder_module(void);

      //! @}
      //! \name Requirements
      //! @{
    
    public:

      //! Check that the input options' values are coherent.
      inline bool check_options(std::string& message)const;

      //! run the model following the input options.
      inline void run(Module_input& input, bool verbose, std::ostream& out);

      inline std::string get_output_prefix(void)const;

      //! Report high-level statistics on the module.
      inline void statistics(std::ostream& out);

      //! Report the output and statistics in output files.
      inline void report(const std::string& prefix);

      //! @}
      //! \name Parameters
      //! @{
    
    public:

      //! @}
      //! \name Access
      //! @{
    
    public:

      inline Nearest_neighbors_graph& get_nearest_neighbors_graph(void);

      inline const Nearest_neighbors_graph& get_nearest_neighbors_graph(void)const;

      inline Nearest_neighbors_query& get_nearest_neighbors_query(void);

      inline const Nearest_neighbors_query& get_nearest_neighbors_query(void)const;
    
    private:

      inline void load_nng(void);

      template <class InputIterator>
      inline void build_nn_query(InputIterator begin, InputIterator end, bool verbose, std::ostream& out);

      template <class InputIterator>
      inline void build_nng(InputIterator begin, InputIterator end, bool verbose, std::ostream& out);
    
    public:

      inline bool is_nng_connected(void)const;

      //! @}

    };

    //Implementation

    template <class ModuleInput, class ModuleTraits>
    struct T_Nearest_neighbors_graph_builder_module<ModuleInput, ModuleTraits>::
      Distance : public Nearest_neighbors_distance
    {

    public:

      typedef typename boost::graph_traits<Nearest_neighbors_graph>::vertex_descriptor Point;

      typedef typename Nearest_neighbors_distance::FT                                               FT;

    private:

      Nearest_neighbors_graph* m_graph;

    public:

      inline Distance(Nearest_neighbors_graph* graph = NULL)
	: Nearest_neighbors_distance(),
	  m_graph(graph)
      {
	assert(this->m_graph != NULL);
      }
      
      FT operator()(Point u, Point v)
      {
	return Nearest_neighbors_distance::operator()((*this->m_graph)[u], (*this->m_graph)[v]);
      }

    };//end class Distance

    template <class ModuleInput, class ModuleTraits>
    T_Nearest_neighbors_graph_builder_module<ModuleInput, ModuleTraits>::
    T_Nearest_neighbors_graph_builder_module(void)
      : Base("Nearest Neighbors Graph"),
	m_graph(),
	m_builder(),
	m_number_of_neighbors(0),
	m_range_of_neighbors(0),
	m_is_connected(0),
	m_graph_file_name(""),
	m_distance(&this->m_graph),
	m_nn_query(this->m_distance),
	m_is_full_nn_query(false)
    {
      Base::get_options()->add_options()
	("number-neighbors", boost::program_options::value<unsigned>(&this->m_number_of_neighbors),"Number of neighbors in the Nearest Neighbor Graph")
	("range-neighbors", boost::program_options::value<typename Nearest_neighbors_distance::FT>(&this->m_range_of_neighbors),"Range for neighbors in the Nearest Neighbor Graph")
	("nng-connected", boost::program_options::value<unsigned>(&this->m_is_connected),"Tag forcing the Nearest Neighbor Graph to be connected: stop after the input minimal number of nearest neighbors is obtained for each vertex")
	("nng-file", boost::program_options::value<std::string>(&this->m_graph_file_name),"Skip calculations by loading the Nearest Neighbor Graph from a file.");
    }

    template <class ModuleInput, class ModuleTraits>
    bool T_Nearest_neighbors_graph_builder_module<ModuleInput, ModuleTraits>::
    check_options(std::string& message)const
    {
      if(this->m_number_of_neighbors > 0 && this->m_range_of_neighbors > 0)
	{
	  message = "Error: select only one method: by number or by range";
	  return false;
	}
      if(this->m_range_of_neighbors < 0)
	{
	  message = "Error: range should be a positive value";
	  return false;
	}
      // if((this->m_number_of_neighbors > 0 || this->m_range_of_neighbors > 0) == 
      // 	 (this->m_graph_file_name.compare("") != 0))
      // 	{
      // 	  message = "Error: load a graph XOR build it";
      // 	  return false;
      // 	}
      if(this->m_graph_file_name.compare("") != 0)
	{
	  std::ifstream in(this->m_graph_file_name.c_str());
	  if(!in.is_open())
	    {
	      message = "Error: cannot open graph file: " + this->m_graph_file_name;
	      return false;
	    }
	  in.close();
	}

      return true;
    }

    template <class ModuleInput, class ModuleTraits>
    std::string T_Nearest_neighbors_graph_builder_module<ModuleInput, ModuleTraits>::
    get_output_prefix(void)const
    {
      std::string prefix;

      if(this->m_number_of_neighbors > 0)
	{
	  std::ostringstream nb_oss;
	  nb_oss << this->m_number_of_neighbors;
	  prefix += "_number_neighbors_" + nb_oss.str() + "_";
	}
      if(this->m_range_of_neighbors > 0)
	{
	  std::ostringstream nb_oss;
	  nb_oss << this->m_range_of_neighbors;
	  prefix += "_range_neighbors_" + nb_oss.str() + "_";
	}
      if(this->m_graph_file_name.compare("") != 0)
	{
	  boost::filesystem::path path(this->m_graph_file_name);
	  std::ostringstream file_oss;
	  file_oss << "_nng_file_"  << path.stem().string() << "_";
	  prefix += file_oss.str();
	}

      if(this->m_is_connected > 0)
	{
	  std::ostringstream nb_oss;
	  nb_oss << this->m_is_connected;
	  prefix += "_nng_connected_" + nb_oss.str() + "_";
	}

      return prefix;
    }

    template <class ModuleInput, class ModuleTraits>
    void T_Nearest_neighbors_graph_builder_module<ModuleInput, ModuleTraits>::
    run(Module_input& input, bool verbose, std::ostream& out)
    {
      if(this->m_number_of_neighbors <= 0 && this->m_range_of_neighbors <= 0  && this->m_graph_file_name.compare("") == 0)
	return;

      this->m_graph.clear();
      this->m_nn_query.clear();
      this->m_is_full_nn_query = false;

      if(this->m_graph_file_name.compare("") != 0)
	this->load_nng();
      else
	{
	  ModuleInput& input_spe = (ModuleInput&)input;
	  this->build_nng(input_spe.points_begin(), input_spe.points_end(), verbose, out);
	}

      if(this->m_is_connected > 0)
	{	  
	  unsigned start = this->m_number_of_neighbors;
	  if(start == 0)
	    {
	      for(typename boost::graph_traits<Nearest_neighbors_graph>::vertex_iterator 
		    it = boost::vertices(this->m_graph).first; it != boost::vertices(this->m_graph).second; it++)
		if(start == 0 || boost::out_degree(*it, this->m_graph) < start)
		  start = boost::out_degree(*it, this->m_graph);
	    }

	  this->m_nn_query.set_query_type(Nearest_neighbors_query::ANN_BY_K);
	  unsigned i = start + 1;
	  while(!this->is_nng_connected() && i <= this->m_is_connected)
	    {
	      this->build_nn_query(boost::vertices(this->m_graph).first,
				   boost::vertices(this->m_graph).second,
				   verbose, out);

	      this->m_nn_query.set_number_of_neighbors(i);
	      
	      if(verbose)
		{
		  out << "Connecting with number of neighbors = " << i << " ..." << std::endl; 
		  boost::progress_display show_progress(boost::num_vertices(this->m_graph), out);
		  for(typename boost::graph_traits<Nearest_neighbors_graph>::vertex_iterator 
			it = boost::vertices(this->m_graph).first; it != boost::vertices(this->m_graph).second; it++)
		    {
		      this->m_builder(*it, this->m_nn_query, this->m_graph);
		      ++show_progress;
		    }
		}
	      else
		{
		  for(typename boost::graph_traits<typename ModuleTraits::Nearest_neighbors_graph>::vertex_iterator 
			it = boost::vertices(this->m_graph).first; it != boost::vertices(this->m_graph).second; it++)
		    this->m_builder(*it, this->m_nn_query, this->m_graph);
		}

	      i++;
	    }//end while

	  if(verbose)
	    if(i <= this->m_is_connected)
		  out << "Connected !!" << std::endl; 
	    else
	      out << "Connexion failed !!" << std::endl; 
	      
	  if(i > this->m_is_connected)
	    exit(EXIT_FAILURE);
	  
	}
    }

    template <class ModuleInput, class ModuleTraits>
    void T_Nearest_neighbors_graph_builder_module<ModuleInput, ModuleTraits>::
    statistics(std::ostream& out)
    {
<<<<<<< HEAD
      if(boost::num_edges(this->m_graph) == 0)
	return;

      out << "Nearest Neighbors Graph statistics..." << std::endl;

      std::vector<typename Nearest_neighbors_distance::FT> distances;
      for(typename boost::graph_traits<typename ModuleTraits::Nearest_neighbors_graph>::edge_iterator 
	    it = boost::edges(this->m_graph).first; it != boost::edges(this->m_graph).second; it++)
	distances.push_back(boost::get(boost::edge_weight, this->m_graph, *it));
      std::sort(distances.begin(), distances.end());

      out << "lRMSD (min / median / max): " 
	  << distances.front() << " " 
	  << distances[distances.size()/2] << " " 
	  << distances.back() << std::endl;
=======
      if(this->m_number_of_neighbors <= 0 && this->m_range_of_neighbors <= 0  && this->m_graph_file_name.compare("") == 0)
	return;
>>>>>>> origin/develop

    }

    template <class ModuleInput, class ModuleTraits>
    void T_Nearest_neighbors_graph_builder_module<ModuleInput, ModuleTraits>::
    report(const std::string& prefix)
    {
      if(this->m_number_of_neighbors <= 0 && this->m_range_of_neighbors <= 0  && this->m_graph_file_name.compare("") == 0)
	return;
      std::string file_name = prefix + "_nng.xml";
      std::ofstream out(file_name.c_str());
      boost::archive::xml_oarchive* archive = new boost::archive::xml_oarchive(out);
      *archive << boost::serialization::make_nvp("nng", this->m_graph);
      delete archive;
      out.close();

    }    

    template <class ModuleInput, class ModuleTraits>
    typename T_Nearest_neighbors_graph_builder_module<ModuleInput, ModuleTraits>::Nearest_neighbors_graph&
    T_Nearest_neighbors_graph_builder_module<ModuleInput, ModuleTraits>::
    get_nearest_neighbors_graph(void)
    {
      return this->m_graph;
    }

    template <class ModuleInput, class ModuleTraits>
    const typename T_Nearest_neighbors_graph_builder_module<ModuleInput, ModuleTraits>::Nearest_neighbors_graph&
    T_Nearest_neighbors_graph_builder_module<ModuleInput, ModuleTraits>::
    get_nearest_neighbors_graph(void)const
    {
      return this->m_graph;
    }

    template <class ModuleInput, class ModuleTraits>
    typename T_Nearest_neighbors_graph_builder_module<ModuleInput, ModuleTraits>::Nearest_neighbors_query&
    T_Nearest_neighbors_graph_builder_module<ModuleInput, ModuleTraits>::
    get_nearest_neighbors_query(void)
    {
      return this->m_nn_query;
    }

    template <class ModuleInput, class ModuleTraits>
    const typename T_Nearest_neighbors_graph_builder_module<ModuleInput, ModuleTraits>::Nearest_neighbors_query&
    T_Nearest_neighbors_graph_builder_module<ModuleInput, ModuleTraits>::
    get_nearest_neighbors_query(void)const
    {
      return this->m_nn_query;
    }

    template <class ModuleInput, class ModuleTraits>
    void T_Nearest_neighbors_graph_builder_module<ModuleInput, ModuleTraits>::
    load_nng(void)
    {
      std::ifstream in(this->m_graph_file_name.c_str());
      boost::archive::xml_iarchive* archive = new boost::archive::xml_iarchive(in);
      *archive >> boost::serialization::make_nvp("nng", this->m_graph);
      delete archive;
      in.close();
    }

    template <class ModuleInput, class ModuleTraits>
    template <class InputIterator>
    void T_Nearest_neighbors_graph_builder_module<ModuleInput, ModuleTraits>::
    build_nn_query(InputIterator begin, InputIterator end, bool verbose, std::ostream& out)
    {
      if(this->m_is_full_nn_query)
	return;
      else
	this->m_is_full_nn_query = true;

      if(verbose)
	{
	  out << "Constructing the NN Query engine..."<< std::endl;
	  boost::progress_display show_progress(boost::num_vertices(this->m_graph), out);
	  for(InputIterator it = begin; it != end; it++)
	    {
	      this->m_nn_query.insert(*it);
	      ++show_progress;
	    }
	}
      else
	this->m_nn_query.insert(begin, end);
    }

    template <class ModuleInput, class ModuleTraits>
    template <class InputIterator>
    void T_Nearest_neighbors_graph_builder_module<ModuleInput, ModuleTraits>::
    build_nng(InputIterator begin, InputIterator end, bool verbose, std::ostream& out)
    {
      if(verbose)
	out << "Constructing the vertices..."<< std::endl;
      this->m_builder(begin, end, this->m_graph);

      if(this->m_number_of_neighbors > 0)
	{
	  this->m_nn_query.set_query_type(Nearest_neighbors_query::ANN_BY_K);
	  this->m_nn_query.set_number_of_neighbors(this->m_number_of_neighbors);
	}
      else
	{
	  this->m_nn_query.set_query_type(Nearest_neighbors_query::ANN_BY_RANGE);
	  this->m_nn_query.set_range(this->m_range_of_neighbors);
	}

      this->build_nn_query(boost::vertices(this->m_graph).first,
			   boost::vertices(this->m_graph).second,
			   verbose, out);
      if(verbose)
	{
	  out << "Constructing the edges..."<< std::endl; 
	  boost::progress_display show_progress(boost::num_vertices(this->m_graph), out);
	  for(typename boost::graph_traits<Nearest_neighbors_graph>::vertex_iterator 
		it = boost::vertices(this->m_graph).first; it != boost::vertices(this->m_graph).second; it++)
	    {
	      this->m_builder(*it, this->m_nn_query, this->m_graph);
	      ++show_progress;
	    }
	}
      else
	{
	  for(typename boost::graph_traits<typename ModuleTraits::Nearest_neighbors_graph>::vertex_iterator 
		it = boost::vertices(this->m_graph).first; it != boost::vertices(this->m_graph).second; it++)
	    this->m_builder(*it, this->m_nn_query, this->m_graph);
	}

    }

    template <class ModuleInput, class ModuleTraits>
    bool T_Nearest_neighbors_graph_builder_module<ModuleInput, ModuleTraits>::
    is_nng_connected(void)const
    {
      std::vector<int> component(boost::num_vertices(this->m_graph));
      return boost::connected_components(this->m_graph, &component[0]) == 1;
    }
  
  }//end namespace Modules

}//end namespace SBL

  

#endif
