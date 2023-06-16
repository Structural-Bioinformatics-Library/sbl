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
//                 Alix Lheritier <alix.lheritier@inria.fr>
//                 Christine Roth <christine.roth@inria.fr>
//                 
//                
//

#ifndef _ENERGY_LANDSCAPE_TRANSITION_GRAPH_LANDMARKS_PATHS_MODULE_HPP_
#define _ENERGY_LANDSCAPE_TRANSITION_GRAPH_LANDMARKS_PATHS_MODULE_HPP_

/**
   \file Energy_landscape_transition_graph_landmarks_paths_module.hpp

   \brief Module computing shortes paths in a graph passing through selected landmarks

   \author Frederic Cazals and Tom Dreyfus and Alix Lheritier and Christine Roth

*/

#ifndef _SBL_MODULES_MODULE_BASE_HPP_
#include <SBL/Modules/Module_base.hpp>
#endif

#ifndef _SBL_CADS_DIJKSTRA_SHORTEST_PATHS_WITH_LANDMARKS_HPP_
#include <SBL/CADS/Dijkstra_shortest_paths_with_landmarks.hpp>
#endif

#ifndef _BOOST_FILESYSTEM_PATH_HPP_
#define _BOOST_FILESYSTEM_PATH_HPP_
#include <boost/filesystem/path.hpp> 
#endif

#ifndef _STL_ITERATOR_
#define _STL_ITERATOR_
#include <iterator>
#endif

#include <boost/archive/xml_oarchive.hpp>

#include <SBL/Models/Conformation_traits.hpp>

namespace SBL
{
  namespace Modules
  {

    //List of classes
    template<class ModuleTraits>
    class T_Energy_landscape_transition_graph_landmarks_paths_module;

    /**
       \sbl_add_package_internal_class{Energy_landscape_analysis, 

       \class T_Energy_landscape_transition_graph_landmarks_paths_module

       \brief  Module computing shortes paths in a graph passing through selected landmarks

       \details Module computing shortes paths in a graph passing through selected landmarks

       \tparam ModuleTraits Traits class defining the type Transition_graph_traits defining types related to the transition graph\, and the type Distance defining a functor returning the distance between two conformations.
       }

    */
    template<class ModuleTraits>
    class T_Energy_landscape_transition_graph_landmarks_paths_module: public SBL::Modules::Module_base
    {

    public:

      typedef T_Energy_landscape_transition_graph_landmarks_paths_module<ModuleTraits> Self;

      typedef SBL::Modules::Module_base                                                Base;

      typedef typename ModuleTraits::Transition_graph_traits                           Transition_graph_traits;

      typedef typename ModuleTraits::Distance                                          Distance;
  
    private:

      typedef typename Transition_graph_traits::Graph                                  Transition_graph;
      
      typedef typename boost::graph_traits<Transition_graph>::vertex_descriptor        Vertex;
      
      typedef typename boost::graph_traits<Transition_graph>::edge_descriptor          Edge;

      typedef typename Distance::FT                                                    FT;

      typedef std::map<Edge, FT>                                                       Edge_weight_map;

      struct Is_landmark 
      {

	std::set<Vertex> m_landmarks;

	inline Is_landmark(void)
	{
	  assert(false);
	}
	template<class InputIterator>
	inline Is_landmark(InputIterator begin, InputIterator end)
	  : m_landmarks(begin, end)
	{
	}
	inline bool operator()(Vertex u, Transition_graph& G)const
	{
	  return (this->m_landmarks.find(u) != this->m_landmarks.end());
	}
      };

      typedef SBL::CADS::T_Dijkstra_shortest_paths_with_landmarks
      <Transition_graph, Is_landmark>                             Shortest_paths;

      struct Landmark_path_oserialization;

      //! \name Attributes
      //! @{


    private:

      //Input Graph
      Transition_graph* m_G;

      //Predicate checking that a vertex of the input graph is a landmark
      Is_landmark* m_is_landmark;

      //Output: lrmsd for edges and the paths
      Edge_weight_map                 m_edge_weights;

      //Output paths
      std::vector<std::vector<Edge> > m_paths;
  
      //Parameter setting the name of the file containing the landmarks
      static std::string  s_landmarks_file_name;

      //! @}
      //! \name Constructors / Destructors
      //! @{
      

    public:

      // Third, re-implement the required functions, which are virtual in the base class

      //Construction by initializing the Base class: there is no argument given to
      //the constructor of the base class, meaning that there is no command line option associated to this module
      inline T_Energy_landscape_transition_graph_landmarks_paths_module(void);

      inline T_Energy_landscape_transition_graph_landmarks_paths_module(const Self& other);

      //! @}
      //! \name Input Accessors
      //! @{
    
    public:
  
      inline Transition_graph*& get_transition_graph(void);

      //! @}
      //! \name Mandatory Requirements
      //! @{
    
    public:

      //! \copydoc SBL::Modules::Module_base::add_options
      inline boost::program_options::options_description add_options(void) override;

      //! \copydoc SBL::Modules::Module_base::run
      inline void run(unsigned verbose, std::ostream& out) override;

      //! \copydoc SBL::Modules::Module_base::is_runnable
      inline bool is_runnable(void) const override;

      //! \copydoc SBL::Modules::Module_base::statistics
      inline void statistics(std::ostream& out) override;

      //! \copydoc SBL::Modules::Module_base::clone
      inline Self* clone(void) const;

      //! \copydoc SBL::Modules::Module_base::get_name
      inline std::string get_name(void) const override;

      //! @}
      //! \name Optional Requirements
      //! @{    
    
    public:

      //! \copydoc SBL::Modules::Module_base::get_output_prefix
      inline std::string get_output_prefix(void) const override;

      //! \copydoc SBL::Modules::Module_base::report
      inline void report(const std::string& prefix) override;


      //! @}
      //! \name Internal Methods
      //! @{    
    
    private:
      inline void load_landmarks(unsigned verbose, std::ostream& out);

      inline void build_edge_weights(unsigned verbose, std::ostream& out);

      //! @}

    };//end class T_Energy_landscape_transition_graph_landmarks_paths_module

    //Implementation

    template<class ModuleTraits>
    struct T_Energy_landscape_transition_graph_landmarks_paths_module<ModuleTraits>::
    Landmark_path_oserialization
    {

      Self*    m_self;

      unsigned m_i;
      
      Landmark_path_oserialization(Self* self, unsigned i) : m_self(self), m_i(i){}

      //! \cond INTERNAL_PUBLIC_METHODS
      friend class boost::serialization::access;
      //! \endcond

      template <class Archive>
      void save(Archive& ar, const unsigned int)const
      {

	Vertex u = boost::source(m_self->m_paths[m_i].front(), *m_self->m_G);
	Vertex v = boost::target(m_self->m_paths[m_i].back(), *m_self->m_G);

	ar & boost::serialization::make_nvp("from", u);
	ar & boost::serialization::make_nvp("to", v);

	double d = Distance()((*m_self->m_G)[u], (*m_self->m_G)[v]);
	ar & boost::serialization::make_nvp("real_distance", d);

	d = 0;
	for(unsigned j = 0; j < m_self->m_paths[m_i].size(); j++)
	  d += m_self->m_edge_weights[m_self->m_paths[m_i][j]];
	
	ar & boost::serialization::make_nvp("path_distance", d);

	unsigned n = m_self->m_paths[m_i].size();
	ar & boost::serialization::make_nvp("path_size", n);

	std::list<std::pair<Vertex, double> > vertices;
	vertices.push_back(std::make_pair(u, SBL::Models::T_Conformation_traits<typename boost::vertex_bundle_type<Transition_graph>::type>::get_height((*m_self->m_G)[u])));
	for(unsigned j = 0; j < m_self->m_paths[m_i].size(); j++)
	  {
	    Vertex next =  boost::target(m_self->m_paths[m_i][j], *m_self->m_G);
	    vertices.push_back(std::make_pair(u, SBL::Models::T_Conformation_traits<typename boost::vertex_bundle_type<Transition_graph>::type>::get_height((*m_self->m_G)[next])));
	  }

	ar & boost::serialization::make_nvp("vertices_with_height", vertices);

      }

      template <class Archive>
      void load(Archive& ar, const unsigned int)
      {
	assert(false);
      }

      BOOST_SERIALIZATION_SPLIT_MEMBER();

    };

    template<class ModuleTraits>
    std::string T_Energy_landscape_transition_graph_landmarks_paths_module<ModuleTraits>::s_landmarks_file_name = "";

    template<class ModuleTraits>
    T_Energy_landscape_transition_graph_landmarks_paths_module<ModuleTraits>::
    T_Energy_landscape_transition_graph_landmarks_paths_module(void)  
      : Base(),
	m_G(NULL), 
	m_is_landmark(NULL)

    {
    }

    template<class ModuleTraits>
    T_Energy_landscape_transition_graph_landmarks_paths_module<ModuleTraits>::
    T_Energy_landscape_transition_graph_landmarks_paths_module(const Self& other)  
      : Base(), 
	m_G(NULL), 
	m_is_landmark(NULL)
    {
    }  

    template<class ModuleTraits>
    boost::program_options::options_description
    T_Energy_landscape_transition_graph_landmarks_paths_module<ModuleTraits>::
    add_options(void)
    {
      boost::program_options::options_description options("Transition Graph Landmarks Paths");
      options.add_options()
	("landmarks-filename", boost::program_options::value<std::string>(&Self::s_landmarks_file_name), "File listing vertices in a graph that are landmarks");
      return options;
    }
  
    template<class ModuleTraits>
    typename T_Energy_landscape_transition_graph_landmarks_paths_module<ModuleTraits>::Transition_graph*&
    T_Energy_landscape_transition_graph_landmarks_paths_module<ModuleTraits>::
    get_transition_graph(void)
    {
      return this->m_G;
    }

    template<class ModuleTraits>
    void
    T_Energy_landscape_transition_graph_landmarks_paths_module<ModuleTraits>::
    run(unsigned verbose, std::ostream& out)
    {
      this->m_paths.clear();
      if(this->m_is_landmark != NULL)
	delete this->m_is_landmark;
      this->m_edge_weights.clear();
      
      this->build_edge_weights(verbose, out);

      this->load_landmarks(verbose, out);
      

      std::vector<Vertex> landmarks;
      Shortest_paths::get_landmarks(*this->m_G, *this->m_is_landmark, std::back_inserter(landmarks));


      if(verbose)
	out << "Computing the shortest paths with landmarks..." << std::endl;
      for(unsigned i = 0; i < landmarks.size(); i++)
	{
	  if(verbose)
	    out << "Computing for the " << (i+1) << "th landmark..." << std::endl;
	  Shortest_paths shortest_paths;
	  boost::vector_property_map<Vertex> pred(boost::num_vertices(*this->m_G));
	  boost::vector_property_map<FT>   dist(boost::num_vertices(*this->m_G));
	  shortest_paths(*this->m_G, landmarks[i], pred, dist, *this->m_is_landmark, this->m_edge_weights, 3*landmarks.size());
	  
	  if(verbose)
	    out << "Storing the shortest paths to the " << (i+1) << "th landmark..." << std::endl;
	  for(unsigned j = i+1; j < landmarks.size(); j++)
	    {
	      this->m_paths.push_back(std::vector<Edge>());
	      Shortest_paths::get_shortest_path_to_landmark(*this->m_G, landmarks[i], landmarks[j], pred, 
							    *this->m_is_landmark, std::back_inserter(this->m_paths.back()));
	    }
	}
    }
  
    template<class ModuleTraits>
    bool
    T_Energy_landscape_transition_graph_landmarks_paths_module<ModuleTraits>::
    is_runnable(void)const
    {
      return this->m_G != NULL;
    }
  
    template<class ModuleTraits>
    T_Energy_landscape_transition_graph_landmarks_paths_module<ModuleTraits>*
    T_Energy_landscape_transition_graph_landmarks_paths_module<ModuleTraits>::
    clone(void)const
    {
      return new Self(*this);
    }
  
    template<class ModuleTraits>
    std::string
    T_Energy_landscape_transition_graph_landmarks_paths_module<ModuleTraits>::
    get_name(void)const
    {
      return "Energy_landscape_analysis";
    }
  
    template<class ModuleTraits>
    void
    T_Energy_landscape_transition_graph_landmarks_paths_module<ModuleTraits>::
    statistics(std::ostream& out)
    {
      
      out << "Transition Graph Landmark Paths statistics..." << std::endl;
      std::vector<double> distances;
      for(unsigned i = 0; i < this->m_paths.size(); i++)
	{
	  double dist = 0;
	  for(unsigned j = 0; j < this->m_paths[i].size(); j++)	
	      dist += this->m_edge_weights[this->m_paths[i][j] ];

	  distances.push_back(dist);
	  out << "Path from " << boost::source(this->m_paths[i].front(), (*this->m_G)) 
	      << " to " << boost::target(this->m_paths[i].back(), (*this->m_G)) << ": ";
	  out << "distance: " << dist << ", length: " << this->m_paths[i].size() << std::endl;
	}

      if(distances.empty())
	out << "No path found" << std::endl;
      else
	{
	  std::sort(distances.begin(), distances.end());
	  out << "Distances min / median / max: " << distances.front() << " " << distances[distances.size()/2] << " " << distances.back() << std::endl;
	}
      
    }
    
    template<class ModuleTraits>
    std::string
    T_Energy_landscape_transition_graph_landmarks_paths_module<ModuleTraits>::
    get_output_prefix(void)const
    {
      boost::filesystem::path path(Self::s_landmarks_file_name);
      return "_landmarks_" + path.stem().string() + "_";
    }  
  
    template<class ModuleTraits>
    void
    T_Energy_landscape_transition_graph_landmarks_paths_module<ModuleTraits>::
    report(const std::string& prefix)
    {
      
      std::ofstream out((prefix + "_landmarks_paths.xml").c_str());
      boost::archive::xml_oarchive* xml = new boost::archive::xml_oarchive(out);
      std::list<Landmark_path_oserialization> paths;
      for(unsigned i = 0; i < this->m_paths.size(); i++)
	paths.push_back(Landmark_path_oserialization(this, i));

      *xml & boost::serialization::make_nvp("paths", paths);

      delete xml;
      out.close();
      
    } 
    
    template<class ModuleTraits>
    void
    T_Energy_landscape_transition_graph_landmarks_paths_module<ModuleTraits>::
    load_landmarks(unsigned verbose, std::ostream& out)
    {
      if(verbose)
	out << "Loading the landmark's indices..." << std::endl;
      std::vector<Vertex> landmarks;
      std::ifstream in(Self::s_landmarks_file_name.c_str());
      while(!in.eof())
	{
	  Vertex v;
	  in >> v;
	  if(in.eof())
	    continue;
	  landmarks.push_back(v);
	}
      this->m_is_landmark = new Is_landmark(landmarks.begin(), landmarks.end());
      in.close();
     
    }  
    
    template<class ModuleTraits>
    void
    T_Energy_landscape_transition_graph_landmarks_paths_module<ModuleTraits>::
    build_edge_weights(unsigned verbose, std::ostream& out)
    {
      if(verbose)
	{
	  out << "Computing the edge weights..." << std::endl;
	  boost::progress_display show_progress_weights(boost::num_edges(*this->m_G), out);
	  for(typename boost::graph_traits<Transition_graph>::edge_iterator it = boost::edges(*this->m_G).first;
	      it != boost::edges(*this->m_G).second; it++)
	    {
	      this->m_edge_weights.insert(std::make_pair(*it,
							 Distance()((*this->m_G)[boost::source(*it, *this->m_G)],
								    (*this->m_G)[boost::target(*it, *this->m_G)])));
	      ++show_progress_weights;
	    }
	}
      else
	{
	  for(typename boost::graph_traits<Transition_graph>::edge_iterator it = boost::edges(*this->m_G).first;
	      it != boost::edges(*this->m_G).second; it++)
	    this->m_edge_weights.insert(std::make_pair(*it,
						       Distance()((*this->m_G)[boost::source(*it, *this->m_G)],
								  (*this->m_G)[boost::target(*it, *this->m_G)])));
	}
    }  

    
  }//end namespace Modules
  
}//end namespace SBL



#endif
