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
#ifndef _PERSISTENCE_DIAGRAM_MODULE_HPP_
#define _PERSISTENCE_DIAGRAM_MODULE_HPP_

/**
   \file Persistence_diagram_module.hpp

   \brief Application's module for building the incremental persistence diagram from a collection of weighted edges

   \author Tom Dreyfus
 */

#ifndef _STL_FSTREAM_
#define _STL_FSTREAM_
#include <fstream>
#endif

#ifndef _BOOST_GRAPH_ADJACENCY_LIST_HPP_
#define _BOOST_GRAPH_ADJACENCY_LIST_HPP_
#include <boost/graph/adjacency_list.hpp>
#endif

#ifndef _BOOST_GRAPH_KRUSKAL_MIN_SPANNING_TREE_HPP_
#define _BOOST_GRAPH_KRUSKAL_MIN_SPANNING_TREE_HPP_
#include <boost/graph/kruskal_min_spanning_tree.hpp>
#endif

#ifndef _SBL_CADS_DISCONNECTIVITY_FOREST_WITH_PERSISTENCE_TRAITS_HPP_
#include <SBL/CADS/Disconnectivity_forest_with_persistence_traits.hpp>
#endif

#ifndef _SBL_IO_PERSISTENCE_DIAGRAM_VIEWER_EPS_HPP_
#include <SBL/IO/Persistence_diagram_viewer_eps.hpp>
#endif

#ifndef _SBL_MODULES_MODULE_BASE_HPP_
#include <SBL/Modules/Module_base.hpp>
#endif

#ifndef _BOOST_PROGRESS_HPP_
#define _BOOST_PROGRESS_HPP_
#include <boost/progress.hpp>
#endif

#include <boost/tuple/tuple.hpp>

namespace SBL
{

namespace Modules
{

//List of classes
template <class ModuleTraits> class T_Persistence_diagram_module;

/**
   \addPackageComponent{Persistence_diagram, T_Persistence_diagram_module,
   Application's module for building the alpha-complex of a molecular model.,

   \tparam ModuleTraits Traits class for the module (see \refUserManual{Persistence_diagram} user's manual).
   }
*/
template <class ModuleTraits>
class T_Persistence_diagram_module : public SBL::Modules::Module_base
{

    //Types

public:

    typedef T_Persistence_diagram_module<ModuleTraits> Self;

    typedef SBL::Modules::Module_base                                                           Base;

    //! @}
    //! \name Traits Requirements
    //! @{

public:

    //! Type of the weight
    typedef typename ModuleTraits::FT                              FT;

    //! Type of the index
    typedef typename ModuleTraits::Index_type                      Index_type;

    typedef typename ModuleTraits::Edge                            Edge;

    typedef typename ModuleTraits::Graph                           Graph;

    typedef typename ModuleTraits::Simplified_graph                Simplified_graph;

    typedef typename ModuleTraits::Disconnectivity_forest_embedder Disconnectivity_forest_embedder;

    typedef typename ModuleTraits::Disconnectivity_forest_drawer   Disconnectivity_forest_drawer;

    //! @}
    //! \name Internal Types
    //! @{

private:

    typedef SBL::CADS::T_Disconnectivity_forest_with_persistence_traits<FT, Index_type>   Disconnectivity_forest_traits;

    typedef typename Disconnectivity_forest_traits::Graph                                 Disconnectivity_forest;

    typedef typename boost::graph_traits<Graph>::vertex_descriptor                             Graph_vertex;

    typedef typename boost::graph_traits<Graph>::edge_descriptor                               Graph_edge;

    typedef std::map<Index_type, Graph_vertex>                                                  Index_to_graph_vertex_map;

    typedef int BinColor; //0,1
    typedef double InfoSize;

    typedef std::list<Index_type> IndexList;

    double theta0;

    struct BincolorSizeIndexlist {
        BinColor bincolor;
        InfoSize size;
        IndexList indexlist;

        typedef BinColor BinColor_T;
        typedef InfoSize InfoSize_T;
        typedef IndexList IndexList_T;

    };

    typedef std::map<Index_type, BincolorSizeIndexlist >               Index_to_bincolor_size_list_map;


    //! \name Attributes
    //! @{

private:

    //Input new events
    std::multimap<FT, Index_type>                m_sorted_vertices;

    //Input union events
    std::multimap<FT, Edge>                      m_sorted_edges;

    //! Output diagram
    Disconnectivity_forest                       m_forest;

    std::vector<unsigned>                        m_cc_sizes;

    unsigned                                     m_creations;

    unsigned                                     m_accretions;

    unsigned                                     m_merges;

    unsigned                                     m_sterile_events;

    bool                                         m_superlevelset_mode;

    bool                                         m_mst_filter;

    FT                                           m_persistence_threshold;

    FT                                           m_levelset;

    std::map<typename Disconnectivity_forest_traits::Vertex,
        std::pair<FT, FT> >                 m_critical_weights;

    Index_to_bincolor_size_list_map              m_index_2_bincolor_size_list;
    typedef typename Index_to_bincolor_size_list_map::size_type size_type;
    std::string                                  m_info_filename;
    
    bool                                        m_cc_prob_estimation;

    //! @}
    //! \name Constructors
    //! @{

public:

    //! Constructs the module.
    inline T_Persistence_diagram_module(void);

    //! Constructs the module.
    inline T_Persistence_diagram_module(const Self& other);

    //! \cond INTERNAL_PUBLIC_METHODS \brief Destructs the alpha-complex.
    inline ~T_Persistence_diagram_module(void);
    //! \endcond

    //! @}
    //! \name Accessors
    //! @{

public:

    inline std::multimap<FT, Index_type>& get_sorted_vertices(void);

    inline std::multimap<FT, Edge>& get_sorted_edges(void);

    //! Const access to the diagram.
    inline const Disconnectivity_forest& get_disconnectivity_forest(void)const;

    //! Access to the diagram.
    inline Disconnectivity_forest& get_disconnectivity_forest(void);

    //! @}
    //! \name Requirements
    //! @{

public:

    inline std::string get_output_prefix(void)const;

    //! Report high-level statistics on the built alpha-complex.
    inline void statistics(std::ostream& out);

    //! Report the alpha-complex in an output file.
    inline void report(const std::string& prefix);

    template <class InputIterator, class OutputIterator>
    inline OutputIterator filter_edges(InputIterator begin, InputIterator end, OutputIterator out);

    template <class InputIterator1, class InputIterator2>
    inline void run(InputIterator1 begin1, InputIterator1 end1, InputIterator2 begin2, InputIterator2 end2, Disconnectivity_forest& forest, bool verbose, std::ostream& out);

    inline void run(bool verbose, std::ostream& out);

    inline bool is_runnable(void)const;

    inline std::string get_name(void)const;

    inline Self* clone(void)const;

    void load_map();

    void saveTree(const std::string& prefix);

    void recursive_saveTree(typename Disconnectivity_forest_traits::Vertex node,std::ofstream & out);


    //! @}

};//end class T_Persistence_diagram_module

//Implementation

template <class ModuleTraits>
T_Persistence_diagram_module<ModuleTraits>::
T_Persistence_diagram_module(void)
    : Base("Persistence Diagram"),
      m_superlevelset_mode(false),
      m_mst_filter(false),
      m_persistence_threshold(-1),
      m_levelset(0)
{
    this->m_creations = 0;
    this->m_accretions = 0;
    this->m_merges = 0;
    this->m_sterile_events = 0;
    Base::get_options()->add_options()
    ("superlevelset-mode", boost::program_options::value<bool>(&this->m_superlevelset_mode)->default_value(false)->implicit_value(true),"Reverse the order of weights over the edges.")
    ("mst-filter", boost::program_options::value<bool>(&this->m_mst_filter)->default_value(false)->implicit_value(true),"Filter edges by keeping only the ones remaining in the MST of input edges.")
    ("persistence", boost::program_options::value<FT>(&this->m_persistence_threshold),"Filter persistences less than input value.")
    ("levelset", boost::program_options::value<FT>(&this->m_levelset),"Set the levelset (default is 0).")
    ("info-file", boost::program_options::value<std::string>(&this->m_info_filename),"Info filename. format: vertex_index binary_color(0/1) size. Size should add up to 1.")
    ("cc_prob_estimation", boost::program_options::value<bool>(&this->m_cc_prob_estimation)->default_value(false)->implicit_value(true),"Don't use the size provided in the info file. Compute it per connected components using average binary_color and compare (KL) to the global binary_color");
}

template <class ModuleTraits>
T_Persistence_diagram_module<ModuleTraits>::
T_Persistence_diagram_module(const Self& other)
    : Base()
{
    this->m_creations = 0;
    this->m_accretions = 0;
    this->m_merges = 0;
    this->m_sterile_events = 0;
}

//! \cond INTERNAL_PUBLIC_METHODS
template <class ModuleTraits>
T_Persistence_diagram_module<ModuleTraits>::
~T_Persistence_diagram_module(void)
{
}
//! \endcond


template <class ModuleTraits>
std::multimap<typename T_Persistence_diagram_module<ModuleTraits>::FT,
    typename T_Persistence_diagram_module<ModuleTraits>::Index_type>&
    T_Persistence_diagram_module<ModuleTraits>::
    get_sorted_vertices(void)
{
    return this->m_sorted_vertices;
}

template <class ModuleTraits>
std::multimap<typename T_Persistence_diagram_module<ModuleTraits>::FT,
    typename T_Persistence_diagram_module<ModuleTraits>::Edge>&
    T_Persistence_diagram_module<ModuleTraits>::
    get_sorted_edges(void)
{
    return this->m_sorted_edges;
}

template <class ModuleTraits>
const typename T_Persistence_diagram_module<ModuleTraits>::Disconnectivity_forest&
T_Persistence_diagram_module<ModuleTraits>::
get_disconnectivity_forest(void)const
{
    return this->m_forest;
}

template <class ModuleTraits>
typename T_Persistence_diagram_module<ModuleTraits>::Disconnectivity_forest&
T_Persistence_diagram_module<ModuleTraits>::
get_disconnectivity_forest(void)
{
    return this->m_forest;
}

template <class ModuleTraits>
std::string
T_Persistence_diagram_module<ModuleTraits>::
get_output_prefix(void)const
{
    std::string prefix = "";
    if(this->m_superlevelset_mode)
        prefix += "_superlevelset_mode_";
    if(this->m_mst_filter)
        prefix += "_mst_filter_";
    return prefix;
}

template <class ModuleTraits>
template <class InputIterator, class OutputIterator>
OutputIterator
T_Persistence_diagram_module<ModuleTraits>::
filter_edges(InputIterator begin, InputIterator end, OutputIterator out)
{
    Graph G;
    Index_to_graph_vertex_map vertices;
    for(InputIterator it = begin; it != end; it++)
    {
        if(vertices.find((*it).second.first) == vertices.end())
            vertices.insert(std::make_pair((*it).second.first, boost::add_vertex(G)));
        if(vertices.find((*it).second.second) == vertices.end())
            vertices.insert(std::make_pair((*it).second.second, boost::add_vertex(G)));

        Graph_edge e = boost::add_edge(vertices[(*it).second.first], vertices[(*it).second.second], G).first;
        if(this->m_superlevelset_mode)
            boost::put(boost::edge_weight, G, e, -(*it).first);
        else
            boost::put(boost::edge_weight, G, e, (*it).first);
    }

    std::vector<Graph_edge> tree_edges;
    boost::kruskal_minimum_spanning_tree(G, std::back_inserter(tree_edges));
    for(unsigned i = 0; i < tree_edges.size(); i++)
        if(this->m_superlevelset_mode)
            *out = std::make_pair(-boost::get(boost::edge_weight, G, tree_edges[i]),
                                  Edge(G[boost::source(tree_edges[i], G)], G[boost::target(tree_edges[i], G)]));
        else
            *out = std::make_pair(boost::get(boost::edge_weight, G, tree_edges[i]),
                                  Edge(G[boost::source(tree_edges[i], G)], G[boost::target(tree_edges[i], G)]));

    return out;
}

template <class ModuleTraits>
template <class InputIterator1, class InputIterator2>
void
T_Persistence_diagram_module<ModuleTraits>::
run(InputIterator1 begin1, InputIterator1 end1, InputIterator2 begin2, InputIterator2 end2, Disconnectivity_forest& forest, bool verbose, std::ostream& out)
{
    forest.clear();
    this->m_cc_sizes.clear();
    this->m_creations = 0;
    this->m_accretions = 0;
    this->m_merges = 0;
    this->m_sterile_events = 0;

    boost::progress_display* show_progress;
    std::map<Index_type, typename Disconnectivity_forest_traits::Vertex> map;

    if(verbose)
    {
        out << "Making the new connected components..." << std::endl;
        show_progress = new boost::progress_display(std::distance(begin1, end1), out);
    }
    for(InputIterator1 it1 = begin1; it1 != end1; it1++)
    {
        typename std::map<Index_type, typename Disconnectivity_forest_traits::Vertex>::iterator find_u = map.find((*it1).second);
        if(find_u == map.end())
            find_u = map.insert(std::make_pair((*it1).second, Disconnectivity_forest_traits::add_new_leaf((*it1).second, (*it1).first, forest))).first;

        this->m_cc_sizes.push_back(std::distance(Disconnectivity_forest_traits::leaves(forest).first,
                                   Disconnectivity_forest_traits::leaves(forest).second));

        if(verbose)
            ++(*show_progress);
    }

    if(verbose)
    {
        out << "Merging the connected components..." << std::endl;
        delete show_progress;
        show_progress = new boost::progress_display(std::distance(begin2, end2), out);
    }
    for(InputIterator2 it2 = begin2; it2 != end2; it2++)
    {
        bool is_first_created = true;
        bool is_second_created = true;

        typename std::map<Index_type, typename Disconnectivity_forest_traits::Vertex>::iterator find_u = map.find((*it2).second.first);
        if(find_u == map.end())
            find_u = map.insert(std::make_pair((*it2).second.first, Disconnectivity_forest_traits::add_new_leaf((*it2).second.first, (*it2).first, forest))).first;
        else
            is_first_created = false;

        typename std::map<Index_type, typename Disconnectivity_forest_traits::Vertex>::iterator find_v = map.find((*it2).second.second);
        if(find_v == map.end())
            find_v = map.insert(std::make_pair((*it2).second.second, Disconnectivity_forest_traits::add_new_leaf((*it2).second.second, (*it2).first, forest))).first;
        else
            is_second_created = false;

        bool is_merging = Disconnectivity_forest_traits::connect_leaves(find_u->second, find_v->second, (*it2).first, forest).second;

        this->m_cc_sizes.push_back(std::distance(Disconnectivity_forest_traits::leaves(forest).first,
                                   Disconnectivity_forest_traits::leaves(forest).second));
        if(verbose)
            ++(*show_progress);

        if(is_first_created && is_second_created)
            this->m_creations++;
        else if(is_first_created || is_second_created)
            this->m_accretions++;
        else if(is_merging)
            this->m_merges++;
        else
            this->m_sterile_events++;
    }
}

template <class ModuleTraits>
void
T_Persistence_diagram_module<ModuleTraits>::
run(bool verbose, std::ostream& out)
{
    std::multimap<FT, Edge> filtered_edges;

    Disconnectivity_forest_traits::set_persistence_threshold(this->m_persistence_threshold, this->m_forest);

    if(this->m_mst_filter)
        this->filter_edges(this->m_sorted_edges.begin(), this->m_sorted_edges.end(), std::inserter(filtered_edges, filtered_edges.begin()));
    else
        std::copy(this->m_sorted_edges.begin(), this->m_sorted_edges.end(), std::inserter(filtered_edges, filtered_edges.begin()));

    if(this->m_superlevelset_mode)
    {
        this->run(this->m_sorted_vertices.rbegin(), this->m_sorted_vertices.rend(), filtered_edges.rbegin(), filtered_edges.rend(), this->m_forest, verbose, out);
    }
    else
    {
        this->run(this->m_sorted_vertices.begin(), this->m_sorted_vertices.end(), filtered_edges.begin(), filtered_edges.end(), this->m_forest, verbose, out);
    }

    //compute the pair of critical weights for each point, i.e when it appears, and when it is merged to , or accrecated.
    this->m_critical_weights.clear();
    for(typename boost::graph_traits<Disconnectivity_forest>::edge_iterator it = boost::edges(this->m_forest).first;
            it != boost::edges(this->m_forest).second; it++)
        if(boost::out_degree(boost::target(*it, this->m_forest), this->m_forest) == 0)
        {
            this->m_critical_weights.insert(std::make_pair(boost::source(*it, this->m_forest),
                                            std::make_pair(Disconnectivity_forest_traits::get_date(boost::target(*it, this->m_forest), this->m_forest),
                                                    Disconnectivity_forest_traits::get_date(boost::source(*it, this->m_forest), this->m_forest))));
        }

    if(!m_info_filename.empty())
        load_map();

}

template <class ModuleTraits>
bool
T_Persistence_diagram_module<ModuleTraits>::
is_runnable(void)const
{
    return !this->m_sorted_vertices.empty() || !this->m_sorted_edges.empty();
}

template <class ModuleTraits>
std::string
T_Persistence_diagram_module<ModuleTraits>::
get_name(void)const
{
    return "SBL::Modules::T_Persistence_diagram_module";
}

template <class ModuleTraits>
T_Persistence_diagram_module<ModuleTraits>*
T_Persistence_diagram_module<ModuleTraits>::
clone(void)const
{
    return new Self(*this);
}

template <class ModuleTraits>
void
T_Persistence_diagram_module<ModuleTraits>::
statistics(std::ostream& out)
{
    out << "-- " << Disconnectivity_forest_traits::get_number_of_connected_components(this->m_levelset, this->m_forest) << " connected components" << std::endl;
    out << "-- " << std::distance(Disconnectivity_forest_traits::leaves(this->m_forest).first,
                                  Disconnectivity_forest_traits::leaves(this->m_forest).second)
        << " persistent leaves" << std::endl;
    out << "-- Binary events classification: " << std::endl;
    out << "-- -- " << this->m_creations << " creations" << std::endl;
    out << "-- -- " << this->m_accretions << " accretions" << std::endl;
    out << "-- -- " << this->m_merges << " merges" << std::endl;
    out << "-- -- " << this->m_sterile_events << " sterile events" << std::endl;
    out << "-- Critical weights: " << std::endl;

    std::vector<FT> wcreations;
    std::vector<FT> wmerges;
    std::vector<FT> wdiff;
    for(typename std::map<typename Disconnectivity_forest_traits::Vertex, std::pair<FT, FT> >::const_iterator it = this->m_critical_weights.begin();
            it != this->m_critical_weights.end(); it++)
    {
        wcreations.push_back((*it).second.first);
        wmerges.push_back((*it).second.second);
        if(wcreations.back() > wmerges.back())
            wdiff.push_back(wcreations.back() - wmerges.back());
        else
            wdiff.push_back(wmerges.back() - wcreations.back());
    }

    std::sort(wcreations.begin(), wcreations.end());
    std::sort(wmerges.begin(), wmerges.end());
    std::sort(wdiff.begin(), wdiff.end());
    out << "-- -- creation weights (min / median / max): " << wcreations.front() << " " << wcreations[wcreations.size()/2] << " " << wcreations.back() << std::endl;
    out << "-- -- merge weights (min / median / max): " << wmerges.front() << " " << wmerges[wmerges.size()/2] << " " << wmerges.back() << std::endl;
    out << "-- -- differences (min / median / max): " << wdiff.front() << " " << wdiff[wdiff.size()/2] << " " << wdiff.back() << std::endl;


}

template <class ModuleTraits>
void T_Persistence_diagram_module<ModuleTraits>::
saveTree(const std::string& prefix)
{
  std::ofstream out((prefix + "_tree.txt").c_str());
  
  typename Disconnectivity_forest_traits::Vertex root;
  for(typename boost::graph_traits<typename Disconnectivity_forest_traits::Graph>::vertex_iterator it = boost::vertices(this->m_forest).first; it != boost::vertices(this->m_forest).second; it++)
    if(boost::in_degree(*it, this->m_forest) == 0) {
      root = *it;
    }
  
  recursive_saveTree(root,out);
  out << std::endl;
}

template <class ModuleTraits>
void T_Persistence_diagram_module<ModuleTraits>::
recursive_saveTree(typename Disconnectivity_forest_traits::Vertex node,std::ofstream & out)
{
  std::vector<typename Disconnectivity_forest_traits::Vertex> incident_vertices;
  Disconnectivity_forest_traits::incident_vertices(node, this->m_forest, std::back_inserter(incident_vertices));
  if(incident_vertices.empty()){//leaf : 0,id,bincolor
    Index_type idx = Disconnectivity_forest_traits::get_data(node, this->m_forest);
    out<<"0 "<<idx<<" "<<m_index_2_bincolor_size_list[idx].bincolor<<" ";
//    std::cout << "0 "<<idx<<" "<<m_index_2_bincolor_size_list[idx].bincolor<<" \n";
  }else
  {
      out << "1 ";
//         std::cout << "1 \n";
//       std::cout << "size: " << incident_vertices.size() << std::endl;
    for (unsigned i = 0; i < incident_vertices.size(); i++){
      recursive_saveTree(incident_vertices[i],out);
    }
  }   
      
}

template <class ModuleTraits>
void
T_Persistence_diagram_module<ModuleTraits>::
report(const std::string& prefix)
{

    std::vector<std::pair<FT, FT> > persistences;
    Disconnectivity_forest_traits::get_finite_persistence_intervals(this->m_forest, std::back_inserter(persistences));

    SBL::IO::Persistence_diagram_drawer_eps drawer;
    std::ofstream out((prefix + "_persistences.eps").c_str());
    drawer(persistences.begin(), persistences.end(), out);
    out.close();

    std::ofstream out2((prefix + "_persistences.txt").c_str());
    std::copy(persistences.begin(), persistences.end(),std::ostream_iterator<std::pair<FT, FT> >(out2, "\n"));
    out2.close();

    std::ofstream out3((prefix + "_beta0_evolution.txt").c_str());
    std::copy(this->m_cc_sizes.begin(), this->m_cc_sizes.end(),std::ostream_iterator<unsigned>(out3, "\n"));
    out3.close();

    //report the disconnectivity forest
    std::ofstream out4((prefix + "_disconnectivity_forest.eps").c_str());
    Simplified_graph G;
    std::vector<typename Disconnectivity_forest_traits::Vertex> vertices_map;
    Disconnectivity_forest_traits::copy(this->m_forest, G, 0, std::back_inserter(vertices_map));

    Disconnectivity_forest_embedder embedder(G);
    Disconnectivity_forest_drawer drawer_dt(embedder, out4);
    for(typename boost::graph_traits<Simplified_graph>::edge_iterator it = boost::edges(G).first; it != boost::edges(G).second; it++)
        drawer_dt(boost::source(*it, G), boost::target(*it, G), G);

    //first I need to compute the maximum size of a box
#if 0    
    double maxSize=0;
    //double totalSize=0;
    for(typename boost::graph_traits<Graph>::vertex_iterator it = boost::vertices(G).first; it != boost::vertices(G).second; it++)
        if(boost::out_degree(*it, G) == 0) {
            Index_type idx = Disconnectivity_forest_traits::get_data(vertices_map[*it], this->m_forest);
            double size;
            double dummy;
            drawer_dt.getSizeAndP(m_index_2_bincolor_size_list,idx,size,dummy);
            //totalSize+=size;
            maxSize = std::max(maxSize,size);
        }
    //maxSize*=totalSize; //normalize max size (totalSize<=1)
#else
  double maxSize=-log2(std::min(theta0,1-theta0)) ;
    
#endif 


    //draw the info associated to the leaves only
    for(typename boost::graph_traits<Graph>::vertex_iterator it = boost::vertices(G).first; it != boost::vertices(G).second; it++)
        if(boost::out_degree(*it, G) == 0) {
            Index_type idx = Disconnectivity_forest_traits::get_data(vertices_map[*it], this->m_forest);
            drawer_dt(*it, m_index_2_bincolor_size_list,idx,maxSize);
        }

    out4.close();

    std::ofstream out5((prefix + "_connected_components.txt").c_str());
    for(typename Disconnectivity_forest_traits::Anchors_iterator it = Disconnectivity_forest_traits::anchors(this->m_levelset, this->m_forest).first; it != Disconnectivity_forest_traits::anchors(this->m_levelset, this->m_forest).second; it++)
        for(typename Disconnectivity_forest_traits::Connected_component_iterator jt = Disconnectivity_forest_traits::connected_component(this->m_levelset, *it, this->m_forest).first; jt != Disconnectivity_forest_traits::connected_component(this->m_levelset, *it, this->m_forest).second; jt++)
            out5 << Disconnectivity_forest_traits::get_data(*jt, this->m_forest) << " " << Disconnectivity_forest_traits::get_data(*it, this->m_forest) << std::endl;

    out5.close();
    
    saveTree(prefix);

}

template <class ModuleTraits>
void
T_Persistence_diagram_module<ModuleTraits>::load_map() {
    std::ifstream myReadFile;
    myReadFile.open(m_info_filename.c_str());
    Index_type i;
    BinColor c;
    InfoSize s;

    theta0=0;
    if (myReadFile.is_open()) {
        while (myReadFile >> i >> c >> s) {
            BincolorSizeIndexlist bc;
            bc.bincolor = c;
            theta0 += c;
            //size will be overwritten after, according to the cc to which it belongs
            bc.size = (s>0?s:0);
            
            m_index_2_bincolor_size_list[i] = bc;
        }
    }
    myReadFile.close();

    double n = m_index_2_bincolor_size_list.size();
    theta0 /= n;

    //build list of gathered points in each leaf
    for(typename Disconnectivity_forest_traits::Leaves_iterator it = Disconnectivity_forest_traits::leaves(this->m_forest).first; it != Disconnectivity_forest_traits::leaves(this->m_forest).second; it++) {
        std::vector<Graph_vertex> gathered;
        Disconnectivity_forest_traits::get_leaves_gathered_with(*it,this->m_forest,std::back_inserter(gathered));
        Index_type ind= Disconnectivity_forest_traits::get_data(*it,this->m_forest);
        for(typename std::vector<Graph_vertex>::iterator itg=gathered.begin(); itg!=gathered.end(); itg++)
            m_index_2_bincolor_size_list[ind].indexlist.push_back(Disconnectivity_forest_traits::get_data(*itg,this->m_forest));
    }

    if(m_cc_prob_estimation) {

//         std::set<Graph_vertex> vertices;
        //compute proportions and KL for each cc and save it in the size corresponding to each index contained in the cc
        for(typename Disconnectivity_forest_traits::Anchors_iterator it = Disconnectivity_forest_traits::anchors(this->m_levelset, this->m_forest).first; it != Disconnectivity_forest_traits::anchors(this->m_levelset, this->m_forest).second; it++) {
            double condTheta = 0;
            size_type n_of_cc = 0; 
//	    std::cout << "TESTING" << std::endl;
            for(typename Disconnectivity_forest_traits::Connected_component_iterator jt = Disconnectivity_forest_traits::connected_component(this->m_levelset, *it, this->m_forest).first; jt != Disconnectivity_forest_traits::connected_component(this->m_levelset, *it, this->m_forest).second; jt++) {
                Index_type ind = Disconnectivity_forest_traits::get_data(*jt, this->m_forest);
                condTheta += m_index_2_bincolor_size_list[ind].bincolor;
                n_of_cc++;
//                 if(vertices.find(*jt) != vertices.end())
//                       std::cout <<  "WARNING 1: duplicated vertex !!!"<< std::endl;
//                 vertices.insert(*jt);
            }
// 	    std::cout << "TESTING: " << n_of_cc << std::endl;
//             for(typename Disconnectivity_forest_traits::Leaves_iterator jt = Disconnectivity_forest_traits::leaves(this->m_forest).first; jt != Disconnectivity_forest_traits::leaves(this->m_forest).second; jt++) {
//               if(vertices.find(*jt) == vertices.end())
//                 std::cout <<  "Not in cc: " << Disconnectivity_forest_traits::get_data(*jt,this->m_forest) << std::endl;
//             }
            //normalize condTheta

            condTheta /= n_of_cc;
            
            double KL_of_the_cc = (n_of_cc / n) * (  (condTheta>0?condTheta * (log2(condTheta)-log2(theta0)):0) + 
                                                     ((1-condTheta)>0?(1-condTheta) *  (log2(1-condTheta)-log2(1-theta0)):0) 
                                                  );

            //now assign it to every index of the cc as size
            for(typename Disconnectivity_forest_traits::Connected_component_iterator jt = Disconnectivity_forest_traits::connected_component(this->m_levelset, *it, this->m_forest).first; jt != Disconnectivity_forest_traits::connected_component(this->m_levelset, *it, this->m_forest).second; jt++) {
                Index_type ind = Disconnectivity_forest_traits::get_data(*jt, this->m_forest);
                m_index_2_bincolor_size_list[ind].size = KL_of_the_cc;
                
            }


        }
    }

}


}//end namespace Modules

}//end namespace SBL

#endif
