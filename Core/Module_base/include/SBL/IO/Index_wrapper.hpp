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
#ifndef _SBL_IO_INDEX_WRAPPER_HPP_
#define _SBL_IO_INDEX_WRAPPER_HPP_


#ifndef _STL_IOSTREAM_
#define _STL_IOSTREAM_
#include <iostream>
#endif

#ifndef _BOOST_SERIALIZATION_SPLIT_MEMBER_HPP_
#define _BOOST_SERIALIZATION_SPLIT_MEMBER_HPP_
#include <boost/serialization/split_member.hpp>
#endif

#ifndef _BOOST_SERIALIZATION_UTILITY_HPP_
#define _BOOST_SERIALIZATION_UTILITY_HPP_
#include <boost/serialization/utility.hpp>
#endif

#ifndef _BOOST_SERIALIZATION_VERSION_HPP_
#define _BOOST_SERIALIZATION_VERSION_HPP_
#include <boost/serialization/version.hpp>
#endif

#ifndef _BOOST_SERIALIZATION_NVP_HPP_
#define _BOOST_SERIALIZATION_NVP_HPP_
#include <boost/serialization/nvp.hpp>
#endif

#ifndef _BOOST_GRAPH_GRAPH_TRAITS_HPP_
#define _BOOST_GRAPH_GRAPH_TRAITS_HPP_
#include <boost/graph/graph_traits.hpp>
#endif

#ifndef _BOOST_GRAPH_ADJACENCY_LIST_HPP_
#define _BOOST_GRAPH_ADJACENCY_LIST_HPP_
#include <boost/graph/adjacency_list.hpp>
#endif

namespace SBL
{ 

  namespace IO
  { 

    //List of classes
    template <class IndexType, class PrintedIndexType> class T_Index_wrapper;
    
    /**
       \sbl_add_package_main_class{Module_base, T_Index_wrapper,
       Wrapper for indices where the IO dumping may be different from the index itself.,

       \details Wrapper for indices where the IO dumping may be different from the index itself

       \tparam IndexType type of the index (long unsigned by default).

       \tparam PrintedIndexType type of the printed index (long unsigned by default).
       }
    */
    template <class IndexType = std::size_t, class PrintedIndexType = std::size_t>
    class T_Index_wrapper
    {

      //Types

    public:

      typedef T_Index_wrapper<IndexType, PrintedIndexType>  Self;

      typedef IndexType                                     Index_type;

      typedef PrintedIndexType                              Printed_index_type;

      //!\name Attributes
      //! @{

    private:

      Index_type m_index;

    private:
      
      static bool s_is_starting_at_1;
      
      //! @}
      //!\name Constructors
      //! @{

    public:

      inline T_Index_wrapper(void);

      inline T_Index_wrapper(const Self& other);

      inline T_Index_wrapper(const Index_type& index);

      inline Self& operator=(const Index_type& index);
      
      //! @}
      //!\name Accessors
      //! @{

    public:

      inline const Index_type& index(void)const;

      inline Index_type& index(void);

      inline Printed_index_type printed_index(void)const;

      static inline Index_type to_index(const Printed_index_type& i);

      static inline Printed_index_type to_printed_index(const Index_type& i);

      static inline bool& is_starting_at_1(void);
      
      //! @}
      //!\name I/O
      //! @{

    public:

      friend class boost::serialization::access;

      template <class Archive>
      inline void save(Archive& ar, const unsigned BOOST_PFTO int version)const;

      template <class Archive>
      inline void load(Archive& ar, const unsigned BOOST_PFTO int version);
      
      BOOST_SERIALIZATION_SPLIT_MEMBER()
      
      //! @}

    };//end class T_Index_wrapper

    //Implementation

    template <class IndexType, class PrintedIndexType>
    bool T_Index_wrapper<IndexType, PrintedIndexType>::s_is_starting_at_1 = false;
    
    template <class IndexType, class PrintedIndexType>
    T_Index_wrapper<IndexType, PrintedIndexType>::T_Index_wrapper(void)
      : m_index()
    {
    }
    
    template <class IndexType, class PrintedIndexType>
    T_Index_wrapper<IndexType, PrintedIndexType>::T_Index_wrapper(const Self& other)
      : m_index(other.m_index)
    {
    }
    
    template <class IndexType, class PrintedIndexType>
    T_Index_wrapper<IndexType, PrintedIndexType>::T_Index_wrapper(const Index_type& index)
      : m_index(index)
    {
    }
    

    template <class IndexType, class PrintedIndexType>
    T_Index_wrapper<IndexType, PrintedIndexType>&
    T_Index_wrapper<IndexType, PrintedIndexType>::operator=(const Index_type& index)
    {
      this->m_index = index;
      return *this;
    }
    
    template <class IndexType, class PrintedIndexType>
    const typename T_Index_wrapper<IndexType, PrintedIndexType>::Index_type&
    T_Index_wrapper<IndexType, PrintedIndexType>::index(void)const
    {
      return this->m_index;
    }
    
    template <class IndexType, class PrintedIndexType>
    typename T_Index_wrapper<IndexType, PrintedIndexType>::Index_type&
    T_Index_wrapper<IndexType, PrintedIndexType>::index(void)
    {
      return this->m_index;
    }
    
    template <class IndexType, class PrintedIndexType>
    typename T_Index_wrapper<IndexType, PrintedIndexType>::Printed_index_type
    T_Index_wrapper<IndexType, PrintedIndexType>::printed_index(void)const
    {
      return Self::to_printed_index(this->m_index);
    }
    
    template <class IndexType, class PrintedIndexType>
    IndexType
    T_Index_wrapper<IndexType, PrintedIndexType>::
    to_index(const PrintedIndexType& i)
    {
      if(Self::is_starting_at_1())
	return i - 1;
      else
	return i;
    }
    
    template <class IndexType, class PrintedIndexType>
    PrintedIndexType
    T_Index_wrapper<IndexType, PrintedIndexType>::
    to_printed_index(const IndexType& i)
    {
      if(Self::is_starting_at_1())
	return i + 1;
      else
	return i;
    }
    
    template <class IndexType, class PrintedIndexType>
    bool&
    T_Index_wrapper<IndexType, PrintedIndexType>::
    is_starting_at_1(void)
    {
      return Self::s_is_starting_at_1;
    }
    
    template <class IndexType, class PrintedIndexType>
    template <class Archive>
    void
    T_Index_wrapper<IndexType, PrintedIndexType>::save(Archive& ar, const unsigned BOOST_PFTO int version)const
    {
      Printed_index_type i = this->printed_index();
      ar & boost::serialization::make_nvp("index", this->m_index);
      ar & boost::serialization::make_nvp("printed_index", i);
    }
    
    template <class IndexType, class PrintedIndexType>
    template <class Archive>
    void
    T_Index_wrapper<IndexType, PrintedIndexType>::load(Archive& ar, const unsigned BOOST_PFTO int version)
    {
      Printed_index_type i;
      ar & boost::serialization::make_nvp("index", this->m_index);
      ar & boost::serialization::make_nvp("printed_index", i);
    }

  }

}

//Functionalities for printing / loading those indices with standard stream operators

namespace std
{
    
  template <class IndexType, class PrintedIndexType>
  std::ostream& operator<<(std::ostream& out, const SBL::IO::T_Index_wrapper<IndexType, PrintedIndexType>& index)
  {
    out << index.printed_index();
    return out;
  }
    
  template <class IndexType, class PrintedIndexType>
  std::istream& operator>>(std::istream& in, SBL::IO::T_Index_wrapper<IndexType, PrintedIndexType>& index)
  {
    typename SBL::IO::T_Index_wrapper<IndexType, PrintedIndexType>::Printed_index_type i;
    in >> i;
    index.index() =  SBL::IO::T_Index_wrapper<IndexType, PrintedIndexType>::to_index(i);
    return in;
  }

}

//Functionalities for using those indices with boost graph

namespace boost
{
  template <class Graph, class IndexType, class PrintedIndexType>
  std::pair<typename boost::graph_traits<Graph>::edge_descriptor, bool>
  edge(const SBL::IO::T_Index_wrapper<IndexType, PrintedIndexType>& u, const SBL::IO::T_Index_wrapper<IndexType, PrintedIndexType>& v, Graph& G)
  {
    return boost::edge(u.index(), v.index(), G);
  }
  template <class Graph, class IndexType, class PrintedIndexType>
  std::pair<typename boost::graph_traits<Graph>::out_edge_iterator, typename boost::graph_traits<Graph>::out_edge_iterator>
  out_edges(const SBL::IO::T_Index_wrapper<IndexType, PrintedIndexType>& u, Graph& G)
  {
    return boost::out_edges(u.index(), G);
  }
  template <class Graph, class IndexType, class PrintedIndexType>
  std::size_t
  out_degree(const SBL::IO::T_Index_wrapper<IndexType, PrintedIndexType>& u, Graph& G)
  {
    return boost::out_degree(u.index(), G);
  }
}



#endif
