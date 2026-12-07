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
#ifndef _SBL_CADS_UNION_FIND_HPP_
#define _SBL_CADS_UNION_FIND_HPP_

/**
   \file Union_find.hpp
   \brief Generic Union-Find data structure.
   \author Frederic Cazals and Tom Dreyfus
   \details
   <b>Namespace</b>: CADS\n

   <b>Dependency level</b>: 0\n
 
   <b>Dependency list</b> : None\n
 
   <b>External Dependency list</b> : None
*/

#ifndef _STL_STACK_
#define _STL_STACK_
#include <stack>
#endif

#ifndef _STL_LIST_
#define _STL_LIST_
#include <list>
#endif

#ifndef _STL_VECTOR_
#define _STL_VECTOR_
#include <vector>
#endif

#ifndef _STL_ASSERT_H_
#define _STL_ASSERT_H_
#include <assert.h>
#endif

#ifndef _STL_MAP_
#define _STL_MAP_
#include <map>
#endif

#ifndef _STDLIB_H_
#define _STDLIB_H_
#include <stdlib.h> 
#endif

#ifndef _SBL_CADS_CONTAINER_OF_CONTAINERS_ITERATOR_HPP_
#include <SBL/CADS/Container_of_containers_iterator.hpp>
#endif

namespace SBL
{

  namespace CADS
  {

    //List of classes
    class Union_find_vertex_data_structure_base;
    template <class T>                 class T_Union_find_vertex_data_structure_contains;
    template <class T>                 class T_Union_find_vertex_data_structure_specializes;
    template <class T, class VertexDS, 
	      bool InternalVertexTag>  class T_Union_find_base;
    class Union_find_default;
    template <class T>                 class T_Union_find_contains;
    template <class T>                 class T_Union_find_contains_with_map;
    template <class T>                 class T_Union_find_specializes;

    /**
       \sbl_add_package_internal_class{Union_find,
       \class Union_find_vertex_data_structure_base
     
       \brief Base representation of a vertex in the Union-Find data structure.

       \details It defines in particular an index used in Union-Find for
       identifying this vertex. 
       }
    */
    class Union_find_vertex_data_structure_base
    {

      //Types

    public:

      typedef Union_find_vertex_data_structure_base Self;

      //! Index type representing a vertex in the Union-Find data structure.
      typedef std::size_t                           UF_index_type;

      //! The Union-Find data structure needs to access the index.
      template <class T, class Vertex, bool InternalVertexTag> 
      friend class T_Union_find_base;
    
      //! \name Attributes
      //! @{

    private:

      //! Union-Find index.
      UF_index_type        m_uf_index;

      //! Check that the index of the vertex has been initialized.
      bool                 m_is_initialized;

      //! @}
      //! \name Constructors
      //! @{

    public:

      //! Default constructor if uninitalized index.
      inline Union_find_vertex_data_structure_base(void);
    
      //! @}
      //! \name Accessors
      //! @{

    public:

      //! \brief check that the index of the vertex has been initialized
      inline bool is_valid_union_find_index(void)const;

      //! \brief Access to the Union-Find index.
      //! \pre The index is valid.
      inline UF_index_type get_union_find_index(void)const;
    
      //! @}
      //! \name Modifiers
      //! @{

    private:

      //! \brief Set the index used by the Union-Find algorithm.
      //! \details This method should be called only by the Union-Find
      //! data structure when inserting a new vertex.
      //! \pre index is valid.
      inline void set_union_find_index(UF_index_type index);
    
      //! @}
      //! \name Comparators
      //! @{

    public:

      //! Less operator comparing the vertices by order of insertion in the Union-Find data structure.
      inline friend bool operator<(const Self& v_1, const Self& v_2)
      {
	return v_1.get_union_find_index() < v_2.get_union_find_index();
      }

      //! Equal operator comparing the vertices by order of insertion in the Union-Find data structure.
      inline friend bool operator==(const Self& v_1, const Self& v_2)
      {
	return v_1.get_union_find_index() == v_2.get_union_find_index();
      }

      //! @}
    
    };//end class Union_find_vertex_data_structure_base

    /**
       \sbl_add_package_internal_class{Union_find,

       \class T_Union_find_vertex_data_structure_contains
     
       \brief Representation of a vertex in the Union-Find data structure containing a data.

       \details A copy of the data is created in the vertex. It is
       possible to use a reference or a pointer type for copying the
       reference or the pointer instead of the data itself.

       \tparam T Type of data. The type has to be default and copy constructible.
       }
    */
    template <class T>
    class T_Union_find_vertex_data_structure_contains : 
      public Union_find_vertex_data_structure_base
    {
    
    public:

      typedef T_Union_find_vertex_data_structure_contains<T>   Self;

      typedef Union_find_vertex_data_structure_base            Base;

      //! \name Attributes
      //! @{

    private:

      //! The attached data
      T m_data;

      //! @}
      //! \name Constructors
      //! @{

    public:

      //! Constructs a default vertex with an empty attached data.
      inline T_Union_find_vertex_data_structure_contains(void);

      //! Constructs a default vertex with an attached data.
      inline T_Union_find_vertex_data_structure_contains(T data);

      //! @}
      //! \name Accessors
      //! @{

    public:

      //! Const access to the attached data.
      inline const T data(void)const;

      //! Access to the attached data.
      inline T data(void);

      //! @}
    
    };//end class T_Union_find_vertex_data_structure_contains

    /**
       \sbl_add_package_internal_class{Union_find,

       \class T_Union_find_vertex_data_structure_specializes
     
       \brief Representation of a vertex of the Union-Find data structure inheriting a data type.

       \details This is used when accessing the Union-Find Vertex
       representing a given data is required.

       \tparam T Type of data. The type has to be default constructible\, and cannot be a primitive type\, a pointer type or a reference type.

       }
    */
    template <class T>
    class T_Union_find_vertex_data_structure_specializes : 
      public T, public Union_find_vertex_data_structure_base
    {

    public:

      typedef T_Union_find_vertex_data_structure_specializes<T> Self;

      typedef T                                                 Base_1;

      typedef Union_find_vertex_data_structure_base             Base_2;

      //! \name Constructors
      //! @{

    public:

      //! Constructs a default vertex.
      inline T_Union_find_vertex_data_structure_specializes(void);
    
      //! @}
      //! \name Comparators
      //! @{

    public:

      //! Less operator comparing the vertices by order of insertion in the Union-Find data structure.
      inline friend bool operator<(const Self& v_1, const Self& v_2)
      {
	return (Base_2)v_1 < (Base_2)v_2;
      }

      //! Equal operator comparing the vertices by order of insertion in the Union-Find data structure.
      inline friend bool operator==(const Self& v_1, const Self& v_2)
      {
	return (Base_2)v_1 == (Base_2)v_2;
      }

      //! @}
    
    };//end class T_Union_find_vertex_data_structure_specializes

    /**
       \sbl_add_package_internal_class{Union_find,

       \class T_Union_find_base
     
       \brief Base class implementing the Union-Find data structure.
     
       \details
       @{
       The implemented functionnalities are:

       \li \b Accessors: accessing the vertices of the Union-Find structure
       and some statistics on the structure.

       \li \b Modifiers: adding a vertex to the Union-Find structure or
       clearing the structure related to the container of vertices.

       \li <b>Union-Find Operations</b>: the union and find operations.

       \li \b Algorithms: methods linking the vertices following different conditions.

       \li \b Leaders: methods related to the list of leaders of the Union-Find structure.

       \li <b>Independent Set Iterators</b>: iterators over the different independent sets in the Union-Find structure.

       \li \b Rewind: the possibility to rewind the Union-Find structure to
       a previous given state.

       \tparam T Type of data. It has to be default constructible.

       \tparam VertexDS Data structure of vertex in the Union-Find data structure.

       \tparam InternalVertexTag Boolean indicating if vertices are created internally or not.
       @}

       }
    */
    template <class T, class VertexDS, bool InternalVertexTag>
    class T_Union_find_base
    {

      //Types

    public:

      typedef T_Union_find_base<T, VertexDS, InternalVertexTag>  Self;

      //! \typedef Vertex
      //! \brief Representation of a Vertex in the Union-Find data structure.
      //! \details When a vertex v contains a data, it is accessible from the method v.data().
      typedef VertexDS                                           Vertex;

    private:

      //! Representation of the rank of a Union-Find Vertex.
      typedef unsigned                                           Rank;

      //! Representation of the container of all the Union-Find vertices.
      typedef std::vector<Vertex*>                               Vertex_vector;

      //! Representation of the rank of any Union-Find Vertex.
      typedef std::vector<Rank>                                  Rank_vector;

      //! Representation of the size of the independent set containing any Union-Find vertex.
      typedef std::vector<std::size_t>                           Size_vector;

      //! Representation of the leaders of the Union-Find data structure, and of the children of a Union-Find Vertex.
      typedef std::list<Vertex*>                                 Vertex_list;

      //! Representation of the set of children of all Union-Find vertices.
      typedef std::vector<Vertex_list*>                          Vertex_list_vector;

      //! Iterator type over the leaders or the children of a Union-Find Vertex.
      typedef typename Vertex_list::iterator                     Vertex_list_iterator;

      //! Representation of the leaders, or of all the Union-Find vertices as child of another Vertex.
      typedef std::vector<Vertex_list_iterator>                  Vertex_list_iterator_vector;

      //! Enumeration of the different Union-Find operations for the Rewind functionality.
      enum Operation_type {MAKE_SET_OPERATION, FIND_SET_OPERATION, UNION_SETS_OPERATION};

      //! Representation of a pair of vertices for the Rewind functionality.
      typedef std::pair<Vertex*, Vertex*>                        Vertex_pair;

      //! \brief Enriched representation of a type of Union-Find operation for the Rewind functionality.
      //! \details 
      //! For each operation, the boolean has a different signification:
      //! \li MAKE_SET_OPERATION: the boolean has no meaning.
      //! \li FIND_SET_OPERATION: the boolean has no meaning.
      //! \li UNION_SETS_OPERATION: the boolean indicates whether the rank of a Vertex was increased by the union_sets operation.
      typedef std::pair<Operation_type, bool>                    Operation_type_pair;

      //! \brief Enriched representation of a type of Union-Find operation for the Rewind functionality.
      //! \details For each operation, the Vertex pair has a different signification:
      //! \li MAKE_SET_OPERATION: the two vertices are identical and represents the inserted Vertex.
      //! \li FIND_SET_OPERATION: the find_set operation was performed
      //! over the first Vertex, while the second Vertex was the father
      //! of the first one before the find_set operation.
      //! \li UNION_SETS_OPERATION: the two vertices for which a union_set operation was performed.
      typedef std::pair<Operation_type_pair, Vertex_pair>        Operation_entry;

      //! Ordered representation of all the operations done in the Union-Find data structure.
      typedef std::stack<Operation_entry>                        Operation_stack;

      //! Iterator type over the descendants of a Union-Find Vertex.
      class Descendants_iterator;

      //! Iterator type over the independent set of a Union-Find Vertex.
      template <class Dummy>
      class T_Independent_set_iterator;

    public:

      //! Iterator type over all the leaders of the Union-Find data structure.
      typedef Vertex_list_iterator                               Leaders_iterator;

      //! Iterator type over the independent set of a Union-Find Vertex.
      typedef T_Independent_set_iterator<void>                   Independent_set_iterator;

      //! \name Attributes
      //! @{

    private:

      template <class TT> 
      friend class T_Union_find_contains_with_map;

      //! The Union-Find vertices: the Union-Find index of a Vertex is its position in this vector.
      Vertex_vector                         m_vertices;

      //! For each Union-Find Vertex, its father if any.
      Vertex_vector                         m_fathers;

      //! For each Union-Find Vertex, its rank.
      Rank_vector                           m_ranks;

      //! List of all the leaders of the Union-Find data structure.
      Vertex_list                           m_leaders;

      //! Const access to the iterator of a Vertex in the leaders list (for fast removing).
      Vertex_list_iterator_vector           m_leader_iterators;

      //! Const access to the size of the independent set of a Union-Find Vertex.
      Size_vector                           m_independent_set_size;

      //! For each Union-Find Vertex, the list of its children.
      Vertex_list_vector                    m_children;

      //! For each Union-Find Vertex, its representation as a child of its father.
      Vertex_list_iterator_vector           m_children_of;

      //! Ordered operations done in the Union-Find data structure.
      Operation_stack                       m_operation_stack;

      //! @}
      //! \name Constructors
      //! @{

    public:

      //! Constructs an empty Union-Find data structure.
      inline T_Union_find_base(void);

      //! If vertices are created internally, destroy them.
      inline ~T_Union_find_base(void);

      //! @}
      //! \name Accessors
      //! @{

    private:

      //! Access to the father of a Union-Find Vertex.
      inline Vertex* get_father(const Vertex* v);

      //! Const access to the father of a Union-Find Vertex.
      inline Vertex* get_father(const Vertex* v)const;

      //! Const access to the rank of a Union-Find Vertex.
      inline Rank get_rank(const Vertex* v)const;

    public:

      //! Number of vertices in the Union-Find data structure.
      inline std::size_t get_number_of_vertices(void)const;

      //! \brief Access to the ith inserted vertex in the Union-Find data structrure.
      //! \pre i < get_number_of_vertices().
      inline Vertex* operator[](std::size_t i);
    
      //! \brief Const access to the ith inserted vertex in the Union-Find data structrure.
      //! \pre i < get_number_of_vertices().
      inline const Vertex* operator[](std::size_t i)const;

      //! Check that there is no Vertex in the Union-Find data structure.
      inline bool is_empty(void)const;

      //! Check that v is a leader in the Union-Find data structure.
      inline bool is_leader(const Vertex* v)const;

      //! Check that v is in a singleton.
      inline bool is_singleton(const Vertex* v)const;

      //! @}
      //! \name Modifiers
      //! @{

    public:
  
      //! Separate all the vertices in the Union-Find data structure.
      inline void reset(void);
  
      //! Remove all the vertices in the Union-Find data structure.
      inline void clear(void);

    private:

      //! Increase by one the rank of the input Union-Find Vertex.
      inline void increase_rank(const Vertex* v);

      //! \brief Decrease by one the rank of the input Union-Find Vertex.
      //! \pre the rank of v is strictly positive.
      inline void decrease_rank(const Vertex* v);

      //! Set the input father Vertex, as the father of the input child Vertex.
      inline Vertex* set_father(Vertex* child, Vertex* father);

      //! \brief Remove the last inserted Vertex from the Union-Find data structure.
      //! \pre The Union-Find data structure is not empty.
      //! \pre The last inserted Union-Find Vertex is in a singleton.
      inline void pop_back(void);

      //! @}
      //! \name Union-Find Operations
      //! @{

    private:

      //! Reset v in the Union-Find data structure, making him alone.
      inline void reset_independent_set(Vertex* v);

      //! \brief Merge the different independent sets of u and v.
      //! \pre u and v belongs to different independent sets.
      //! \return The leader of the new independent set.
      inline Vertex* link_sets(Vertex* u, Vertex* v);

    public:

      inline Vertex* find_vertex(Vertex* v)const;

      //! \brief Create a new independent set with one default Vertex.
      //! \pre The InternalVertexTag tag is set to true.
      //! \return The new Vertex.
      inline Vertex* make_set(void);

      //! \brief Create a new independent set with one Vertex initialized with the input data.
      //! \pre The InternalVertexTag Tag is set to true.
      //! \return The new Vertex.
      inline Vertex* make_set(T data);

      //! \brief Create a new independent set with the input Vertex.
      //! \return The new Vertex.
      inline Vertex* make_set(Vertex* v);

      //! \brief Const find the leader of the independent set containing v.
      //! \details Contrarily to the non const method, there is no path compression.
      inline Vertex* const_find_set(Vertex* v)const;

      //! Find the leader of the independent set containing v.
      inline Vertex* find_set(Vertex* v);

      //! \brief Merge the (possibly different) independent sets containing u and v.
      //! \return The leader of the independent set containing u and v.
      inline Vertex* union_sets(Vertex* u, Vertex* v);

      //! @}
      //! \name Algorithms
      //! @{

    public:

      //! \brief  Reset the Union-Find data structure and union all the vertices that are in the same independent set related to a given comparator.
      //! \tparam UnionComparator Binary functor checking that two vertices are in the same independent set
      template <class UnionComparator> 
      inline void quadratic_union(const UnionComparator& comp = UnionComparator());
    
      //! \brief Reset the union-Find data structure and  union all the vertices that are in the same independent set related to the pairs of vertices in between [begin, end).
      //!
      //! \tparam InputIterator Iterator over a set of pairs of vertices.
      template <class InputIterator>
      inline void union_from_edges(InputIterator begin, InputIterator end);

      //! @}
      //! \name Leaders
      //! @{

      //Accessors

    public:

      //! Access to the number of independent sets in the Union-Find data structure.
      inline std::size_t get_number_of_independent_sets(void)const; 

      //! Access to the size of an independent set containing a Union-Find Vertex.
      inline std::size_t get_size_of_independent_set(const Vertex* v)const;  

      //Modifiers

    private:

      //! Increase the size of the independent set containing u by the size of the independent set containing v.
      inline void increase_independent_set_size(const Vertex* u, const Vertex* v);

      //! Decrease the size of the independent set containing u by the size of the independent set containing v.
      //! \pre the size of the independent set containing v is less than the size of the one containing u.
      inline void decrease_independent_set_size(const Vertex* u, const Vertex* v);

      //! Set v as the leader of its independent set, managing the different data structures linked to the leaders.
      inline void set_leader(Vertex* v);

      //! Remove v from the leader data structures when removing v from the Union-Find data structure.
      inline void pop_back_leader(void);

      //! Insert v into the leader data structures when inserting v into the Union-Find data structure.
      inline void push_back_leader(Vertex* v);

      //! Reset v in the leader data structures when reseting v in the Union-Find data structure.
      inline void reset_leaders(void);

      //Traversals

    public:

      //! Starts the set of leaders of the Union-Find data structure.
      inline Leaders_iterator leaders_begin(void);

      //! Ends the set of leaders of the Union-Find data structure.
      inline Leaders_iterator leaders_end(void);

      //! @}
      //! \name Independent Set Iterators
      //! @{

      //Modifiers

    private:

      //! Remove v from the children data structures when removing v from the Union-Find data structure.
      inline void pop_back_children(void);

      //! Insert v into the children data structures when inserting v into the Union-Find data structure.
      inline void push_back_children(Vertex* v);

      //! Reset v in the children data structures when reseting v in the Union-Find data structure.
      inline void reset_children(Vertex* v);

      //! \brief Add to the list of children of father the given child.
      //! \pre The father of child is the given father.
      //! \post The given child is correctly represented by an iterator in the list of child iterators.
      //! \post The number of children of the given father is increased by 1.
      inline void add_child(const Vertex* father, Vertex* child);

      //! \brief Remove from the list of children of father the given child.
      //! \pre The father of child is the given father.
      //! \pre The given child is correctly represented by an iterator in the list of chil iterators.
      //! \post The number of children of the given father is decreased by 1.
      inline void remove_child(const Vertex* father, const Vertex* child);

      //Traversals

    public:

      //! \brief Starts the independent set of vertices containing v.
      //! \pre v is a leader.
      inline Independent_set_iterator independent_set_begin(Vertex* v)const;
      
      //! \brief Ends the independent set of vertices containing v.
      //! \pre v is a leader.
      inline Independent_set_iterator independent_set_end(Vertex* v)const;

      //! @}
      //! \name Rewind
      //! @{

      //Modifiers

    private:

      //! Remove the last Union-Find operation from the stack.
      inline void pop_back_rewind(void);

      //! Record a make_set operation.
      inline void make_set_rewind(Vertex* v);

      //! Record a find_set operation. 
      //! \details Note that this operation has to effectively modify the Union-Find structure.
      inline void find_set_rewind(Vertex* child, Vertex* father);

      //! Record a union_sets operation. 
      //! \details Note that this operation has to effectively modify the Union-Find structure.
      inline void union_sets_rewind(Vertex* u, Vertex* v, Vertex* leader, bool have_same_rank);

      //! Reset the stack of operations by filling it only with make_set operations.
      inline void reset_rewind(void);

      //Operations

    private:

      //! If the last operation was a make_set, rewind the Union-Find data structure before the insertion of v.
      inline void rewind_make_set(Vertex* v);

      //! \brief If the last operation was a find_set, rewind the Union-Find data structure before the find_set operation.
      //! \details Note that after a find_set operation, the new father of v is a leader.
      //! \pre v is not a leader.
      //! \pre The father of v is a leader.
      //! \pre The old father is not the actual father of v.
      inline void rewind_find_set(Vertex* v, Vertex* old_father);

      //! \brief If the last operation was a find_set, rewind the Union-Find data structure before u and v were in the same independent set.
      //! \details The tag is_increased_rank indicates whether the rank of u was increased during the union_set operation.
      //! \pre u and v are different, and u is a leader.
      inline void rewind_union_sets(Vertex* u, Vertex* v, bool is_increased_rank);

      //! \brief Rewind the Union-Find data structure by one operation.
      //! \pre There is at least one operation in the stack.
      inline Operation_type rewind(void);

    public:

      //!  \brief Rewind the Union-Find data structure before the last inserted Vertex.
      //! \details It pops the stack until an insertion is found, and
      //! undo all operations encountered.
      inline void rewind_to_last_make_set(void);

      //!  \brief Rewind the Union-Find data structure before v was inserted.
      //! \details It does a rewind_to_last_make_set() until v is
      //! removed from the union-Find structure.
      //! Note that v is not valid anymore after this operation.
      inline void rewind_before_make_set(Vertex* v);

      //! \brief Rewind the Union-Find data structure before the last union of distinct independent sets.
      //! \details It pops the stack until an
      //! union is found, and undo all operations encountered.
      inline void rewind_to_last_union_sets(void);

      //!  \brief Rewind the Union-Find data structure before u and v were in the same independent set.
      //! \details It does a rewind_to_last_union_sets() until u and v are
      //! not in the same independent set.
      inline void rewind_before_union_sets(Vertex* u, Vertex* v);

      //! @}

    };//end class T_Union_find_base

    /**
       \sbl_add_package_main_class{Union_find,Union_find_default,
       Default Union-Find data structure with no data attached to the vertices., 
       \details Default Union-Find data structure with no data attached to the vertices.
       }
    */
    class Union_find_default : 
      public T_Union_find_base<bool, Union_find_vertex_data_structure_base, true>
    {

    public:

      typedef Union_find_default Self;

      typedef T_Union_find_base<bool, Union_find_vertex_data_structure_base, true> Base;

      //! \copydoc CADS::T_Union_find_base::Vertex
      typedef Union_find_vertex_data_structure_base                                Vertex;
    
      //! \name Union-Find Operations
      //! @{
    
    public:

      //! Return the vertex itself
      using Base::find_vertex;

      inline Vertex* make_set(bool data);

      //! \copydoc CADS::T_Union_find_base::make_set(void) 
      inline Vertex* make_set(void);

      //! Creation of a set with a vertex created outside.
      inline Vertex* make_set(Vertex* v);

      //! \copydoc CADS::T_Union_find_base::find_set(Vertex* u) 
      inline Vertex* find_set(Vertex* u);

      //! \copydoc CADS::T_Union_find_base::union_sets(Vertex* u, Vertex* v) 
      inline Vertex* union_sets(Vertex* u, Vertex* v);

      //! @}

    };//end class Union_find_default

    /**
       \sbl_add_package_main_class{Union_find,T_Union_find_contains,
       Union-Find data structure where the vertices contains a data., 
       \details Union-Find data structure where the vertices contains a data.
       }
    */
    template <class T>
    class T_Union_find_contains : 
      public T_Union_find_base<T, T_Union_find_vertex_data_structure_contains<T>, true>
    {

    public:

      typedef T_Union_find_contains<T> Self;

      typedef T_Union_find_base<T, T_Union_find_vertex_data_structure_contains<T>, true> Base;

      //! \copydoc CADS::T_Union_find_base::Vertex
      typedef T_Union_find_vertex_data_structure_contains<T>                             Vertex;
    
      //! \name Union-Find Operations
      //! @{

    private:

      //! Forbids the creation of a default set.
      inline Vertex* make_set(void);

      //! Forbids the creation of a set with an existing vertex.
      inline Vertex* make_set(Vertex* v);

    public:

      //! Return the vertex itself
      using Base::find_vertex;

      //! \copydoc CADS::T_Union_find_base::make_set(T data)
      inline Vertex* make_set(T data);

      //! \copydoc CADS::T_Union_find_base::find_set(Vertex* u) 
      inline Vertex* find_set(Vertex* u);

      //! \copydoc CADS::T_Union_find_base::union_sets(Vertex* u, Vertex* v) 
      inline Vertex* union_sets(Vertex* u, Vertex* v);

      //! @}

    };//end class T_Union_find_contains

    /**
       \sbl_add_package_main_class{Union_find, T_Union_find_contains_with_map,
       Union-Find data structure where the vertices contains a data.,
       \details The data has to be comparable with the less operator
       }
    */
    template <class T>
    class T_Union_find_contains_with_map : 
      public T_Union_find_base<T, T_Union_find_vertex_data_structure_contains<T>, true>
    {

    public:

      typedef T_Union_find_contains_with_map<T>                  Self;

      typedef T_Union_find_base
      <T, T_Union_find_vertex_data_structure_contains<T>, true>  Base;

      //! \copybrief CADS::T_Union_find_base::Vertex
      typedef  T_Union_find_vertex_data_structure_contains<T>    Vertex;

      //! \copydoc CADS::T_Union_find_base::Independent_set_iterator
      typedef typename Base::Independent_set_iterator            Independent_set_iterator;

      //! \copydoc CADS::T_Union_find_base::Leaders_iterator
      typedef typename Base::Leaders_iterator                    Leaders_iterator;

    private:

      //! Map the data to the vertices in Union-Find.
      typedef std::map<T, Vertex*>                       Data_to_vertex_map;

      //! Iterator over the map from the data to the vertices in Union-Find.
      typedef typename Data_to_vertex_map::iterator       Data_to_vertex_map_iterator;

      //! Const iterator over the map from the data to the vertices in Union-Find.
      typedef typename Data_to_vertex_map::const_iterator Data_to_vertex_map_const_iterator;

      //! \name Attributes
      //! @{

    private:

      //! Map the data to the vertices.
      Data_to_vertex_map m_data_to_vertices;

      //! @}
      //! \name Accessors
      //! @{

    public:

      //! \copydoc CADS::T_Union_find_base::get_number_of_vertices
      inline std::size_t get_number_of_vertices(void)const;

      //! \copydoc CADS::T_Union_find_base::operator[](std::size_t i)
      inline Vertex* operator[](std::size_t i);
    
      //! \copydoc CADS::T_Union_find_base::operator[](std::size_t i)const
      inline const Vertex* operator[](std::size_t i)const;

      //! \copydoc CADS::T_Union_find_base::is_empty
      inline bool is_empty(void)const;

      //! Return the vertex itself
      using Base::find_vertex;

      //! Return the vertex associated to the given data, or return 0 if not found.
      inline Vertex* find_vertex(T data)const;

      //! \copydoc CADS::T_Union_find_base::is_leader
      inline bool is_leader(const Vertex* v)const;

      //! \copydoc CADS::T_Union_find_base::is_leader
      inline bool is_leader(T data)const;

      //! \copydoc CADS::T_Union_find_base::is_singleton
      inline bool is_singleton(const Vertex* v)const;

      //! \copydoc CADS::T_Union_find_base::is_singleton
      inline bool is_singleton(T data)const;

      //! @}
      //! \name Modifiers
      //! @{

    public:

      //! \copydoc CADS::T_Union_find_base::reset
      inline void reset(void);

      //! \copydoc CADS::T_Union_find_base::clear
      inline void clear(void);

      //! @}
      //! \name Union-Find Operations
      //! @{

    private:

      //! Forbids the creation of a default set.
      inline Vertex* make_set(void);

      //! Forbids the creation of a set with an existing vertex.
      inline Vertex* make_set(Vertex* v);

    public:

      //! \copydoc CADS::T_Union_find_base::make_set(T data)
      //! Note that if the data already exists, no new vertex is created, and the existing vertex is returned instead.
      inline Vertex* make_set(T data);

      //! \copydoc CADS::T_Union_find_base::find_set
      inline Vertex* find_set(Vertex* u);

      //! \copydoc CADS::T_Union_find_base::find_set
      inline Vertex* find_set(T data);

      //! \copydoc CADS::T_Union_find_base::union_sets
      inline Vertex* union_sets(Vertex* u, Vertex* v);

      //! \copydoc CADS::T_Union_find_base::union_sets
      inline Vertex* union_sets(T data_1, T data_2);

      //! @}
      //! \name Leaders
      //! @{

    public:

      //! \copydoc CADS::T_Union_find_base::get_number_of_independent_sets
      inline std::size_t get_number_of_independent_sets(void)const; 

      //! \copydoc CADS::T_Union_find_base::get_size_of_independent_set
      inline std::size_t get_size_of_independent_set(const Vertex* v)const;

      //! \copydoc CADS::T_Union_find_base::get_size_of_independent_set
      inline std::size_t get_size_of_independent_set(T data)const;

      //! \copydoc CADS::T_Union_find_base::leaders_begin
      inline Leaders_iterator leaders_begin(void);

      //! \copydoc CADS::T_Union_find_base::leaders_end
      inline Leaders_iterator leaders_end(void);

      //! @}
      //! \name Independent Set Iterators
      //! @{

    public:

      //! \copydoc CADS::T_Union_find_base::independent_set_begin
      inline Independent_set_iterator independent_set_begin(Vertex* u)const;

      //! \copydoc CADS::T_Union_find_base::independent_set_begin
      inline Independent_set_iterator independent_set_begin(T data)const;

      //! \copydoc CADS::T_Union_find_base::independent_set_end
      inline Independent_set_iterator independent_set_end(Vertex* u)const;
      
      //! \copydoc CADS::T_Union_find_base::independent_set_end
      inline Independent_set_iterator independent_set_end(T data)const;

      //! @}
      //! \name Rewind
      //! @{

    public:

      //! \copydoc CADS::T_Union_find_base::rewind_to_last_make_set
      inline void rewind_to_last_make_set(void);

      //! \copydoc CADS::T_Union_find_base::rewind_before_make_set
      inline void rewind_before_make_set(Vertex* v);

      //! \copydoc CADS::T_Union_find_base::rewind_before_make_set
      inline void rewind_before_make_set(T data);

      //! \copydoc CADS::T_Union_find_base::rewind_to_last_union_sets
      inline void rewind_to_last_union_sets(void);

      //! \copydoc CADS::T_Union_find_base::rewind_before_union_sets
      inline void rewind_before_union_sets(Vertex* u, Vertex* v);

      //! \copydoc CADS::T_Union_find_base::rewind_before_union_sets
      inline void rewind_before_union_sets(T data_1, T data_2);

      //! @}

    };//end class T_Union_find_contains_with_map


    /**
       \sbl_add_package_main_class{Union_find, T_Union_find_specializes, 
       Union-Find data structure where the vertices inherit from a data type., 
       \details Union-Find data structure where the vertices inherit from a data type.
       }
    */
    template <class T>
    class T_Union_find_specializes : 
      public T_Union_find_base<T, T_Union_find_vertex_data_structure_specializes<T>, false>
    {

    public:

      typedef T_Union_find_specializes<T> Self;

      typedef T_Union_find_base<T, T_Union_find_vertex_data_structure_specializes<T>, false> Base;

      //! \copydoc CADS::T_Union_find_base::Vertex
      typedef T_Union_find_vertex_data_structure_specializes<T>                              Vertex;
    
      //! \name Union-Find Operations
      //! @{

    private:

      //! Forbids the creation of a default set.
      inline Vertex* make_set(void);

      //! Forbids the creation of a set from data.
      inline Vertex* make_set(T data);

    public:

      //! Return the vertex itself
      using Base::find_vertex;

      //! \copydoc CADS::T_Union_find_base::make_set(T data)
      inline Vertex* make_set(Vertex* v);

      //! \copydoc CADS::T_Union_find_base::find_set(Vertex* u) 
      inline Vertex* find_set(Vertex* u);

      //! \copydoc CADS::T_Union_find_base::union_sets(Vertex* u, Vertex* v) 
      inline Vertex* union_sets(Vertex* u, Vertex* v);

      //! @}

    };//end class T_Union_find_specializes

    // Implementation

    Union_find_vertex_data_structure_base::
    Union_find_vertex_data_structure_base(void)
      : m_uf_index(0),
	    m_is_initialized(false)
    {
    }

    bool
    Union_find_vertex_data_structure_base::is_valid_union_find_index(void)const
    {
      return this->m_is_initialized;
    }


    Union_find_vertex_data_structure_base::UF_index_type
    Union_find_vertex_data_structure_base::get_union_find_index(void)const
    {
      assert(this->is_valid_union_find_index());
      return this->m_uf_index;
    }

    void
    Union_find_vertex_data_structure_base::set_union_find_index(UF_index_type index)
    {
      assert(index >= 0);
      this->m_uf_index = index;
	  this->m_is_initialized = true;
    }

    template <class T>
    T_Union_find_vertex_data_structure_specializes<T>::
    T_Union_find_vertex_data_structure_specializes(void)
      : Base_1(),
	Base_2()
    {
    }

    template <class T>
    T_Union_find_vertex_data_structure_contains<T>::
    T_Union_find_vertex_data_structure_contains(void)
      : Base(),
	m_data()
    {
    }

    template <class T>
    T_Union_find_vertex_data_structure_contains<T>::
    T_Union_find_vertex_data_structure_contains(T data)
      : Base(),
	m_data(data)
    {
    }

    template <class T>
    const T
    T_Union_find_vertex_data_structure_contains<T>::data(void)const
    {
      return this->m_data;
    }

    template <class T>
    T
    T_Union_find_vertex_data_structure_contains<T>::data(void)
    {
      return this->m_data;
    }

    //! \brief Iterator over the descendants of a given vertex.
    //! \details Recursive iterator over all the vertices having the
    //! given vertex as father. It inherits from the stl iterator base
    //! class instantiated with the input iterator tag, and the Vertex
    //! as value type.
    template<class T, class VertexDS, bool InternalVertexTag>    
    class T_Union_find_base<T, VertexDS, InternalVertexTag>::Descendants_iterator 
      : public SBL::iterator<Vertex*>
    {

    public:

      typedef Descendants_iterator                            Self;

      typedef SBL::iterator<Vertex*>                          Base;


      //! \name Attributes
      //! @{

    private:

      //! Father of all the descendants.
      Vertex*            m_father;

      //! Father of all the current children  in between m_begin and n_end.
      Vertex*            m_v;

      //! Starts a set of direct children of a vertex.
      Vertex_list_iterator m_begin;

      //! Terminates a set of direct children of a vertex.
      Vertex_list_iterator m_end;

      //! Pointer to the engine.
      const T_Union_find_base<T, VertexDS, InternalVertexTag>* m_engine;

      //! @}
      //! \name Constructors
      //! @{

    public:

      Descendants_iterator(void)
	:m_father(NULL)
      {
      }

      //! Constructs the iterator by initalizing the father, the engine and the range of children of father.
      Descendants_iterator(Vertex* father,
			   Vertex_list_iterator begin, 
			   Vertex_list_iterator end, 
			   const T_Union_find_base<T, VertexDS, InternalVertexTag>* engine)
	:m_father(father),
	 m_v(father),
	 m_begin(begin),
	 m_end(end),
	 m_engine(engine)
      {
	if(begin != end)
	  while(!this->m_engine->m_children[(*this->m_begin)->get_union_find_index()]->empty())
	    {
	      this->m_v = *this->m_begin;
	      this->m_begin = this->m_engine->m_children[this->m_v->get_union_find_index()]->begin();
	      this->m_end = this->m_engine->m_children[this->m_v->get_union_find_index()]->end();
	    }
      }

      //! @}
      //! \name Operators	
      //! @{ 

    public:

      //! \brief Value returned when the iterator is dereferenced.
      //! \details It is the current value of the iterator over the children of m_vh.
      const Vertex* operator*(void)const  
      {
	return *this->m_begin;
      }

      //! \brief Value returned when the iterator is dereferenced.
      //! \details It is the current value of the iterator over the children of m_vh.
      Vertex* operator*(void)  
      {
	return *this->m_begin;
      }

      //! \brief Postfix increment of the iterator.  
      //! \details If the current vertex has children, we first visit the
      //! children. When it is finished, we continue to the next
      //! vertex. If there is no more vertex, we return to the father.
      Descendants_iterator operator++(int)
      {
	assert(this->m_begin != this->m_end);
	this->m_begin++;
	
	//! if there is a child pointed by m_begin, i.e another child of m_vh
	if(this->m_begin != this->m_end)
	  {
	    while(!this->m_engine->m_children[(*this->m_begin)->get_union_find_index()]->empty())
	      {
		this->m_v = *this->m_begin;
		this->m_begin = this->m_engine->m_children[this->m_v->get_union_find_index()]->begin();
		this->m_end = this->m_engine->m_children[this->m_v->get_union_find_index()]->end();
	      }
	  }
	//! if m_begin is at the end of children of m_vh, we
	//! return the father. If there is no more father, it is finished.
	else
	  {
	    while(this->m_v != this->m_father && this->m_begin == this->m_end)
	      {
		this->m_begin = this->m_engine->m_children_of[this->m_v->get_union_find_index()];
		this->m_v = this->m_engine->get_father(this->m_v);
		this->m_end = this->m_engine->m_children[this->m_v->get_union_find_index()]->end();
	      }
	  }
	  
	return *this;
      }

      //! Suffix increment of the iterator.
      friend Descendants_iterator operator++(Descendants_iterator& it)
      {
	return it++;
      }

      //! Two iterators are different iff the values of one of the attributes are different.
      friend bool operator!=(const Descendants_iterator& it,  const Descendants_iterator&  jt)
      {
	return ((it.m_father != jt.m_father) ||
		(it.m_v != jt.m_v) ||
		(it.m_begin != jt.m_begin) ||
		(it.m_end != jt.m_end) ||
		(it.m_engine != jt.m_engine));
      }


      //! Two iterators are equal iff the values of all the attributes are equal.
      friend bool operator==(const Descendants_iterator& it,  const Descendants_iterator&  jt)
      {
	return !(it != jt);
      }

      //! @}

    };//end class Descendants_iterator
      //

    //! \brief Iterator over a set containing a given vertex.
    //! \details Recursive iterator over all the vertices of a
    //! set. It inherits from the stl iterator base
    //! class instantiated with the input iterator tag, and the Vertex as value type.
    template<class T, class VertexDS, bool InternalVertexTag>    
    template<class Dummy>    
    class T_Union_find_base<T, VertexDS, InternalVertexTag>::T_Independent_set_iterator
      : public SBL::iterator<Vertex*>
    {

    public:

      typedef T_Independent_set_iterator<Dummy>               Self;

      typedef SBL::iterator<Vertex*>                          Base;


      //! \name Attributes
      //! @{

    private:

      //! Leader of a set.
      Vertex*                         m_leader;

      //! Starts the set of direct children of m_leader.
      Descendants_iterator                    m_begin;

      //! Terminates the set of direct children of m_leader.
      Descendants_iterator                    m_end;

      //! Pointer to the engine.
      const T_Union_find_base<T, VertexDS, InternalVertexTag>* m_engine;

      //! Tag describing when the iterator finished the set of children but points to the leader.
      bool                              m_leader_passed;

      //! @}
      //! \name Constructors
      //! @{

    public:

      //Default
      T_Independent_set_iterator(void)
	:m_leader(NULL)
      {
      }

      //! Constructs the iterator by initalizing the leader, the engine and the range of children of the leader.
      T_Independent_set_iterator(Vertex* leader, 
				 Vertex_list_iterator begin, 
				 Vertex_list_iterator end,
				 const T_Union_find_base<T, VertexDS, InternalVertexTag>* engine,
				 bool is_end)
	:m_leader(leader),
	 m_begin(leader, begin, end, engine),
	 m_end(leader, end, end, engine),
	 m_engine(engine),
	 m_leader_passed(is_end)
      {
	assert(this->m_engine->is_leader(this->m_leader));
      }

      //! @}
      //! \name Operators
      //! @{

    public:

      //! \brief Value returned when the iterator is dereferenced.
      //! \details It is the current value of the iterator over the children
      //! of the leader, or the leader itself when the set of children
      //! is already visited.
      const Vertex* operator*(void)const  
      {
	assert(!this->m_leader_passed);
	if(this->m_begin == this->m_end)
	  return this->m_leader;
	else
	  return *this->m_begin;
      }

      //! \brief Value returned when the iterator is dereferenced.
      //! \details It is the current value of the iterator over the children
      //! of the leader, or the leader itself when the set of children
      //! is already visited.
      Vertex* operator*(void) 
      {
	assert(!this->m_leader_passed);
	if(this->m_begin == this->m_end)
	  return this->m_leader;
	else
	  return *this->m_begin;
      }

      //! \brief Postfix increment of the iterator.  
      //! \details Just increment the descendants iterator, and checks that if the
      //! descendants iterator terminates, we points on the leader.
      T_Independent_set_iterator<Dummy> operator++(int)
      {
	assert(!this->m_leader_passed);

	if(this->m_begin != this->m_end)
	  this->m_begin++;
	else
	  if(!this->m_leader_passed)
	    this->m_leader_passed = true;

	return *this;
      }

      //! Suffix increment of the iterator.
      friend T_Independent_set_iterator<Dummy> operator++(T_Independent_set_iterator<Dummy>& it)
      {
	return it++;
      }

      //! Two iterators are different iff the values of one of the attributes are different.
      friend bool operator!=(const T_Independent_set_iterator<Dummy>& it, 
			     const T_Independent_set_iterator<Dummy>& jt)
      {
	if(it.m_leader_passed && jt.m_leader_passed)
	  return false;
	else
	  return ((it.m_leader != jt.m_leader) ||
		  (it.m_leader_passed != jt.m_leader_passed) ||
		  (it.m_begin != jt.m_begin) ||
		  (it.m_end != jt.m_end) ||
		  (it.m_engine != jt.m_engine));
      }

      //! Two iterators are equal iff the values of all the attributes are equal.
      friend bool operator==(const T_Independent_set_iterator<Dummy>& it, 
			     const T_Independent_set_iterator<Dummy>& jt)
      {
	return !(it != jt);
      }

      //! @}

    };//end class Independent_set_iterator

    template <class T, class VertexDS, bool InternalVertexTag>
    T_Union_find_base<T, VertexDS, InternalVertexTag>::T_Union_find_base(void)
    {
    }

    template <class T, class VertexDS, bool InternalVertexTag>
    T_Union_find_base<T, VertexDS, InternalVertexTag>::~T_Union_find_base(void)
    {
      this->clear();
    }


    template <class T, class VertexDS, bool InternalVertexTag>
    typename T_Union_find_base<T, VertexDS, InternalVertexTag>::Vertex*
    T_Union_find_base<T, VertexDS, InternalVertexTag>::get_father(const Vertex* v)
    {
      return this->m_fathers[v->get_union_find_index()];
    }

    template <class T, class VertexDS, bool InternalVertexTag>
    typename T_Union_find_base<T, VertexDS, InternalVertexTag>::Vertex*
    T_Union_find_base<T, VertexDS, InternalVertexTag>::get_father(const Vertex* v)const
    {
      return this->m_fathers[v->get_union_find_index()];
    }

    template <class T, class VertexDS, bool InternalVertexTag>
    std::size_t
    T_Union_find_base<T, VertexDS, InternalVertexTag>::get_number_of_vertices(void)const 
    {
      return this->m_vertices.size();
    }

    template <class T, class VertexDS, bool InternalVertexTag>
    typename T_Union_find_base<T, VertexDS, InternalVertexTag>::Vertex*
    T_Union_find_base<T, VertexDS, InternalVertexTag>::operator[](std::size_t i)
    {
      assert(i < this->get_number_of_vertices());
      return this->m_vertices[i];
    }

    template <class T, class VertexDS, bool InternalVertexTag>
    const typename T_Union_find_base<T, VertexDS, InternalVertexTag>::Vertex*
    T_Union_find_base<T, VertexDS, InternalVertexTag>::operator[](std::size_t i)const
    {
      assert(i < this->get_number_of_vertices());
      return this->m_vertices[i];
    }

    template <class T, class VertexDS, bool InternalVertexTag>
    typename T_Union_find_base<T, VertexDS, InternalVertexTag>::Rank
    T_Union_find_base<T, VertexDS, InternalVertexTag>::get_rank(const Vertex* v)const
    {
      return this->m_ranks[v->get_union_find_index()];
    }

    template <class T, class VertexDS, bool InternalVertexTag>
    bool
    T_Union_find_base<T, VertexDS, InternalVertexTag>::is_empty(void)const 
    {
      return this->get_number_of_vertices() == 0;
    }

    template <class T, class VertexDS, bool InternalVertexTag>
    bool
    T_Union_find_base<T, VertexDS, InternalVertexTag>::is_leader(const Vertex* v)const
    {
      return v->get_union_find_index() == this->get_father(v)->get_union_find_index();
    }

    template <class T, class VertexDS, bool InternalVertexTag>
    bool
    T_Union_find_base<T, VertexDS, InternalVertexTag>::is_singleton(const Vertex* v)const
    {
      return this->is_leader(v) && this->get_rank(v) == 0;
    }

    template <class T, class VertexDS, bool InternalVertexTag>
    void
    T_Union_find_base<T, VertexDS, InternalVertexTag>::reset(void) 
    {
      for(std::size_t i = 0; i < this->get_number_of_vertices(); i++)
	this->reset_independent_set(this->m_vertices[i]);

      this->reset_leaders();
      this->reset_rewind();
    } 

    template <class T, class VertexDS, bool InternalVertexTag>
    void
    T_Union_find_base<T, VertexDS, InternalVertexTag>::clear(void) 
    {
      this->reset();

      while(!this->is_empty())
	this->pop_back();
    }  

    template <class T, class VertexDS, bool InternalVertexTag>
    void
    T_Union_find_base<T, VertexDS, InternalVertexTag>::increase_rank(const Vertex* v)
    {
      this->m_ranks[v->get_union_find_index()]++;
    }

    template <class T, class VertexDS, bool InternalVertexTag>
    void
    T_Union_find_base<T, VertexDS, InternalVertexTag>::decrease_rank(const Vertex* v)
    {
      assert(this->m_ranks[v->get_union_find_index()] > 0);
      this->m_ranks[v->get_union_find_index()]--;
    }

    template <class T, class VertexDS, bool InternalVertexTag>
    typename T_Union_find_base<T, VertexDS, InternalVertexTag>::Vertex*
    T_Union_find_base<T, VertexDS, InternalVertexTag>::set_father(Vertex* child, Vertex* father)
    {
      this->remove_child(this->get_father(child), child);
    
      this->m_fathers[child->get_union_find_index()] = father;

      this->set_leader(child);
      this->add_child(father, child);

      return father;
    }

    template <class T, class VertexDS, bool InternalVertexTag>
    void
    T_Union_find_base<T, VertexDS, InternalVertexTag>::pop_back(void)
    {
      assert(!this->is_empty());
      assert(this->is_singleton(this->m_vertices.back()));

      this->m_fathers.pop_back();
      this->m_ranks.pop_back();
      if(InternalVertexTag)
	delete this->m_vertices.back();
      this->m_vertices.pop_back(); 

      this->pop_back_leader();
      this->pop_back_children();
      this->pop_back_rewind();

    }

    template <class T, class VertexDS, bool InternalVertexTag>
    void
    T_Union_find_base<T, VertexDS, InternalVertexTag>::reset_independent_set(Vertex* v)
    {
      this->m_fathers[v->get_union_find_index()] = v;
      this->m_ranks[v->get_union_find_index()] = 0;

      this->reset_children(v);
    }

    template <class T, class VertexDS, bool InternalVertexTag>
    typename T_Union_find_base<T, VertexDS, InternalVertexTag>::Vertex*
    T_Union_find_base<T, VertexDS, InternalVertexTag>::link_sets(Vertex* u, Vertex* v)
    {
      assert(this->find_set(u) != this->find_set(v));

      if(this->get_rank(v) < this->get_rank(u))
	{
	  this->increase_independent_set_size(u, v);
	  return this->set_father(v, u);
	}
      else
	{  
	  this->increase_independent_set_size(v, u);
	  this->set_father(u, v);
	  if(this->get_rank(v) == this->get_rank(u)) 
	    this->increase_rank(v);
	  return v;
	}
    }
      
    template <class T, class VertexDS, bool InternalVertexTag>
    typename T_Union_find_base<T, VertexDS, InternalVertexTag>::Vertex*
    T_Union_find_base<T, VertexDS, InternalVertexTag>::const_find_set(Vertex* v)const
    {	
      if(this->is_leader(v))
	return v;
      else
	return this->const_find_set(this->get_father(v));
    }

    template <class T, class VertexDS, bool InternalVertexTag>
    typename T_Union_find_base<T, VertexDS, InternalVertexTag>::Vertex*
    T_Union_find_base<T, VertexDS, InternalVertexTag>::make_set(void)
    {
      assert(InternalVertexTag == true);

      Vertex* v = new Vertex();

      return this->make_set(v);
    }

    template <class T, class VertexDS, bool InternalVertexTag>
    typename T_Union_find_base<T, VertexDS, InternalVertexTag>::Vertex*
    T_Union_find_base<T, VertexDS, InternalVertexTag>::make_set(T data)
    {
      assert(InternalVertexTag == true);
      Vertex* v = new Vertex(data);
      return this->make_set(v);
    }

    template <class T, class VertexDS, bool InternalVertexTag>
    typename T_Union_find_base<T, VertexDS, InternalVertexTag>::Vertex*
    T_Union_find_base<T, VertexDS, InternalVertexTag>::make_set(Vertex* v)
    {
      if(v->is_valid_union_find_index())
	return v;

      v->set_union_find_index(this->m_vertices.size());
      this->m_vertices.push_back(v);

      this->m_fathers.push_back(v);
      this->m_ranks.push_back(0);

      this->push_back_leader(v);
      this->push_back_children(v);
      this->make_set_rewind(v);

      return v;
    }
      
    template <class T, class VertexDS, bool InternalVertexTag>
    typename T_Union_find_base<T, VertexDS, InternalVertexTag>::Vertex*
    T_Union_find_base<T, VertexDS, InternalVertexTag>::find_vertex(Vertex* v)const
    {
      return v;
    }
      
    template <class T, class VertexDS, bool InternalVertexTag>
    typename T_Union_find_base<T, VertexDS, InternalVertexTag>::Vertex*
    T_Union_find_base<T, VertexDS, InternalVertexTag>::find_set(Vertex* v)
    {
      Vertex* u = this->get_father(v);
      if(!this->is_leader(this->get_father(v)))
	{
	  this->set_father(v, this->find_set(this->get_father(v)));
	  this->find_set_rewind(v, u);
	}
    
      return this->get_father(v);
    }

    template <class T, class VertexDS, bool InternalVertexTag>
    typename T_Union_find_base<T, VertexDS, InternalVertexTag>::Vertex*
    T_Union_find_base<T, VertexDS, InternalVertexTag>::union_sets(Vertex* u, Vertex* v)
    {
      Vertex* f_v = this->find_set(v);
      Vertex* f_u = this->find_set(u);

      if(f_v == f_u)
	return f_v;

      Vertex* f_l = this->link_sets(f_v, f_u);
    
      this->union_sets_rewind(f_u, f_v, f_l, (this->get_rank(f_v) == this->get_rank(f_u)));

      return f_l;    
    }  

    template <class T, class VertexDS, bool InternalVertexTag>
    template <class UnionComparator> 
    void
    T_Union_find_base<T, VertexDS, InternalVertexTag>::quadratic_union(const UnionComparator& comp)
    {
      this->reset();
      for(std::size_t i = 0; i < this->get_number_of_vertices(); i++)
	for(std::size_t j = i+1; j < this->get_number_of_vertices(); j++)
	  if(comp(this->m_vertices[i], this->m_vertices[j]))
	    this->union_sets(this->m_vertices[i], this->m_vertices[j]);
    }
      
    template <class T, class VertexDS, bool InternalVertexTag>
    template <class InputIterator>
    void
    T_Union_find_base<T, VertexDS, InternalVertexTag>::union_from_edges(InputIterator begin,
									InputIterator end)
    {
      this->reset();
      for(InputIterator it = begin; it != end; it++)
	this->union_sets(it->first, it->second);
    }    

    template <class T, class VertexDS, bool InternalVertexTag>
    std::size_t
    T_Union_find_base<T, VertexDS, InternalVertexTag>::get_number_of_independent_sets(void)const 
    {
      return this->m_leaders.size();
    }

    template <class T, class VertexDS, bool InternalVertexTag>
    std::size_t
    T_Union_find_base<T, VertexDS, InternalVertexTag>::
    get_size_of_independent_set(const Vertex* v)const 
    {
      assert(this->is_leader(v));
      return this->m_independent_set_size[v->get_union_find_index()];
    }

    template <class T, class VertexDS, bool InternalVertexTag>
    void
    T_Union_find_base<T, VertexDS, InternalVertexTag>::
    increase_independent_set_size(const Vertex* u, const Vertex*v)
    {
      this->m_independent_set_size[u->get_union_find_index()] 
	+= this->m_independent_set_size[v->get_union_find_index()];
    }

    template <class T, class VertexDS, bool InternalVertexTag>
    void
    T_Union_find_base<T, VertexDS, InternalVertexTag>::
    decrease_independent_set_size(const Vertex* u, const Vertex*v)
    {
      assert(this->m_independent_set_size[u->get_union_find_index()] > this->m_independent_set_size[v->get_union_find_index()]);
      this->m_independent_set_size[u->get_union_find_index()] 
	-= this->m_independent_set_size[v->get_union_find_index()];    
    }

    template <class T, class VertexDS, bool InternalVertexTag>
    void
    T_Union_find_base<T, VertexDS, InternalVertexTag>::set_leader(Vertex* u)
    {
      if(this->is_leader(u) && 
	 this->m_leader_iterators[u->get_union_find_index()] == this->m_leaders.end())
	{
	  this->m_leaders.push_front(u);
	  this->m_leader_iterators[u->get_union_find_index()] = this->m_leaders.begin();
	}
      else if(!this->is_leader(u) &&
	      this->m_leader_iterators[u->get_union_find_index()] != this->m_leaders.end())
	{
	  this->m_leaders.erase(this->m_leader_iterators[u->get_union_find_index()]);
	  this->m_leader_iterators[u->get_union_find_index()] = this->m_leaders.end();
	}
    }

    template <class T, class VertexDS, bool InternalVertexTag>
    void
    T_Union_find_base<T, VertexDS, InternalVertexTag>::pop_back_leader(void)
    {

      if(this->m_leader_iterators.back() != this->m_leaders.end())
	this->m_leaders.erase(this->m_leader_iterators.back());
      this->m_leader_iterators.pop_back();
      this->m_independent_set_size.pop_back();

    }

    template <class T, class VertexDS, bool InternalVertexTag>
    void
    T_Union_find_base<T, VertexDS, InternalVertexTag>::push_back_leader(Vertex* v)
    {

      this->m_leaders.push_front(v);
      this->m_leader_iterators.push_back(this->m_leaders.begin());
      this->m_independent_set_size.push_back(1);
    }

    template <class T, class VertexDS, bool InternalVertexTag>
    void
    T_Union_find_base<T, VertexDS, InternalVertexTag>::reset_leaders(void)
    {

      this->m_leaders.clear();
      this->m_leader_iterators.clear();
      for(std::size_t i = 0; i < this->get_number_of_vertices(); i++)
	{
	  this->m_leaders.push_front(this->m_vertices[i]);
	  this->m_leader_iterators.push_back(this->m_leaders.begin());
	  this->m_independent_set_size[i] = 1;
	}

    }

    template <class T, class VertexDS, bool InternalVertexTag>
    typename T_Union_find_base<T, VertexDS, InternalVertexTag>::Leaders_iterator 
    T_Union_find_base<T, VertexDS, InternalVertexTag>::leaders_begin(void)
    {
      return this->m_leaders.begin();
    }
            
    template <class T, class VertexDS, bool InternalVertexTag>
    typename T_Union_find_base<T, VertexDS, InternalVertexTag>::Leaders_iterator 
    T_Union_find_base<T, VertexDS, InternalVertexTag>::leaders_end(void)
    {
      return this->m_leaders.end();
    }

    template <class T, class VertexDS, bool InternalVertexTag>
    void
    T_Union_find_base<T, VertexDS, InternalVertexTag>::pop_back_children(void)
    {
      delete this->m_children.back();
      this->m_children.pop_back();
      this->m_children_of.pop_back();

    }

    template <class T, class VertexDS, bool InternalVertexTag>
    void
    T_Union_find_base<T, VertexDS, InternalVertexTag>::push_back_children(Vertex* v)
    {

      this->m_children.push_back(new Vertex_list());
      this->m_children_of.push_back(Vertex_list_iterator());

    }

    template <class T, class VertexDS, bool InternalVertexTag>
    void
    T_Union_find_base<T, VertexDS, InternalVertexTag>::reset_children(Vertex* v)
    {
      this->m_children[v->get_union_find_index()]->clear();
      this->m_children_of[v->get_union_find_index()] = Vertex_list_iterator();
    }

    template <class T, class VertexDS, bool InternalVertexTag>
    void
    T_Union_find_base<T, VertexDS, InternalVertexTag>::
    add_child(const Vertex* father, Vertex* child)
    {
      assert(*this->get_father(child) == *father);
      assert(this->m_children_of[child->get_union_find_index()] == Vertex_list_iterator());

      if(this->is_leader(child))
	return;

#ifndef NDEBUG
      std::size_t n = this->m_children[father->get_union_find_index()]->size();
#endif

      this->m_children[father->get_union_find_index()]->push_front(child);
      this->m_children_of[child->get_union_find_index()] = 
	this->m_children[father->get_union_find_index()]->begin();	

      assert(this->m_children_of[child->get_union_find_index()] != Vertex_list_iterator());
      assert(*child == **this->m_children_of[child->get_union_find_index()]);
      assert(this->m_children[father->get_union_find_index()]->size() == n + 1);
    }

    template <class T, class VertexDS, bool InternalVertexTag>
    void
    T_Union_find_base<T, VertexDS, InternalVertexTag>::
    remove_child(const Vertex* father, const Vertex* child) 
    {
      assert(*this->get_father(child) == *father);
    
      if(this->is_leader(child))
	return;

      assert(this->m_children_of[child->get_union_find_index()] != Vertex_list_iterator());
      assert(*child == **this->m_children_of[child->get_union_find_index()]);

#ifndef NDEBUG
      std::size_t n = this->m_children[father->get_union_find_index()]->size();
#endif

      this->m_children[father->get_union_find_index()]->
	erase(this->m_children_of[child->get_union_find_index()]);
      this->m_children_of[child->get_union_find_index()] = Vertex_list_iterator();

      assert(this->m_children_of[child->get_union_find_index()] == Vertex_list_iterator());
      assert(this->m_children[father->get_union_find_index()]->size() + 1 == n);
    }

    template <class T, class VertexDS, bool InternalVertexTag>
    typename T_Union_find_base<T, VertexDS, InternalVertexTag>::Independent_set_iterator
    T_Union_find_base<T, VertexDS, InternalVertexTag>::independent_set_begin(Vertex* v)const
    {
      return Independent_set_iterator(v, this->m_children[v->get_union_find_index()]->begin(), 
				      this->m_children[v->get_union_find_index()]->end(), this, 
				      false);
    }
      
    template <class T, class VertexDS, bool InternalVertexTag>
    typename T_Union_find_base<T, VertexDS, InternalVertexTag>::Independent_set_iterator
    T_Union_find_base<T, VertexDS, InternalVertexTag>::independent_set_end(Vertex* v)const
    {
      return Independent_set_iterator(v, this->m_children[v->get_union_find_index()]->end(), 
				      this->m_children[v->get_union_find_index()]->end(), this, 
				      true);
    }
 
    template <class T, class VertexDS, bool InternalVertexTag>
    void
    T_Union_find_base<T, VertexDS, InternalVertexTag>::pop_back_rewind(void)
    {
      this->m_operation_stack.pop();
    }

    template <class T, class VertexDS, bool InternalVertexTag>
    void
    T_Union_find_base<T, VertexDS, InternalVertexTag>::make_set_rewind(Vertex* v)
    {

      this->m_operation_stack.push(std::make_pair(std::make_pair(MAKE_SET_OPERATION, true),
						  std::make_pair(v, v)));

    }

    template <class T, class VertexDS, bool InternalVertexTag>
    void
    T_Union_find_base<T, VertexDS, InternalVertexTag>::
    find_set_rewind(Vertex* child, Vertex* father)
    {
      this->m_operation_stack.push(std::make_pair(std::make_pair(FIND_SET_OPERATION, true),
						  std::make_pair(child, father)));
    }

    template <class T, class VertexDS, bool InternalVertexTag>
    void
    T_Union_find_base<T, VertexDS, InternalVertexTag>::
    union_sets_rewind(Vertex* u, Vertex* v, Vertex* leader, bool have_same_rank)
    {
      if(*leader == *v)
	this->m_operation_stack.push(std::make_pair(std::make_pair(UNION_SETS_OPERATION, have_same_rank),
						    std::make_pair(leader, u)));
      else
	this->m_operation_stack.push(std::make_pair(std::make_pair(UNION_SETS_OPERATION, have_same_rank),
						    std::make_pair(leader, v)));
    }

    template <class T, class VertexDS, bool InternalVertexTag>
    void
    T_Union_find_base<T, VertexDS, InternalVertexTag>::reset_rewind(void)
    {
      while(!this->m_operation_stack.empty())
	this->pop_back_rewind();

      for(std::size_t i = 0; i < this->get_number_of_vertices(); i++)
	this->m_operation_stack.push(std::make_pair(std::make_pair(MAKE_SET_OPERATION, true),
						    std::make_pair(Self::operator[](i),
								   Self::operator[](i))));
    }

    template <class T, class VertexDS, bool InternalVertexTag>
    void
    T_Union_find_base<T, VertexDS, InternalVertexTag>::
    rewind_make_set(Vertex* v)
    {
      this->pop_back();
    }

    template <class T, class VertexDS, bool InternalVertexTag>
    void
    T_Union_find_base<T, VertexDS, InternalVertexTag>::
    rewind_find_set(Vertex* v, Vertex* old_father)
    {
      assert(!this->is_leader(v));
      assert(this->is_leader(this->get_father(v)));
      assert(old_father != this->get_father(v));

      this->set_father(v, old_father);
    }

    template <class T, class VertexDS, bool InternalVertexTag>
    void
    T_Union_find_base<T, VertexDS, InternalVertexTag>::
    rewind_union_sets(Vertex* u, Vertex* v, bool is_increased_rank)
    {
      assert(*u == *this->get_father(v) && this->is_leader(u));

      this->set_father(v, v);
      this->decrease_independent_set_size(u, v);

      if(is_increased_rank)
	this->decrease_rank(u);
    }

    template <class T, class VertexDS, bool InternalVertexTag>
    typename T_Union_find_base<T, VertexDS, InternalVertexTag>::Operation_type
    T_Union_find_base<T, VertexDS, InternalVertexTag>::
    rewind(void)
    {
      assert(!this->m_operation_stack.empty());

      Operation_entry op = this->m_operation_stack.top();
      switch(op.first.first)
	{
	case MAKE_SET_OPERATION: {this->rewind_make_set(op.second.first);break;}
	case FIND_SET_OPERATION  : {this->m_operation_stack.pop(); this->rewind_find_set(op.second.first, op.second.second);break;}
	case UNION_SETS_OPERATION : {this->m_operation_stack.pop(); this->rewind_union_sets(op.second.first, op.second.second, op.first.second);break;}
	}

      return op.first.first;
    }

    template <class T, class VertexDS, bool InternalVertexTag>
    void
    T_Union_find_base<T, VertexDS, InternalVertexTag>::
    rewind_to_last_make_set(void)
    {
      if(this->m_operation_stack.empty()) 
	return;

      Operation_type op;
      do
	{
	  op = this->rewind();
	}
      while(!this->m_operation_stack.empty() && op != MAKE_SET_OPERATION);
    }

    template <class T, class VertexDS, bool InternalVertexTag>
    void
    T_Union_find_base<T, VertexDS, InternalVertexTag>::
    rewind_before_make_set(Vertex* v)
    {
      std::size_t i = v->get_union_find_index();
      while(!this->m_operation_stack.empty() && i < this->get_number_of_vertices())
	this->rewind_to_last_make_set();
    }

    template <class T, class VertexDS, bool InternalVertexTag>
    void
    T_Union_find_base<T, VertexDS, InternalVertexTag>::
    rewind_to_last_union_sets(void)
    {
      if(this->m_operation_stack.empty()) 
	return;

      Operation_type op;
      do
	{
	  op = this->rewind();
	}
      while(!this->m_operation_stack.empty() && op != UNION_SETS_OPERATION);
    }

    template <class T, class VertexDS, bool InternalVertexTag>
    void
    T_Union_find_base<T, VertexDS, InternalVertexTag>::
    rewind_before_union_sets(Vertex* u, Vertex* v)
    {
      Vertex* fu = this->const_find_set(u);
      Vertex* fv = this->const_find_set(v);

      if(fu != fv)
	return;
      
      while(fu == fv)
	{
	  this->rewind_to_last_union_sets();
	  fu = this->const_find_set(u);
	  fv = this->const_find_set(v);
	}
    }

    Union_find_default::Vertex*
    Union_find_default::make_set(void)
    {
      return Base::make_set();
    }

    Union_find_default::Vertex*
    Union_find_default::make_set(bool data)
    {
      return Base::make_set();
    }

    Union_find_default::Vertex*
    Union_find_default::make_set(Vertex* v)
    {
      return Base::make_set(v);
    }

    Union_find_default::Vertex*
    Union_find_default::find_set(Vertex* u)
    {
      return Base::find_set(u);
    }

    Union_find_default::Vertex*
    Union_find_default::union_sets(Vertex* u, Vertex* v)
    {
      return Base::union_sets(u ,v);
    }

    template <class T>
    typename T_Union_find_contains<T>::Vertex*
    T_Union_find_contains<T>::make_set(T data)
    {
      return Base::make_set(data);
    }

    template <class T>
    typename T_Union_find_contains<T>::Vertex*
    T_Union_find_contains<T>::find_set(Vertex* u)
    {
      return Base::find_set(u);
    }

    template <class T>
    typename T_Union_find_contains<T>::Vertex*
    T_Union_find_contains<T>::union_sets(Vertex* u, Vertex* v)
    {
      return Base::union_sets(u ,v);
    }

    template <class T>
    std::size_t
    T_Union_find_contains_with_map<T>::
    get_number_of_vertices(void)const
    {
      return Base::get_number_of_vertices();
    }

    template <class T>
    typename T_Union_find_contains_with_map<T>::Vertex*
    T_Union_find_contains_with_map<T>::
    operator[](std::size_t i)
    {
      return Base::operator[](i);
    }

    template <class T>
    const typename T_Union_find_contains_with_map<T>::Vertex*
    T_Union_find_contains_with_map<T>::
    operator[](std::size_t i)const
    {
      return Base::operator[](i);
    }

    template <class T>
    bool
    T_Union_find_contains_with_map<T>::
    is_empty(void)const
    {
      return Base::is_empty();
    }

    template <class T>
    typename T_Union_find_contains_with_map<T>::Vertex*
    T_Union_find_contains_with_map<T>::
    find_vertex(T data)const
    {
      Data_to_vertex_map_const_iterator find = this->m_data_to_vertices.find(data);
      if(find != this->m_data_to_vertices.end())
	return find->second;
      else
	return 0;
    }

    template <class T>
    bool
    T_Union_find_contains_with_map<T>::
    is_leader(const Vertex* v)const
    {
      return Base::is_leader(v);
    }

    template <class T>
    bool
    T_Union_find_contains_with_map<T>::
    is_leader(T data)const
    {
      Vertex* v = this->find_vertex(data);
      if(v != 0)
	return this->is_leader(v);
      else
	return false;
    }
  
    template <class T>
    bool
    T_Union_find_contains_with_map<T>::
    is_singleton(const Vertex* v)const
    {
      return Base::is_singleton(v);
    }

    template <class T>
    bool
    T_Union_find_contains_with_map<T>::
    is_singleton(T data)const
    {
      Vertex* v = this->find_vertex(data);
      if(v != 0)
	return this->is_singleton(v);
      else
	return false;
    }

    template <class T>
    void
    T_Union_find_contains_with_map<T>::
    reset(void)
    {
      Base::reset();
    }

    template <class T>
    void
    T_Union_find_contains_with_map<T>::
    clear(void)
    {
      this->m_data_to_vertices.clear();
      Base::clear();
    }

    template <class T>
    typename T_Union_find_contains_with_map<T>::Vertex*
    T_Union_find_contains_with_map<T>::
    make_set(T data)
    {
      Vertex* v = this->find_vertex(data);
      if(v == NULL)
	{
	  v = Base::make_set(data);
	  this->m_data_to_vertices.insert(std::make_pair(data, v));
	}
      return v;
    }
  
    template <class T>
    typename T_Union_find_contains_with_map<T>::Vertex*
    T_Union_find_contains_with_map<T>::
    find_set(Vertex* u)
    {
      return Base::find_set(u);
    }

    template <class T>
    typename T_Union_find_contains_with_map<T>::Vertex*
    T_Union_find_contains_with_map<T>::
    find_set(T data)
    {
      Vertex* v = this->find_vertex(data);
      if(v != 0)
	return this->find_set(v);
      else 
	return 0;
    }

    template <class T>
    typename T_Union_find_contains_with_map<T>::Vertex*
    T_Union_find_contains_with_map<T>::
    union_sets(Vertex* u, Vertex* v)
    {
      return Base::union_sets(u, v);
    }

    template <class T>
    typename T_Union_find_contains_with_map<T>::Vertex*
    T_Union_find_contains_with_map<T>::
    union_sets(T data_1, T data_2)
    {
      Vertex* u = this->find_vertex(data_1);
      Vertex* v = this->find_vertex(data_2);
      if(u != 0 && v != 0)
	return this->union_sets(u, v);
      else
	return 0;
    }

    template <class T>
    std::size_t
    T_Union_find_contains_with_map<T>::
    get_number_of_independent_sets(void)const
    {
      return Base::get_number_of_independent_sets();
    }

    template <class T>
    std::size_t
    T_Union_find_contains_with_map<T>::
    get_size_of_independent_set(const Vertex* v)const
    {
      return Base::get_size_of_independent_set(v);
    }

    template <class T>
    std::size_t
    T_Union_find_contains_with_map<T>::
    get_size_of_independent_set(T data)const
    {
      Vertex* v = this->find_vertex(data);
      if(v != 0)
	return this->get_size_of_independent_set(v);
      else
	return 0;
    }

    template <class T>
    typename T_Union_find_contains_with_map<T>::Leaders_iterator
    T_Union_find_contains_with_map<T>::
    leaders_begin(void)
    {
      return Base::leaders_begin();
    }

    template <class T>
    typename T_Union_find_contains_with_map<T>::Leaders_iterator
    T_Union_find_contains_with_map<T>::
    leaders_end(void)
    {
      return Base::leaders_end();
    }

    template <class T>
    typename T_Union_find_contains_with_map<T>::Independent_set_iterator
    T_Union_find_contains_with_map<T>::
    independent_set_begin(Vertex* u)const
    {
      return Base::independent_set_begin(u);      	
    }

    template <class T>
    typename T_Union_find_contains_with_map<T>::Independent_set_iterator
    T_Union_find_contains_with_map<T>::
    independent_set_begin(T data)const
    {
      assert(!Base::is_empty());
      Vertex* v = this->find_vertex(data);
      if(v != 0)
	return this->independent_set_begin(v);      
      else
	return this->independent_set_end(Base::operator[](0));	
    }

    template <class T>
    typename T_Union_find_contains_with_map<T>::Independent_set_iterator
    T_Union_find_contains_with_map<T>::
    independent_set_end(Vertex* u)const
    {
      return Base::independent_set_end(u);      	
    }
      
    template <class T>
    typename T_Union_find_contains_with_map<T>::Independent_set_iterator
    T_Union_find_contains_with_map<T>::
    independent_set_end(T data)const
    {
      assert(!Base::is_empty());
      Vertex* v = this->find_vertex(data);
      if(v != 0)
	return Base::independent_set_end(v);      
      else
	return Base::independent_set_end(Base::operator[](0));
    }

    template <class T>
    void
    T_Union_find_contains_with_map<T>::
    rewind_to_last_make_set(void)
    {
      assert(!Base::is_empty());
      Vertex* v = Base::operator[](Base::get_number_of_vertices() - 1);
      this->m_data_to_vertices.erase(v->data());
      Base::rewind_to_last_make_set();
    }

    template <class T>
    void
    T_Union_find_contains_with_map<T>::
    rewind_before_make_set(Vertex* v)
    {      
      for(std::size_t i = v->get_union_find_index(); i < Base::get_number_of_vertices(); i++)
	{
	  Vertex* u = Base::operator[](i);
	  this->m_data_to_vertices.erase(u->data());
	}
      Base::rewind_before_make_set(v);
    }

    template <class T>
    void
    T_Union_find_contains_with_map<T>::
    rewind_before_make_set(T data)
    {
      Vertex* v = this->find_vertex(data);
      if(v == NULL)
	return;
      this->rewind_before_make_set(v);
    }

    template <class T>
    void
    T_Union_find_contains_with_map<T>::
    rewind_to_last_union_sets(void)
    {
      assert(!Base::is_empty());
      typename Base::Operation_type op;
      do
	{
	  typename Base::Operation_entry op_e = Base::m_operation_stack.top();
	  if(op_e.first.first == Base::MAKE_SET_OPERATION)
	    {
	      Vertex* v = Base::operator[](Base::get_number_of_vertices() - 1);
	      this->m_data_to_vertices.erase(v->data());
	    }
	  op = Base::rewind();
	}
      while(!Base::is_empty() && op != Base::UNION_SETS_OPERATION);
    }

    template <class T>
    void
    T_Union_find_contains_with_map<T>::
    rewind_before_union_sets(Vertex* u, Vertex* v)
    {
      Vertex* fu = Base::const_find_set(u);
      Vertex* fv = Base::const_find_set(v);
      
      if(fu != fv)
	return;
      
      while(fu == fv)
	{
	  this->rewind_to_last_union_sets();
	  fu = Base::const_find_set(u);
	  fv = Base::const_find_set(v);
	}
      
    }

    template <class T>
    void
    T_Union_find_contains_with_map<T>::
    rewind_before_union_sets(T data_1, T data_2)
    {
      Vertex* u = this->find_vertex(data_1);
      Vertex* v = this->find_vertex(data_2);
      if(u == NULL || v == NULL)
	return;

      this->rewind_before_union_sets(u, v);
    }

    template <class T>
    typename T_Union_find_specializes<T>::Vertex*
    T_Union_find_specializes<T>::make_set(Vertex* v)
    {
      return Base::make_set(v);
    }

    template <class T>
    typename T_Union_find_specializes<T>::Vertex*
    T_Union_find_specializes<T>::find_set(Vertex* u)
    {
      return Base::find_set(u);
    }

    template <class T>
    typename T_Union_find_specializes<T>::Vertex*
    T_Union_find_specializes<T>::union_sets(Vertex* u, Vertex* v)
    {
      return Base::union_sets(u ,v);
    }
      
  }//end namespace CADS
      
}//end namespace SBL

#endif
