#ifndef _SBL_GT_PERSISTENCE_DIAGRAM_FOR_CONNECTED_COMPONENTS_HPP_
#define _SBL_GT_PERSISTENCE_DIAGRAM_FOR_CONNECTED_COMPONENTS_HPP_

/**
   \file Persistence_diagram_for_connected_components.hpp
   \brief Persistence diagram based on Union-Find operations.
   \author Tom Dreyfus
   \details
   <b>Namespace</b>: GT\n

   <b>Dependency level</b>: 1\n
 
   <b>Dependency list</b> : 

   \li SBL/CADS/Union_find
 
   <b>External Dependency list</b> : None
*/

#ifndef _SBL_CADS_UNION_FIND_HPP_
#include <SBL/CADS/Union_find.hpp>
#endif

namespace SBL
{

  namespace GT
  {

    //List of classes
    template <class UnionFind>
    class T_Get_birth_date_default;
    template <class UnionFind, class GetBirthDate>
    class T_Persistence_diagram_for_connected_components;

    /**
       \addPackageInternalComponent{Persistence_diagram, 

       \class T_Get_birth_date_default

       \brief Access to the birth date of a singleton, that is the index of the union-find vertex representing it.

       \tparam UnionFind Union-Find engine that could be any of the engines defined in the package \refPackage{Union_find}
       }
    */
    template <class UnionFind>
    class T_Get_birth_date_default
    {

      // Types

    public:

      typedef T_Get_birth_date_default<UnionFind> Self;

      typedef typename UnionFind::Vertex          Vertex;

      typedef typename Vertex::Index_type         result_type;

      //! \name Functor
      //! @{

    public:

      inline const result_type& operator()(const Vertex& u)const;

      inline const result_type& operator()(const Vertex& u, const Vertex& v)const;

      //! @}
      

    };//end class Get_birth_date_default

    /**
       \addPackageComponent{Persistence_diagram,  T_Persistence_diagram_for_connected_components,

       Persistence diagram based on Union-Find operations.,

       \tparam UnionFind Union-Find engine that could be any of the engines defined in the package \refPackage{Union_find}

       \tparam GetBirthDate Access to the birth date of a singleton (default is the order of insertion)
       }
    */
    template <class UnionFind = SBL::CADS::Union_find_default,
	      class GetBirthDate = T_Get_birth_date_default<UnionFind> >
    class T_Persistence_diagram_for_connected_components
    {

      // Types

    public:

      typedef T_Persistence_diagram_for_connected_components<UnionFind, GetBirthDate> Self;

      //! \name Attributes
      //! @{

    private:

      UnionFind m_union_find;

      //! \name Accessing the Persistence Diagram
      //! @{

    public:

      //! Fill the output container with the ordered set of pairs defining the persistence diagram (birth, death).
      template <class OutputIterator>
      inline OutputIterator operator()(OutputIterator out);

      //! Construct the persistence diagram from the input range of pairs of vertices, and fill the output container with the ordered set of pairs defining the persistence diagram (birth, death).
      template <class InputIterator, class OutputIterator>
      inline OutputIterator operator()(InputIterator begin, InputIterator end, OutputIterator out);

      //! @}
      

    };//end class T_Persistence_diagram_for_connected_components
    
    template <class UnionFind>
    const typename T_Get_birth_date_default<UnionFind>::result_type&
    T_Get_birth_date_default<UnionFind>::
    operator()(const Vertex& u)
    {
      return u.get_union_find_index();
    }
    
    template <class UnionFind>
    const typename T_Get_birth_date_default<UnionFind>::result_type&
    T_Get_birth_date_default<UnionFind>::
    operator()(const Vertex& u, const Vertex& v)
    {
      return u.get_union_find_index();
    }
    
    
    template <class UnionFind, class GetBirthDate>
    template <class OutputIterator>
    OutputIterator
    T_Persistence_diagram_for_connected_components<UnionFind, GetBirthDate>::
    operator()(OutputIterator out)
    {
      //A chaque union effective, je dois noter quelle ancre disparait, et lui donner une date

      //A chaque operation d'union, je dois enregistré qui j'unis, qui etaient les plus bas, et qui sont les plus bas a nouveau.
    }
    
    template <class UnionFind, class GetBirthDate>
    template <class InputIterator, class OutputIterator>
    OutputIterator
    T_Persistence_diagram_for_connected_components<UnionFind, GetBirthDate>::
    operator()(InputIterator begin, InputIterator end, OutputIterator out)
    {

    } 

  }//end namespace GT

}//end namespace SBL

#endif
