#ifndef _SBL_GT_IO_REGULAR_TRIANGULATION_3_SERIALIZED_HPP_
#define _SBL_GT_IO_REGULAR_TRIANGULATION_3_SERIALIZED_HPP_

/** \file Regular_triangulation_3_serialized.hpp
   \brief Traits class defining serializable data structures for simplices of a 3D Regular Triangulation of CGAL.
   \author Tom Dreyfus
   \details 
   <b>Namespace</b>: GT\n

   <b>Dependency level</b>: 1\n

   <b>Dependency list</b>:

   \li ABS-core/GT/IO/Triangulation_3_serialized.hpp
 
   <b>External Dependency list</b> : 

   \li boost/serialization

   \li CGAL
*/

#ifndef _SBL_GT_IO_TRIANGULATION_3_SERIALIZED_HPP_
#include <SBL/GT/IO/Triangulation_3_serialized.hpp>
#endif

//! \cond
using namespace boost::serialization;
//! \endcond

namespace SBL
{

  namespace GT
  {

    //List of classes
    template <class RegularTriangulation3>                   class T_Regular_triangulation_3_serialized_vertex;
    template <class RegularTriangulation3, 
	      class RegularTriangulation3SerializedVertex, 
	      class RegularTriangulation3SerializedCell>      class T_Regular_triangulation_3_serialized;
    
    /**
       \addPackageInternalComponent{Triangulations_extensions_3,
     
       \class T_Regular_triangulation_3_serialized_vertex
     
       \brief Vertex from a 3D Regular Triangulation of CGAL enriched with serialization functionality.

       \tparam RegularTriangulation3 A Model of the 3D Triangulation from the CGAL Library.
       }
    */
    template<class RegularTriangulation3>
    class T_Regular_triangulation_3_serialized_vertex

    {

      //Types

    public:

      typedef T_Regular_triangulation_3_serialized_vertex<RegularTriangulation3> Self;

      //! \name Attributes
      //! @{

    protected:

      typename RegularTriangulation3::Vertex_handle m_v;

      static RegularTriangulation3*                 s_T;

      //! @}
      //! \name Constructors
      //! @{

    public:

      //! Constructor for input serialization
      inline T_Regular_triangulation_3_serialized_vertex(void);

      //! Constructor for output serialization
      inline T_Regular_triangulation_3_serialized_vertex(typename RegularTriangulation3::Vertex_handle v);

      //! @}
      //! \name Settings
      //! @{

    public:

      inline typename RegularTriangulation3::Vertex_handle get_vertex(void)const;

      static inline const RegularTriangulation3& get_triangulation(void);

      static inline void set_triangulation(RegularTriangulation3* T);

      //! @}
      //! \name Serialization
      //! @{

    public:
      
      friend class access;
      
      //! \brief Serialize in an archive this data structure.
      template<class Archive> inline void save(Archive& ar, const unsigned version)const;
      
      //! \brief Load an archive in this data structure.
      template<class Archive> inline void load(Archive& ar, const unsigned version);
            
      //! \brief Allow to save a data structure without requirement for loading it.
      BOOST_SERIALIZATION_SPLIT_MEMBER();

      //! @}

    };//end class T_Regular_triangulation_3_serialized_vertex
    
    /**
       \addPackageComponent{Triangulations_extensions_3,
     
       \class T_Regular_triangulation_3_serialized
     
       \brief 3D Triangulation from CGAL enriched with serialization functionality.

       \tparam RegularTriangulation3 A Model of the 3D Triangulation from the CGAL Library.
       }
    */
    template <class RegularTriangulation3, 
	      class RegularTriangulation3SerializedVertex = 
	      T_Regular_triangulation_3_serialized_vertex<RegularTriangulation3>, 
	      class RegularTriangulation3SerializedCell = 
	      T_Triangulation_3_serialized_cell<RegularTriangulation3,
						RegularTriangulation3SerializedVertex> >   
    class T_Regular_triangulation_3_serialized : 
      public T_Triangulation_3_serialized<RegularTriangulation3, 
					  RegularTriangulation3SerializedVertex, 
					  RegularTriangulation3SerializedCell>
    {
      
    public:

      typedef T_Regular_triangulation_3_serialized<RegularTriangulation3,
						   RegularTriangulation3SerializedVertex,
						   RegularTriangulation3SerializedCell>  Self;

      typedef T_Triangulation_3_serialized<RegularTriangulation3, 
					   RegularTriangulation3SerializedVertex, 
					   RegularTriangulation3SerializedCell>          Base;

      //! \name Constructors
      //! @{

    public:

      inline T_Regular_triangulation_3_serialized(void);

      template <class InputIterator>
      inline T_Regular_triangulation_3_serialized(InputIterator begin, InputIterator end);

      //! @}


    };// end class T_Regular_triangulation_3_serialized

    //Implementation

    template <class RegularTriangulation3>
    RegularTriangulation3* T_Regular_triangulation_3_serialized_vertex<RegularTriangulation3>::s_T = 0;

    template <class RegularTriangulation3>
    T_Regular_triangulation_3_serialized_vertex<RegularTriangulation3>::
    T_Regular_triangulation_3_serialized_vertex(void)
    {
    }
  
    template <class RegularTriangulation3>
    T_Regular_triangulation_3_serialized_vertex<RegularTriangulation3>::
    T_Regular_triangulation_3_serialized_vertex(typename RegularTriangulation3::Vertex_handle v)
      : m_v(v)
    {
    }
  
    template <class RegularTriangulation3>
    typename RegularTriangulation3::Vertex_handle
    T_Regular_triangulation_3_serialized_vertex<RegularTriangulation3>::
    get_vertex(void)const
    {
      return this->m_v;
    }
  
    template <class RegularTriangulation3>
    const RegularTriangulation3&
    T_Regular_triangulation_3_serialized_vertex<RegularTriangulation3>::
    get_triangulation(void)
    {
      return *Self::s_T;
    }
  
    template <class RegularTriangulation3>
    void
    T_Regular_triangulation_3_serialized_vertex<RegularTriangulation3>::
    set_triangulation(RegularTriangulation3* T)
    {
      Self::s_T = T;
    }
      
    template <class RegularTriangulation3>
    template<class Archive>
    void
    T_Regular_triangulation_3_serialized_vertex<RegularTriangulation3>::
    save(Archive& ar, const unsigned version)const
    {
      double x, y, z, w;
      x = CGAL::to_double(this->m_v->point().point().x());
      y = CGAL::to_double(this->m_v->point().point().y());
      z = CGAL::to_double(this->m_v->point().point().z());
      w = CGAL::to_double(this->m_v->point().weight());
      ar << boost::serialization::make_nvp("x", x);
      ar << boost::serialization::make_nvp("y", y);
      ar << boost::serialization::make_nvp("z", z);
      ar << boost::serialization::make_nvp("w", w);
    }
      
    template <class RegularTriangulation3>
    template<class Archive>
    void
    T_Regular_triangulation_3_serialized_vertex<RegularTriangulation3>::
    load(Archive& ar, const unsigned version)
    {
      double x, y, z, w;
      ar >> boost::serialization::make_nvp("x", x);
      ar >> boost::serialization::make_nvp("y", y);
      ar >> boost::serialization::make_nvp("z", z);
      ar >> boost::serialization::make_nvp("w", w);
      if(Self::s_T != 0)
	this->m_v = Self::s_T->insert(typename RegularTriangulation3::Regular_point
				      (typename RegularTriangulation3::Bare_point(x, y, z), w));
    }

    template <class RegularTriangulation3, class RegularTriangulation3SerializedVertex, class RegularTriangulation3SerializedCell>
    T_Regular_triangulation_3_serialized<RegularTriangulation3, RegularTriangulation3SerializedVertex, RegularTriangulation3SerializedCell>::
    T_Regular_triangulation_3_serialized(void)
      : Base()
    {
    }

    template <class RegularTriangulation3, class RegularTriangulation3SerializedVertex, class RegularTriangulation3SerializedCell>
    template <class InputIterator>
    T_Regular_triangulation_3_serialized<RegularTriangulation3, RegularTriangulation3SerializedVertex, RegularTriangulation3SerializedCell>::
    T_Regular_triangulation_3_serialized(InputIterator begin, InputIterator end)
      : Base(begin, end)
    {
    }

  }//end namespace GT

}//end namespace SBL

#endif
