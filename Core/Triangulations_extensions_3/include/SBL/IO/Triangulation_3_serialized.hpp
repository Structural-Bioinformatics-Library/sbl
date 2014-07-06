#ifndef _SBL_GT_IO_TRIANGULATION_3_SERIALIZED_HPP_
#define _SBL_GT_IO_TRIANGULATION_3_SERIALIZED_HPP_

/** \file Triangulation_3_serialized.hpp
   \brief Traits class defining serializable data structures for simplices of a 3D Triangulation of CGAL.
   \author Tom Dreyfus
   \details 
   <b>Namespace</b>: GT\n

   <b>Dependency level</b>: 0\n

   <b>Dependency list</b>: None\n
 
   <b>External Dependency list</b> : 

   \li boost/serialization

   \li CGAL
*/

#ifndef _BOOST_SERIALIZATION_NVP_HPP_
#define _BOOST_SERIALIZATION_NVP_HPP_
#include <boost/serialization/nvp.hpp>
#endif

#ifndef _BOOST_SERIALIZATION_LIST_HPP_
#define _BOOST_SERIALIZATION_LIST_HPP_
#include <boost/serialization/list.hpp>
#endif

#ifndef _BOOST_SERIALIZATION_SPLIT_MEMBER_HPP_
#define _BOOST_SERIALIZATION_SPLIT_MEMBER_HPP_
#include <boost/serialization/split_member.hpp>
#endif

#ifndef _CGAL_UTILITY_H_
#define _CGAL_UTILITY_H_
#include <CGAL/utility.h>
#endif

//! \cond
using namespace boost::serialization;
//! \endcond

namespace SBL
{

  namespace GT
  {

    //List of classes
    template <class Triangulation3>                           class T_Triangulation_3_serialized_vertex;
    template <class Triangulation3, 
	      class Triangulation3SerializedVertexBase>       class T_Triangulation_3_serialized_vertex_with_info;
    template <class Triangulation3, class BaseSerialized, 
	      class Triangulation3SerializedVertexBase>       class T_Triangulation_3_serialized_vertex_with_base;

    template <class Triangulation3, 
	      class Triangulation3SerializedVertex>           class T_Triangulation_3_serialized_cell;
    template <class Triangulation3, 
	      class Triangulation3SerializedVertex, 
	      class Triangulation3SerializedCellBase>         class T_Triangulation_3_serialized_cell_with_info;
    template <class Triangulation3, class BaseSerialized, 
	      class Triangulation3SerializedVertex, 
	      class Triangulation3SerializedCellBase>         class T_Triangulation_3_serialized_cell_with_base;
    template <class Triangulation3, 
	      class Triangulation3SerializedVertex, 
	      class Triangulation3SerializedCell>             class T_Triangulation_3_serialized;
    
    /**
       \addPackageInternalComponent{Triangulations_extensions_3,
     
       \class T_Triangulation_3_serialized_vertex
     
       \brief Vertex from a 3D Triangulation of CGAL enriched with serialization functionality.

       \tparam Triangulation3 A Model of the 3D Triangulation from the CGAL Library.
       }
    */
    template<class Triangulation3>
    class T_Triangulation_3_serialized_vertex

    {

      //Types

    public:

      typedef T_Triangulation_3_serialized_vertex<Triangulation3> Self;

      //! \name Attributes
      //! @{

    protected:

      typename Triangulation3::Vertex_handle m_v;

      static Triangulation3*                 s_T;

      //! @}
      //! \name Constructors
      //! @{
      
    public:

      //! Constructor for input serialization
      inline T_Triangulation_3_serialized_vertex(void);

      //! Constructor for output serialization
      inline T_Triangulation_3_serialized_vertex(typename Triangulation3::Vertex_handle v);

      //! @}
      //! \name Settings
      //! @{

    public:

      inline typename Triangulation3::Vertex_handle get_vertex(void)const;

      static inline Triangulation3& get_triangulation(void);

      static inline void set_triangulation(Triangulation3* T);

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

    };//end class T_Triangulation_3_serialized_vertex
    
    /**
       \addPackageInternalComponent{Triangulations_extensions_3,
     
       \class T_Triangulation_3_serialized_vertex_with_info
     
       \brief Vertex with info from a 3D Triangulation of CGAL enriched with serialization functionality.

       \tparam Triangulation3 A Model of the 3D Triangulation from the CGAL Library.
       }
    */
    template<class Triangulation3,
	     class Triangulation3SerializedVertexBase =  T_Triangulation_3_serialized_vertex<Triangulation3> >
    class T_Triangulation_3_serialized_vertex_with_info : 
      public Triangulation3SerializedVertexBase

    {

      // Types
    
    public:

      typedef Triangulation3SerializedVertexBase                                  Base;

      typedef T_Triangulation_3_serialized_vertex_with_info<Triangulation3,
							    Triangulation3SerializedVertexBase> Self;

      //! @}
      //! \name Constructors
      //! @{

    public:

      //! Constructor for input serialization
      inline T_Triangulation_3_serialized_vertex_with_info(void);

      //! Constructor for output serialization
      inline T_Triangulation_3_serialized_vertex_with_info(typename Triangulation3::Vertex_handle v);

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

    };//end class T_Triangulation_3_serialized_vertex_with_info


    /**
       \addPackageInternalComponent{Triangulations_extensions_3,
     
       \class T_Triangulation_3_serialized_vertex_with_base
     
       \brief Vertex with a base from a 3D Triangulation of CGAL enriched with serialization functionality.

       \tparam Triangulation3 A Model of the 3D Triangulation from the CGAL Library.
       }
    */
    template<class Triangulation3, class BaseSerialized,
	     class Triangulation3SerializedVertexBase =  T_Triangulation_3_serialized_vertex<Triangulation3> >
    class T_Triangulation_3_serialized_vertex_with_base : 
      public Triangulation3SerializedVertexBase

    {

      // Types
    
    public:

      typedef Triangulation3SerializedVertexBase                                  Base;

      typedef T_Triangulation_3_serialized_vertex_with_base<Triangulation3, 
							    BaseSerialized,
							    Triangulation3SerializedVertexBase> Self;

      //! @}
      //! \name Constructors
      //! @{

    public:

      //! Constructor for input serialization
      inline T_Triangulation_3_serialized_vertex_with_base(void);

      //! Constructor for output serialization
      inline T_Triangulation_3_serialized_vertex_with_base(typename Triangulation3::Vertex_handle v);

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

    };//end class T_Triangulation_3_serialized_vertex_with_base
    
    /**
       \addPackageInternalComponent{Triangulations_extensions_3,
     
       \class T_Triangulation_3_serialized_cell
     
       \brief Cell from a 3D Triangulation of CGAL enriched with serialization functionality.

       \tparam Triangulation3 A Model of the 3D Triangulation from the CGAL Library.
       }
    */
    template<class Triangulation3, 
	     class Triangulation3SerializedVertex = T_Triangulation_3_serialized_vertex<Triangulation3> >
    class T_Triangulation_3_serialized_cell

    {

      //Types

    public:

      typedef T_Triangulation_3_serialized_cell<Triangulation3,
						Triangulation3SerializedVertex> Self;

      //! \name Attributes
      //! @{

    protected:

      typename Triangulation3::Cell_handle   m_c;

      //! @}
      //! \name Constructors
      //! @{

    public:

      //! Constructor for input serialization
      inline T_Triangulation_3_serialized_cell(void);

      //! Constructor for output serialization
      inline T_Triangulation_3_serialized_cell(typename Triangulation3::Cell_handle c);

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

    };//end class T_Triangulation_3_serialized_cell
    
    /**
       \addPackageInternalComponent{Triangulations_extensions_3,
     
       \class T_Triangulation_3_serialized_cell_with_info
     
       \brief Cell with info from a 3D Triangulation of CGAL enriched with serialization functionality.

       \tparam Triangulation3 A Model of the 3D Triangulation from the CGAL Library.
       }
    */
    template<class Triangulation3,
	     class Triangulation3SerializedVertex =
	     T_Triangulation_3_serialized_vertex<Triangulation3>,
	     class Triangulation3SerializedCellBase =  
	     T_Triangulation_3_serialized_cell<Triangulation3, Triangulation3SerializedVertex> >
    class T_Triangulation_3_serialized_cell_with_info : 
      public Triangulation3SerializedCellBase

    {

      // Types
    
    public:

      typedef Triangulation3SerializedCellBase                                  Base;

      typedef T_Triangulation_3_serialized_cell_with_info<Triangulation3,
							  Triangulation3SerializedVertex,
							  Triangulation3SerializedCellBase> Self;

      //! @}
      //! \name Constructors
      //! @{

    public:

      //! Constructor for input serialization
      inline T_Triangulation_3_serialized_cell_with_info(void);

      //! Constructor for output serialization
      inline T_Triangulation_3_serialized_cell_with_info(typename Triangulation3::Cell_handle c);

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

    };//end class T_Triangulation_3_serialized_cell_with_info


    /**
       \addPackageInternalComponent{Triangulations_extensions_3,
     
       \class T_Triangulation_3_serialized_cell_with_base
     
       \brief Cell with a base from a 3D Triangulation of CGAL enriched with serialization functionality.

       \tparam Triangulation3 A Model of the 3D Triangulation from the CGAL Library.
       }
    */
    template<class Triangulation3, class BaseSerialized,
	     class Triangulation3SerializedVertex =
	     T_Triangulation_3_serialized_vertex<Triangulation3>,
	     class Triangulation3SerializedCellBase =  
	     T_Triangulation_3_serialized_cell<Triangulation3, Triangulation3SerializedVertex> >
    class T_Triangulation_3_serialized_cell_with_base : 
      public Triangulation3SerializedCellBase

    {

      // Types
    
    public:

      typedef Triangulation3SerializedCellBase                                  Base;

      typedef T_Triangulation_3_serialized_cell_with_base<Triangulation3, 
							  BaseSerialized,
							  Triangulation3SerializedVertex,
							  Triangulation3SerializedCellBase> Self;

      //! @}
      //! \name Constructors
      //! @{

    public:

      //! Constructor for input serialization
      inline T_Triangulation_3_serialized_cell_with_base(void);

      //! Constructor for output serialization
      inline T_Triangulation_3_serialized_cell_with_base(typename Triangulation3::Cell_handle c);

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

    };//end class T_Triangulation_3_serialized_cell_with_base

    /**
       \addPackageComponent{Triangulations_extensions_3,
     
       \class T_Triangulation_3_serialized
     
       \brief 3D Triangulation from CGAL enriched with serialization functionality.

       \tparam Triangulation3 A Model of the 3D Triangulation from the CGAL Library.
       }
    */
    template<class Triangulation3, 
	     class Triangulation3SerializedVertex = 
	     T_Triangulation_3_serialized_vertex<Triangulation3>, 
	     class Triangulation3SerializedCell = 
	     T_Triangulation_3_serialized_cell<Triangulation3, Triangulation3SerializedVertex> >
    class T_Triangulation_3_serialized : public Triangulation3

    {
      
    public:

      typedef T_Triangulation_3_serialized<Triangulation3,
					   Triangulation3SerializedVertex,
					   Triangulation3SerializedCell>  Self;

      typedef Triangulation3                                  Base;

    private:

      struct Edge_serialized;

      struct Facet_serialized;

      //! \name Constructors
      //! @{

    public:

      inline T_Triangulation_3_serialized(void);

      template <class InputIterator>
      inline T_Triangulation_3_serialized(InputIterator begin, InputIterator end);

      //! @}
      //! \name Serialization
      //! @{

    public:
      
      friend class access;
      
      //! \brief Serialize in an archive this data structure.
      template<class Archive> void save(Archive& ar, const unsigned version)const;
      
      //! \brief Load an archive in this data structure.
      template<class Archive> void load(Archive& ar, const unsigned version);
            
      //! \brief Allow to save a data structure without requirement for loading it.
      BOOST_SERIALIZATION_SPLIT_MEMBER();

      //! @}

    };//end class T_Triangulation_3_serialized

    //Implementation

    template <class Triangulation3>
    Triangulation3* T_Triangulation_3_serialized_vertex<Triangulation3>::s_T = 0;
  
    template <class Triangulation3>
    T_Triangulation_3_serialized_vertex<Triangulation3>::
    T_Triangulation_3_serialized_vertex(void)
    {
    }
  
    template <class Triangulation3>
    T_Triangulation_3_serialized_vertex<Triangulation3>::
    T_Triangulation_3_serialized_vertex(typename Triangulation3::Vertex_handle v)
      : m_v(v)
    {
    }

    template <class Triangulation3>
    typename Triangulation3::Vertex_handle 
    T_Triangulation_3_serialized_vertex<Triangulation3>::
    get_vertex(void)const
    {
      return this->m_v;
    }

    template <class Triangulation3>
    Triangulation3& 
    T_Triangulation_3_serialized_vertex<Triangulation3>::
    get_triangulation(void)
    {
      return *Self::s_T;
    }
  
    template <class Triangulation3>
    void
    T_Triangulation_3_serialized_vertex<Triangulation3>::
    set_triangulation(Triangulation3* T)
    {
      Self::s_T = T;
    }
      
    template <class Triangulation3>
    template<class Archive>
    void
    T_Triangulation_3_serialized_vertex<Triangulation3>::
    save(Archive& ar, const unsigned version)const
    {
      double x, y, z;
      x = CGAL::to_double(this->m_v->point().x());
      y = CGAL::to_double(this->m_v->point().y());
      z = CGAL::to_double(this->m_v->point().z());
      ar << boost::serialization::make_nvp("x", x);
      ar << boost::serialization::make_nvp("y", y);
      ar << boost::serialization::make_nvp("z", z);
    }
      
    template <class Triangulation3>
    template<class Archive>
    void
    T_Triangulation_3_serialized_vertex<Triangulation3>::
    load(Archive& ar, const unsigned version)
    {
      double x, y, z;
      ar >> boost::serialization::make_nvp("x", x);
      ar >> boost::serialization::make_nvp("y", y);
      ar >> boost::serialization::make_nvp("z", z);
      if(Self::s_T != 0)
	this->m_v = Self::s_T->insert(typename Triangulation3::Point(x, y, z));
    }

    template <class Triangulation3, class Triangulation3SerializedVertexBase>
    T_Triangulation_3_serialized_vertex_with_info<Triangulation3, Triangulation3SerializedVertexBase>::
    T_Triangulation_3_serialized_vertex_with_info(void)
      : Base()
    {
    }
  
    template <class Triangulation3, class Triangulation3SerializedVertexBase>
    T_Triangulation_3_serialized_vertex_with_info<Triangulation3, Triangulation3SerializedVertexBase>::
    T_Triangulation_3_serialized_vertex_with_info(typename Triangulation3::Vertex_handle v)
      : Base(v)
    {
    }
      
    template <class Triangulation3, class Triangulation3SerializedVertexBase>
    template<class Archive>
    void
    T_Triangulation_3_serialized_vertex_with_info<Triangulation3, Triangulation3SerializedVertexBase>::
    save(Archive& ar, const unsigned version)const
    {
      ar << boost::serialization::make_nvp("base", boost::serialization::base_object<Base>(*this));
      ar <<  boost::serialization::make_nvp("info", this->m_v->info());
    }
      
    template <class Triangulation3, class Triangulation3SerializedVertexBase>
    template<class Archive>
    void
    T_Triangulation_3_serialized_vertex_with_info<Triangulation3, Triangulation3SerializedVertexBase>::
    load(Archive& ar, const unsigned version)
    {
      ar >> boost::serialization::make_nvp("base", boost::serialization::base_object<Base>(*this));
      ar >>  boost::serialization::make_nvp("info", this->m_v->info());  
    }

    template <class Triangulation3, class BaseSerialized, class Triangulation3SerializedVertexBase>
    T_Triangulation_3_serialized_vertex_with_base<Triangulation3, BaseSerialized, Triangulation3SerializedVertexBase>::
    T_Triangulation_3_serialized_vertex_with_base(void)
      : Base()
    {
    }
  
    template <class Triangulation3, class BaseSerialized, class Triangulation3SerializedVertexBase>
    T_Triangulation_3_serialized_vertex_with_base<Triangulation3, BaseSerialized, Triangulation3SerializedVertexBase>::
    T_Triangulation_3_serialized_vertex_with_base(typename Triangulation3::Vertex_handle v)
      : Base(v)
    {
    }
      
    template <class Triangulation3, class BaseSerialized, class Triangulation3SerializedVertexBase>
    template<class Archive>
    void
    T_Triangulation_3_serialized_vertex_with_base<Triangulation3, BaseSerialized, Triangulation3SerializedVertexBase>::
    save(Archive& ar, const unsigned version)const
    {
      ar << boost::serialization::make_nvp("base_1", boost::serialization::base_object<Base>(*this));
      ar <<  boost::serialization::make_nvp("base_2", *(const BaseSerialized*)(&*this->m_v));
    }
      
    template <class Triangulation3, class BaseSerialized, class Triangulation3SerializedVertexBase>
    template<class Archive>
    void
    T_Triangulation_3_serialized_vertex_with_base<Triangulation3, BaseSerialized, Triangulation3SerializedVertexBase>::
    load(Archive& ar, const unsigned version)
    {
      ar >> boost::serialization::make_nvp("base_1", boost::serialization::base_object<Base>(*this));
      ar >>  boost::serialization::make_nvp("base_2", *(BaseSerialized*)this->m_v);
    }

    template <class Triangulation3, class Triangulation3SerializedVertex>
    T_Triangulation_3_serialized_cell<Triangulation3, 
				      Triangulation3SerializedVertex>::
    T_Triangulation_3_serialized_cell(void)
    {
    }
  
    template <class Triangulation3, class Triangulation3SerializedVertex>
    T_Triangulation_3_serialized_cell<Triangulation3, 
				      Triangulation3SerializedVertex>::
    T_Triangulation_3_serialized_cell(typename Triangulation3::Cell_handle c)
      : m_c(c)
    {
    }
      
    template <class Triangulation3, class Triangulation3SerializedVertex>
    template<class Archive>
    void
    T_Triangulation_3_serialized_cell<Triangulation3, 
				      Triangulation3SerializedVertex>::
    save(Archive& ar, const unsigned version)const
    {
      for(unsigned i = 0; i < 4; i++)
	{
	  Triangulation3SerializedVertex v(this->m_c->vertex(i));
	  ar << boost::serialization::make_nvp("vertex", v);
	}
    }
      
    template <class Triangulation3, class Triangulation3SerializedVertex>
    template<class Archive>
    void
    T_Triangulation_3_serialized_cell<Triangulation3, 
				      Triangulation3SerializedVertex>::
    load(Archive& ar, const unsigned version)
    {
      for(unsigned i = 0; i < 4; i++)
	{
	  Triangulation3SerializedVertex v;
	  ar >> boost::serialization::make_nvp("vertex", v);
	}
    }

    template <class Triangulation3, class Triangulation3SerializedVertex, class Triangulation3SerializedCellBase>
    T_Triangulation_3_serialized_cell_with_info<Triangulation3, Triangulation3SerializedVertex, Triangulation3SerializedCellBase>::
    T_Triangulation_3_serialized_cell_with_info(void)
      : Base()
    {
    }
  
    template <class Triangulation3, class Triangulation3SerializedVertex, class Triangulation3SerializedCellBase>
    T_Triangulation_3_serialized_cell_with_info<Triangulation3, Triangulation3SerializedVertex, Triangulation3SerializedCellBase>::
    T_Triangulation_3_serialized_cell_with_info(typename Triangulation3::Cell_handle c)
      : Base(c)
    {
    }
      
    template <class Triangulation3, class Triangulation3SerializedVertex, class Triangulation3SerializedCellBase>
    template<class Archive>
    void
    T_Triangulation_3_serialized_cell_with_info<Triangulation3, Triangulation3SerializedVertex, Triangulation3SerializedCellBase>::
    save(Archive& ar, const unsigned version)const
    {
      ar << boost::serialization::make_nvp("base", boost::serialization::base_object<Base>(*this));
      ar <<  boost::serialization::make_nvp("info", this->m_c->info());
    }
      
    template <class Triangulation3, class Triangulation3SerializedVertex, class Triangulation3SerializedCellBase>
    template<class Archive>
    void
    T_Triangulation_3_serialized_cell_with_info<Triangulation3, Triangulation3SerializedVertex, Triangulation3SerializedCellBase>::
    load(Archive& ar, const unsigned version)
    {
      ar >> boost::serialization::make_nvp("base", boost::serialization::base_object<Base>(*this));
      ar >>  boost::serialization::make_nvp("info", this->m_c->info());  
    }

    template <class Triangulation3, class BaseSerialized, class Triangulation3SerializedVertex, class Triangulation3SerializedCellBase>
    T_Triangulation_3_serialized_cell_with_base<Triangulation3, BaseSerialized, Triangulation3SerializedVertex, Triangulation3SerializedCellBase>::
    T_Triangulation_3_serialized_cell_with_base(void)
      : Base()
    {
    }
  
    template <class Triangulation3, class BaseSerialized, class Triangulation3SerializedVertex, class Triangulation3SerializedCellBase>
    T_Triangulation_3_serialized_cell_with_base<Triangulation3, BaseSerialized, Triangulation3SerializedVertex, Triangulation3SerializedCellBase>::
    T_Triangulation_3_serialized_cell_with_base(typename Triangulation3::Cell_handle c)
      : Base(c)
    {
    }
      
    template <class Triangulation3, class BaseSerialized, class Triangulation3SerializedVertex, class Triangulation3SerializedCellBase>
    template<class Archive>
    void
    T_Triangulation_3_serialized_cell_with_base<Triangulation3, BaseSerialized, Triangulation3SerializedVertex, Triangulation3SerializedCellBase>::
    save(Archive& ar, const unsigned version)const
    {
      ar << boost::serialization::make_nvp("base_1", boost::serialization::base_object<Base>(*this));
      ar <<  boost::serialization::make_nvp("base_2", *(BaseSerialized*)this->m_c);
    }
      
    template <class Triangulation3, class BaseSerialized, class Triangulation3SerializedVertex, class Triangulation3SerializedCellBase>
    template<class Archive>
    void
    T_Triangulation_3_serialized_cell_with_base<Triangulation3, BaseSerialized, Triangulation3SerializedVertex, Triangulation3SerializedCellBase>::
    load(Archive& ar, const unsigned version)
    {
      ar >> boost::serialization::make_nvp("base_1", boost::serialization::base_object<Base>(*this));
      ar >>  boost::serialization::make_nvp("base_2", *(BaseSerialized*)this->m_c);
    }

    template<class Triangulation3, class Triangulation3SerializedVertex, class Triangulation3SerializedCell>
    struct T_Triangulation_3_serialized<Triangulation3, Triangulation3SerializedVertex, Triangulation3SerializedCell>::
      Edge_serialized
    {

      //! \name Attributes
      //! @{

    private:

      Triangulation3SerializedVertex m_v1;
      Triangulation3SerializedVertex m_v2;

      //! @}
      //! \name Constructors
      //! @{

    public:

      //! Constructor for input serialization
      Edge_serialized(void)
      {
      }

      //! Constructor for output serialization
      Edge_serialized(const typename Base::Edge& e)
	: m_v1(e.first->vertex(e.second)),
	  m_v2(e.first->vertex(e.third))
      {
      }

      //! @}
      //! \name Serialization
      //! @{

    public:
      
      friend class access;
      
      //! \brief Serialize in an archive this data structure.
      template<class Archive> void save(Archive& ar, const unsigned version)const
      {
	ar << boost::serialization::make_nvp("vertex", this->m_v1);
	ar << boost::serialization::make_nvp("vertex", this->m_v2);
      }
      
      //! \brief Load an archive in this data structure.
      template<class Archive> void load(Archive& ar, const unsigned version)
      {
	ar >> boost::serialization::make_nvp("vertex", this->m_v1);
	ar >> boost::serialization::make_nvp("vertex", this->m_v2);    
      }
            
      //! \brief Allow to save a data structure without requirement for loading it.
      BOOST_SERIALIZATION_SPLIT_MEMBER();

      //! @}

    };//end struct Edge_serialized

    template<class Triangulation3, class Triangulation3SerializedVertex, class Triangulation3SerializedCell>
    struct T_Triangulation_3_serialized<Triangulation3, Triangulation3SerializedVertex, Triangulation3SerializedCell>::
      Facet_serialized
    {

      //! \name Attributes
      //! @{

    private:

      Triangulation3SerializedVertex m_v1;
      Triangulation3SerializedVertex m_v2;
      Triangulation3SerializedVertex m_v3;

      //! @}
      //! \name Constructors
      //! @{

    public:

      //! Constructor for input serialization
      Facet_serialized(void)
      {
      }

      //! Constructor for output serialization
      Facet_serialized(const typename Base::Facet& f)
	: m_v1(f.first->vertex((f.second + 1) % 4)),
	  m_v2(f.first->vertex((f.second + 2) % 4)),
	  m_v3(f.first->vertex((f.second + 3) % 4))
      {
      }

      //! @}
      //! \name Serialization
      //! @{

    public:
      
      friend class access;
      
      //! \brief Serialize in an archive this data structure.
      template<class Archive> void save(Archive& ar, const unsigned version)const
      {
	ar << boost::serialization::make_nvp("vertex", this->m_v1);
	ar << boost::serialization::make_nvp("vertex", this->m_v2);
	ar << boost::serialization::make_nvp("vertex", this->m_v3);
      }
      
      //! \brief Load an archive in this data structure.
      template<class Archive> void load(Archive& ar, const unsigned version)
      {
	ar >> boost::serialization::make_nvp("vertex", this->m_v1);
	ar >> boost::serialization::make_nvp("vertex", this->m_v2);   
	ar >> boost::serialization::make_nvp("vertex", this->m_v3);    
      }
            
      //! \brief Allow to save a data structure without requirement for loading it.
      BOOST_SERIALIZATION_SPLIT_MEMBER();

      //! @}

    };//end struct Facet_serialized

    template <class Triangulation3, class Triangulation3SerializedVertex, class Triangulation3SerializedCell>
    T_Triangulation_3_serialized<Triangulation3, Triangulation3SerializedVertex, Triangulation3SerializedCell>::
    T_Triangulation_3_serialized(void)
      : Base()
    {
    }

    template <class Triangulation3, class Triangulation3SerializedVertex, class Triangulation3SerializedCell>
    template <class InputIterator>
    T_Triangulation_3_serialized<Triangulation3, Triangulation3SerializedVertex, Triangulation3SerializedCell>::
    T_Triangulation_3_serialized(InputIterator begin, InputIterator end)
      : Base(begin, end)
    {
    }
      
    template <class Triangulation3, class Triangulation3SerializedVertex, class Triangulation3SerializedCell>
    template<class Archive>
    void
    T_Triangulation_3_serialized<Triangulation3, Triangulation3SerializedVertex, Triangulation3SerializedCell>::
    save(Archive& ar, const unsigned version)const
    {
      std::list<Triangulation3SerializedVertex> vertices;
      for(typename Base::Finite_vertices_iterator 
	    it = Base::finite_vertices_begin(); it != Base::finite_vertices_end(); it++)
	vertices.push_back(Triangulation3SerializedVertex(it));
      ar << boost::serialization::make_nvp("finite_vertices", vertices);
      std::list<Edge_serialized> edges;
      for(typename Base::Finite_edges_iterator 
	    it = Base::finite_edges_begin(); it != Base::finite_edges_end(); it++)
	edges.push_back(*it);
      ar << boost::serialization::make_nvp("finite_edges", edges);
      std::list<Facet_serialized> facets;
      for(typename Base::Finite_facets_iterator 
	    it = Base::finite_facets_begin(); it != Base::finite_facets_end(); it++)
	facets.push_back(*it);
      ar << boost::serialization::make_nvp("finite_facets", facets);
      std::list<Triangulation3SerializedCell> cells;
      for(typename Base::Finite_cells_iterator 
	    it = Base::finite_cells_begin(); it != Base::finite_cells_end(); it++)
	cells.push_back(Triangulation3SerializedCell(it));
      ar << boost::serialization::make_nvp("finite_cells", cells);
    }
      
    template <class Triangulation3, class Triangulation3SerializedVertex, class Triangulation3SerializedCell>
    template<class Archive>
    void
    T_Triangulation_3_serialized<Triangulation3, Triangulation3SerializedVertex, Triangulation3SerializedCell>::
    load(Archive& ar, const unsigned version)
    {
      Triangulation3SerializedVertex::set_triangulation(this);
      std::list<Triangulation3SerializedVertex> vertices;
      std::list<Edge_serialized>                edges;
      std::list<Facet_serialized>               facets;
      std::list<Triangulation3SerializedCell>   cells;
      ar >> boost::serialization::make_nvp("finite_vertices", vertices);
      ar >> boost::serialization::make_nvp("finite_edges", edges);
      ar >> boost::serialization::make_nvp("finite_facets", facets);
      ar >> boost::serialization::make_nvp("finite_cells", cells);  
    }

  }//end namespace GT

}//end namespace SBL

#endif
