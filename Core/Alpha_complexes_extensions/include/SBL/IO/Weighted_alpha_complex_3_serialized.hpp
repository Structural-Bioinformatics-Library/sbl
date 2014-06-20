#ifndef _SBL_IO_WEIGHTED_ALPHA_COMPLEX_3_SERIALIZED_HPP_
#define _SBL_IO_WEIGHTED_ALPHA_COMPLEX_3_SERIALIZED_HPP_

/** \file Weighted_alpha_complex_3_serialized.hpp
   \brief Traits class defining serializable data structures for simplices of a 3D Regular Triangulation of CGAL.
   \author Tom Dreyfus
   \details 
   <b>Namespace</b>: GT\n

   <b>Dependency level</b>: 2\n

   <b>Dependency list</b>:

   \li SBL/IO/Regular_triangulation_3_serialized.hpp
 
   <b>External Dependency list</b> : 

   \li boost/serialization

   \li CGAL
*/

#ifndef _SBL_IO_REGULAR_TRIANGULATION_3_SERIALIZED_HPP_
#include <SBL/IO/Regular_triangulation_3_serialized.hpp>
#endif

#ifndef _BOOST_SERIALIZATION_BASE_OBJECT_HPP_
#define _BOOST_SERIALIZATION_BASE_OBJECT_HPP_
#include <boost/serialization/base_object.hpp>
#endif

//! \cond
using namespace boost::serialization;
//! \endcond

namespace SBL
{

  namespace GT
  {

    //List of classes
    template <class WeightedAlphaComplex3>                   class T_Weighted_alpha_complex_3_serialized_vertex;
    template <class WeightedAlphaComplex3, 
	      class WeightedAlphaComplex3SerializedVertex>   class T_Weighted_alpha_complex_3_serialized_cell;
    template <class WeightedAlphaComplex3, 
	      class WeightedAlphaComplex3SerializedVertex, 
	      class WeightedAlphaComplex3SerializedCell>     class T_Weighted_alpha_complex_3_serialized;
    
    /**
       \addPackageInternalComponent{Alpha_complexes_extensions,
     
       \class T_Weighted_alpha_complex_3_serialized_vertex
     
       \brief Vertex from a 3D Regular Triangulation of CGAL enriched with serialization functionality.

       \tparam WeightedAlphaComplex3 A Model of the 3D Triangulation from the CGAL Library.
       }
    */
    template<class WeightedAlphaComplex3>
    class T_Weighted_alpha_complex_3_serialized_vertex
      : public T_Regular_triangulation_3_serialized_vertex<WeightedAlphaComplex3>
    {

      //Types

    public:

      typedef T_Weighted_alpha_complex_3_serialized_vertex<WeightedAlphaComplex3> Self;

      typedef T_Regular_triangulation_3_serialized_vertex<WeightedAlphaComplex3>  Base;

      //! @}
      //! \name Constructors
      //! @{

    public:

      //! Constructor for input serialization
      inline T_Weighted_alpha_complex_3_serialized_vertex(void);

      //! Constructor for output serialization
      inline T_Weighted_alpha_complex_3_serialized_vertex(typename WeightedAlphaComplex3::Vertex_handle v);

      //! @}
      //! \name Settings
      //! @{

    public:

      static inline const WeightedAlphaComplex3& get_alpha_complex(void);

      static inline void set_alpha_complex(WeightedAlphaComplex3* T);

      //! @}
      //! \name Serialization
      //! @{

    public:
      
      friend class access;
      
      //! \brief Serialize in an archive this data structure.
      template<class Archive> inline void save(Archive& ar, typename boost::serialization::version_type version)const;
      
      //! \brief Load an archive in this data structure.
      template<class Archive> inline void load(Archive& ar, typename boost::serialization::version_type version);
            
      //! \brief Allow to save a data structure without requirement for loading it.
      BOOST_SERIALIZATION_SPLIT_MEMBER();

      //! @}

    };//end class T_Weighted_alpha_complex_3_serialized_vertex
    
    /**
       \addPackageInternalComponent{Alpha_complexes_extensions,
     
       \class T_Weighted_alpha_complex_3_serialized_cell
     
       \brief Cell from a Weighted alpha-complex of CGAL enriched with serialization functionality.

       \tparam WeightedAlphaComplex3 A Model of the 3D Weighted alpha-complex from the CGAL Library.
       }
    */
    template<class WeightedAlphaComplex3, 
	     class WeightedAlphaComplex3SerializedVertex = 
	     T_Weighted_alpha_complex_3_serialized_vertex<WeightedAlphaComplex3> >
    class T_Weighted_alpha_complex_3_serialized_cell
      : public T_Triangulation_3_serialized_cell<WeightedAlphaComplex3,
						 WeightedAlphaComplex3SerializedVertex>

    {

      //Types

    public:

      typedef T_Weighted_alpha_complex_3_serialized_cell
      <WeightedAlphaComplex3, WeightedAlphaComplex3SerializedVertex>            Self;

      typedef T_Triangulation_3_serialized_cell
      <WeightedAlphaComplex3, WeightedAlphaComplex3SerializedVertex>            Base;

      //! \name Attributes
      //! @{

    protected:

      static const WeightedAlphaComplex3*                 s_T;

      //! @}
      //! \name Constructors
      //! @{

    public:

      //! Constructor for input serialization
      inline T_Weighted_alpha_complex_3_serialized_cell(void);

      //! Constructor for output serialization
      inline T_Weighted_alpha_complex_3_serialized_cell(typename WeightedAlphaComplex3::Cell_handle c);

      //! @}
      //! \name Settings
      //! @{

    public:

      static inline void set_alpha_complex(const WeightedAlphaComplex3* T);

      //! @}
      //! \name Serialization
      //! @{

    public:
      
      friend class access;
      
      //! \brief Serialize in an archive this data structure.
      template<class Archive> inline void save(Archive& ar, typename boost::serialization::version_type version)const;
      
      //! \brief Load an archive in this data structure.
      template<class Archive> inline void load(Archive& ar, typename boost::serialization::version_type version);
            
      //! \brief Allow to save a data structure without requirement for loading it.
      BOOST_SERIALIZATION_SPLIT_MEMBER();

      //! @}

    };//end class T_Weighted_alpha_complex_3_serialized_cell
    
    /**
       \addPackageComponent{Alpha_complexes_extensions,
     
       \class T_Weighted_alpha_complex_3_serialized
     
       \brief 3D Triangulation from CGAL enriched with serialization functionality.

       \tparam Regular2Triangulation3 A Model of the 3D Triangulation from the CGAL Library.
       }
    */
    template <class WeightedAlphaComplex3, 
	      class WeightedAlphaComplex3SerializedVertex = 
	      T_Weighted_alpha_complex_3_serialized_vertex<WeightedAlphaComplex3>, 
	      class WeightedAlphaComplex3SerializedCell = 
	      T_Weighted_alpha_complex_3_serialized_cell<WeightedAlphaComplex3,
							 WeightedAlphaComplex3SerializedVertex> >   
    class T_Weighted_alpha_complex_3_serialized : 
      public WeightedAlphaComplex3
    {
      
    public:

      typedef T_Weighted_alpha_complex_3_serialized<WeightedAlphaComplex3,
						    WeightedAlphaComplex3SerializedVertex,
						    WeightedAlphaComplex3SerializedCell>  Self;

      typedef WeightedAlphaComplex3                                                       Base;

      typedef typename Base::FT                                                           FT;

      typedef typename Base::Triangulation                                                Triangulation;

    private:

      struct Edge_serialized;

      struct Facet_serialized;

      //! \name Constructors
      //! @{

    public:

      inline T_Weighted_alpha_complex_3_serialized(const FT& alpha = 0.);

      inline T_Weighted_alpha_complex_3_serialized(Triangulation& T, const FT& alpha = 0.);

      template <class InputIterator>
      inline T_Weighted_alpha_complex_3_serialized(InputIterator begin, InputIterator end,
						   const FT& alpha = 0.);

      //! @}
      //! \name Serialization
      //! @{

    public:
      
      friend class access;
      
      //! \brief Serialize in an archive this data structure.
      template<class Archive> void save(Archive& ar, typename boost::serialization::version_type version)const;
      
      //! \brief Load an archive in this data structure.
      template<class Archive> void load(Archive& ar, typename boost::serialization::version_type version);
            
      //! \brief Allow to save a data structure without requirement for loading it.
      BOOST_SERIALIZATION_SPLIT_MEMBER();

      //! @}


    };// end class T_Weighted_alpha_complex_3_serialized

    //Implementation

    template <class WeightedAlphaComplex3>
    T_Weighted_alpha_complex_3_serialized_vertex<WeightedAlphaComplex3>::
    T_Weighted_alpha_complex_3_serialized_vertex(void)
    {
    }
  
    template <class WeightedAlphaComplex3>
    T_Weighted_alpha_complex_3_serialized_vertex<WeightedAlphaComplex3>::
    T_Weighted_alpha_complex_3_serialized_vertex(typename WeightedAlphaComplex3::Vertex_handle v)
      : Base(v)
    {
    }
  
    template <class WeightedAlphaComplex3>
    const WeightedAlphaComplex3&
    T_Weighted_alpha_complex_3_serialized_vertex<WeightedAlphaComplex3>::
    get_alpha_complex(void)
    {
      return Base::get_triangulation();
    }
  
    template <class WeightedAlphaComplex3>
    void
    T_Weighted_alpha_complex_3_serialized_vertex<WeightedAlphaComplex3>::
    set_alpha_complex(WeightedAlphaComplex3* T)
    {
      Base::set_triangulation(T);
    }
      
    template <class WeightedAlphaComplex3>
    template<class Archive>
    void
    T_Weighted_alpha_complex_3_serialized_vertex<WeightedAlphaComplex3>::
    save(Archive& ar, typename boost::serialization::version_type version)const
    {
      std::string status;
      switch(Self::get_alpha_complex().classify(Base::get_vertex()))
	{
	case WeightedAlphaComplex3::EXTERIOR : status = "EXTERIOR"; break;
	case WeightedAlphaComplex3::SINGULAR : status = "SINGULAR"; break;
	case WeightedAlphaComplex3::REGULAR  : status = "REGULAR"; break;
	case WeightedAlphaComplex3::INTERIOR : status = "INTERIOR"; break;
	}
      ar << boost::serialization::make_nvp("classification", status);
      ar << boost::serialization::make_nvp("base", boost::serialization::base_object<Base>(*this));
    }
      
    template <class WeightedAlphaComplex3>
    template<class Archive>
    void
    T_Weighted_alpha_complex_3_serialized_vertex<WeightedAlphaComplex3>::
    load(Archive& ar, typename boost::serialization::version_type version)
    {
      std::string status;
      ar >> boost::serialization::make_nvp("classification", status);
      ar >> boost::serialization::make_nvp("base", boost::serialization::base_object<Base>(*this));
    }

    template <class WeightedAlphaComplex3, class WeightedAlphaComplex3SerializedVertex>
    const WeightedAlphaComplex3* T_Weighted_alpha_complex_3_serialized_cell
    <WeightedAlphaComplex3, WeightedAlphaComplex3SerializedVertex>::s_T = NULL;

    template <class WeightedAlphaComplex3, class WeightedAlphaComplex3SerializedVertex>
    T_Weighted_alpha_complex_3_serialized_cell<WeightedAlphaComplex3, WeightedAlphaComplex3SerializedVertex>::
    T_Weighted_alpha_complex_3_serialized_cell(void)
    {
    }
  
    template <class WeightedAlphaComplex3, class WeightedAlphaComplex3SerializedVertex>
    T_Weighted_alpha_complex_3_serialized_cell<WeightedAlphaComplex3, WeightedAlphaComplex3SerializedVertex>::
    T_Weighted_alpha_complex_3_serialized_cell(typename WeightedAlphaComplex3::Cell_handle c)
      : Base(c)
    {
    }
  
    template <class WeightedAlphaComplex3, class WeightedAlphaComplex3SerializedVertex>
    void
    T_Weighted_alpha_complex_3_serialized_cell<WeightedAlphaComplex3, WeightedAlphaComplex3SerializedVertex>::
    set_alpha_complex(const WeightedAlphaComplex3* T)
    {
      Self::s_T = T;
    }
      
    template <class WeightedAlphaComplex3, class WeightedAlphaComplex3SerializedVertex>
    template<class Archive>
    void
    T_Weighted_alpha_complex_3_serialized_cell<WeightedAlphaComplex3, WeightedAlphaComplex3SerializedVertex>::
    save(Archive& ar, typename boost::serialization::version_type version)const
    {
      if(Self::s_T->classify(this->m_c) == WeightedAlphaComplex3::EXTERIOR)
	return;

      std::string status;
      switch(Self::s_T->classify(this->m_c))
	{
	case WeightedAlphaComplex3::SINGULAR : status = "SINGULAR"; break;
	case WeightedAlphaComplex3::REGULAR  : status = "REGULAR"; break;
	case WeightedAlphaComplex3::INTERIOR : status = "INTERIOR"; break;
	case WeightedAlphaComplex3::EXTERIOR : assert(false);
	}
      ar << boost::serialization::make_nvp("classification", status);
      ar << boost::serialization::make_nvp("base", boost::serialization::base_object<Base>(*this));
    }
      
    template <class WeightedAlphaComplex3, class WeightedAlphaComplex3SerializedVertex>
    template<class Archive>
    void
    T_Weighted_alpha_complex_3_serialized_cell<WeightedAlphaComplex3, 
					       WeightedAlphaComplex3SerializedVertex>::
    load(Archive& ar, typename boost::serialization::version_type version)
    {
      std::string status;
      ar >> boost::serialization::make_nvp("classification", status);
      ar >> boost::serialization::make_nvp("base", boost::serialization::base_object<Base>(*this));
    }

    template<class WeightedAlphaComplex3, class WeightedAlphaComplex3SerializedVertex, class WeightedAlphaComplex3SerializedCell>
    struct T_Weighted_alpha_complex_3_serialized<WeightedAlphaComplex3, WeightedAlphaComplex3SerializedVertex, WeightedAlphaComplex3SerializedCell>::
      Edge_serialized
    {

      //! \name Attributes
      //! @{

    private:

      WeightedAlphaComplex3SerializedVertex m_v1;
      WeightedAlphaComplex3SerializedVertex m_v2;
      typename Base::Edge                   m_e;
      static const WeightedAlphaComplex3*   s_T;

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
	  m_v2(e.first->vertex(e.third)),
	  m_e(e)
      {
      }

      //! @}
      //! \name Settings
      //! @{

    public:

      static inline void set_alpha_complex(const WeightedAlphaComplex3* T)
      {
	s_T = T;
      }

      //! @}
      //! \name Serialization
      //! @{

    public:
      
      friend class access;
      
      //! \brief Serialize in an archive this data structure.
      template<class Archive> void save(Archive& ar, typename boost::serialization::version_type version)const
      {
	if(s_T->classify(this->m_e) == WeightedAlphaComplex3::EXTERIOR)
	  return;

	std::string status;
	switch(s_T->classify(this->m_e))
	  {
	  case WeightedAlphaComplex3::SINGULAR : status = "SINGULAR"; break;
	  case WeightedAlphaComplex3::REGULAR  : status = "REGULAR"; break;
	  case WeightedAlphaComplex3::INTERIOR : status = "INTERIOR"; break;
	  case WeightedAlphaComplex3::EXTERIOR : assert(false);
	  }
	ar << boost::serialization::make_nvp("classification", status);
	ar << boost::serialization::make_nvp("vertex", this->m_v1);
	ar << boost::serialization::make_nvp("vertex", this->m_v2);
      }
      
      //! \brief Load an archive in this data structure.
      template<class Archive> void load(Archive& ar, typename boost::serialization::version_type version)
      {
	std::string status;
	ar >> boost::serialization::make_nvp("classification", status);
	ar >> boost::serialization::make_nvp("vertex", this->m_v1);
	ar >> boost::serialization::make_nvp("vertex", this->m_v2);    
      }
            
      //! \brief Allow to save a data structure without requirement for loading it.
      BOOST_SERIALIZATION_SPLIT_MEMBER();

      //! @}

    };//end struct Edge_serialized

    template<class WeightedAlphaComplex3, class WeightedAlphaComplex3SerializedVertex, class WeightedAlphaComplex3SerializedCell>
    const WeightedAlphaComplex3*
    T_Weighted_alpha_complex_3_serialized<WeightedAlphaComplex3, 
					  WeightedAlphaComplex3SerializedVertex, 
					  WeightedAlphaComplex3SerializedCell>::Edge_serialized::s_T = NULL;

    template<class WeightedAlphaComplex3, class WeightedAlphaComplex3SerializedVertex, class WeightedAlphaComplex3SerializedCell>
    struct T_Weighted_alpha_complex_3_serialized<WeightedAlphaComplex3, WeightedAlphaComplex3SerializedVertex, WeightedAlphaComplex3SerializedCell>::
      Facet_serialized
    {

      //! \name Attributes
      //! @{

    private:

      WeightedAlphaComplex3SerializedVertex m_v1;
      WeightedAlphaComplex3SerializedVertex m_v2;
      WeightedAlphaComplex3SerializedVertex m_v3;
      typename Base::Facet                  m_f;
      static const WeightedAlphaComplex3*   s_T;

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
	  m_v3(f.first->vertex((f.second + 3) % 4)),
	  m_f(f)
      {
      }

      //! @}
      //! \name Settings
      //! @{

    public:

      static inline void set_alpha_complex(const WeightedAlphaComplex3* T)
      {
	s_T = T;
      }

      //! @}
      //! \name Serialization
      //! @{

    public:
      
      friend class access;
      
      //! \brief Serialize in an archive this data structure.
      template<class Archive> void save(Archive& ar, typename boost::serialization::version_type version)const
      {
	if(s_T->classify(this->m_f) == WeightedAlphaComplex3::EXTERIOR)
	  return;

	std::string status;
	switch(s_T->classify(this->m_f))
	  {
	  case WeightedAlphaComplex3::SINGULAR : status = "SINGULAR"; break;
	  case WeightedAlphaComplex3::REGULAR  : status = "REGULAR"; break;
	  case WeightedAlphaComplex3::INTERIOR : status = "INTERIOR"; break;
	  case WeightedAlphaComplex3::EXTERIOR : assert(false);
	  }
	ar << boost::serialization::make_nvp("classification", status);
	ar << boost::serialization::make_nvp("vertex", this->m_v1);
	ar << boost::serialization::make_nvp("vertex", this->m_v2);
	ar << boost::serialization::make_nvp("vertex", this->m_v3);
      }
      
      //! \brief Load an archive in this data structure.
      template<class Archive> void load(Archive& ar, typename boost::serialization::version_type version)
      {
	std::string status;
	ar >> boost::serialization::make_nvp("classification", status);
	ar >> boost::serialization::make_nvp("vertex", this->m_v1);
	ar >> boost::serialization::make_nvp("vertex", this->m_v2);   
	ar >> boost::serialization::make_nvp("vertex", this->m_v3);    
      }
            
      //! \brief Allow to save a data structure without requirement for loading it.
      BOOST_SERIALIZATION_SPLIT_MEMBER();

      //! @}

    };//end struct Facet_serialized

    template<class WeightedAlphaComplex3, class WeightedAlphaComplex3SerializedVertex, class WeightedAlphaComplex3SerializedCell>
    const WeightedAlphaComplex3*
    T_Weighted_alpha_complex_3_serialized<WeightedAlphaComplex3, 
					  WeightedAlphaComplex3SerializedVertex, 
					  WeightedAlphaComplex3SerializedCell>::Facet_serialized::s_T = NULL;

    template <class WeightedAlphaComplex3, class WeightedAlphaComplex3SerializedVertex, class WeightedAlphaComplex3SerializedCell>
    T_Weighted_alpha_complex_3_serialized<WeightedAlphaComplex3, WeightedAlphaComplex3SerializedVertex, WeightedAlphaComplex3SerializedCell>::
    T_Weighted_alpha_complex_3_serialized(const FT& alpha)
      : Base(alpha)
    {
    }

    template <class WeightedAlphaComplex3, class WeightedAlphaComplex3SerializedVertex, class WeightedAlphaComplex3SerializedCell>
    T_Weighted_alpha_complex_3_serialized<WeightedAlphaComplex3, WeightedAlphaComplex3SerializedVertex, WeightedAlphaComplex3SerializedCell>::
    T_Weighted_alpha_complex_3_serialized(Triangulation& T, const FT& alpha)
      : Base(T, alpha)
    {
    }

    template <class WeightedAlphaComplex3, class WeightedAlphaComplex3SerializedVertex, class WeightedAlphaComplex3SerializedCell>
    template <class InputIterator>
    T_Weighted_alpha_complex_3_serialized<WeightedAlphaComplex3, WeightedAlphaComplex3SerializedVertex, WeightedAlphaComplex3SerializedCell>::
    T_Weighted_alpha_complex_3_serialized(InputIterator begin, InputIterator end, const FT& alpha)
      : Base(begin, end, alpha)
    {
    }
      
    template <class WeightedAlphaComplex3, class WeightedAlphaComplex3SerializedVertex, class WeightedAlphaComplex3SerializedCell>
    template<class Archive>
    void
    T_Weighted_alpha_complex_3_serialized<WeightedAlphaComplex3, WeightedAlphaComplex3SerializedVertex, WeightedAlphaComplex3SerializedCell>::
    save(Archive& ar, typename boost::serialization::version_type version)const
    {
      WeightedAlphaComplex3SerializedVertex::set_alpha_complex(const_cast<Self*>(this));
      WeightedAlphaComplex3SerializedCell::set_alpha_complex(this);
      Edge_serialized::set_alpha_complex(this);
      Facet_serialized::set_alpha_complex(this);
      std::list<WeightedAlphaComplex3SerializedVertex> vertices;
      for(typename Base::Finite_vertices_iterator 
	    it = Base::finite_vertices_begin(); it != Base::finite_vertices_end(); it++)
	vertices.push_back(WeightedAlphaComplex3SerializedVertex(it));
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
      std::list<WeightedAlphaComplex3SerializedCell> cells;
      for(typename Base::Finite_cells_iterator 
	    it = Base::finite_cells_begin(); it != Base::finite_cells_end(); it++)
	cells.push_back(WeightedAlphaComplex3SerializedCell(it));
      ar << boost::serialization::make_nvp("finite_cells", cells);
    }
      
    template <class WeightedAlphaComplex3, class WeightedAlphaComplex3SerializedVertex, class WeightedAlphaComplex3SerializedCell>
    template<class Archive>
    void
    T_Weighted_alpha_complex_3_serialized<WeightedAlphaComplex3, WeightedAlphaComplex3SerializedVertex, WeightedAlphaComplex3SerializedCell>::
    load(Archive& ar, typename boost::serialization::version_type version)
    {
      WeightedAlphaComplex3SerializedVertex::set_alpha_complex(this);
      std::list<WeightedAlphaComplex3SerializedVertex> vertices;
      std::list<Edge_serialized>                edges;
      std::list<Facet_serialized>               facets;
      std::list<WeightedAlphaComplex3SerializedCell>   cells;
      ar >> boost::serialization::make_nvp("finite_vertices", vertices);
      ar >> boost::serialization::make_nvp("finite_edges", edges);
      ar >> boost::serialization::make_nvp("finite_facets", facets);
      ar >> boost::serialization::make_nvp("finite_cells", cells);  
    }

  }//end namespace GT

}//end namespace SBL

#endif
