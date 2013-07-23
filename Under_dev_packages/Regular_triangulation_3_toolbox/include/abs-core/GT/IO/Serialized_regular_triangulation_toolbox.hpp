#ifndef _GT_SERIALIZED_REGULAR_TRIANGULATION_TOOLBOX_HPP_
#define _GT_SERIALIZED_REGULAR_TRIANGULATION_TOOLBOX_HPP_

//! \file Serialized_regular_triangulation_toolbox.hpp
//!
//! \brief Serialized data structures for regular triangulation and Voronoi diagram.
//!
//! \details Dependency level: 0

#ifndef _STL_ASSERT_H_
#define _STL_ASSERT_H_
#include <assert.h>
#endif

#ifndef _STL_UTILITY_
#define _STL_UTILITY_
#include <utility>
#endif

#ifndef _STL_VECTOR_
#define _STL_VECTOR_
#include <vector>
#endif

#ifndef _BOOST_SERIALIZATION_NVP_HPP_
#define _BOOST_SERIALIZATION_NVP_HPP_
#include <boost/serialization/nvp.hpp>
#endif

#ifndef _BOOST_SERIALIZATION_NVP_HPP_
#define _BOOST_SERIALIZATION_SPLIT_MEMBER_HPP_
#include <boost/serialization/split_member.hpp>
#endif


namespace GT{

    //List of classes
    template <class RegularTriangulation>  class T_Serialized_regular_triangulation_toolbox;
    
    //! \class T_Serialized_regular_triangulation_toolbox 
    //! \brief Defines Serialized data structures for Regular triangulation and Voronoi diagram objects.
    template<class _RegularTriangulation>
    class T_Serialized_regular_triangulation_toolbox
    {

      //! \name Public Types
      //! @{
      
    public:

      //! \brief A Model of the 3D Regular triangulation from the CGAL Library.
      typedef _RegularTriangulation               RegularTriangulation;

      //! \brief The class itself.
      typedef T_Serialized_regular_triangulation_toolbox
      <RegularTriangulation>                      Self;

      //! \brief Representation of a vertex in the regular_triangulation.
      typedef typename RegularTriangulation::
      Vertex_handle                                Vertex_handle;

      //! \brief Representation of a cell in the regular_triangulation.
      typedef typename RegularTriangulation::
      Cell_handle                                  Cell_handle;

      //! \brief Representation of an edge in the regular_triangulation.
      //! \details It is a triple (Cell_handle, int, int), where the two
      //! integers are the indices of its source and target vertices
      //! in the associated cell.
      typedef typename RegularTriangulation::
      Edge                                         Edge;

      //! \brief Representation of a facet in the regular_triangulation.
      //! \details It is a pair (Cell_handle, int), where the cell is a
      //! coface of the facet and the integer is the index of the
      //! vertex of the associated cell not in the facet.
      typedef typename RegularTriangulation::
      Facet                                        Facet;

      //! @}
      //! \name Private Types
      //! @{
      
    private:

      typedef typename RegularTriangulation::
      Cell_circulator                               Cell_circulator;

      //! @}
      //! \name Serialized data structures
      //! @{

    public:

      //! \brief Requirement for boost serialization.
      friend class boost::serialization::access;

      struct Serialized_vertex;

      struct Serialized_vertex_with_info;

      template <class SerializedVertex> struct Serialized_edge;

      template <class SerializedVertex> struct Serialized_facet;

      template <class SerializedVertex> struct Serialized_cell;

      template <class SerializedVertex> struct Serialized_Voronoi_vertex;

      template <class SerializedVertex> struct Serialized_Voronoi_edge;

      template <class SerializedVertex> struct Serialized_Voronoi_face;

      //! @}

    };//end class T_Serialized_regular_triangulation_toolbox

    //Implementation

    template<class RegularTriangulation>
    struct 
    T_Serialized_regular_triangulation_toolbox<RegularTriangulation>::
    Serialized_vertex
    {

      //! \name Attributes
      //! @{ 

    private:

      Vertex_handle m_v;

      //! @}
      //! \name Constructors
      //! @{ 

    public:

      Serialized_vertex(const Vertex_handle& v)
	: m_v(v)
      {
      }

      //! @}
      //! \name Serialization
      //! @{

    public:

      template<class Archive> 
      inline void save(Archive& ar, const unsigned version)const
      {
	using boost::serialization::make_nvp;

	std::ostringstream oss;
	for(unsigned i = 0; i < this->m_v->point().point().dimension(); i++)
	  oss << this->m_v->point().point()[i] << " ";
	std::string str = oss.str();
	ar & make_nvp("vertex", str);
	double r = CGAL::to_double(this->m_v->point().weight());
	ar & make_nvp("weight", r);

      }

      template<class Archive> 
      inline void load(Archive& ar, const unsigned version)
      {
	assert(false);
      }
      
      BOOST_SERIALIZATION_SPLIT_MEMBER();

      //! @}

    };// struct Serialized_vertex

    template<class RegularTriangulation>
    struct 
    T_Serialized_regular_triangulation_toolbox<RegularTriangulation>::
    Serialized_vertex_with_info
    {

      //! \name Attributes
      //! @{ 

    private:

      Vertex_handle m_v;

      //! @}
      //! \name Constructors
      //! @{ 

    public:

      Serialized_vertex_with_info(const Vertex_handle& v)
	: m_v(v)
      {
      }

      //! @}
      //! \name Serialization
      //! @{

    public:

      template<class Archive> 
      inline void save(Archive& ar, const unsigned version)const
      {
	using boost::serialization::make_nvp;

	std::ostringstream oss;
	for(unsigned i = 0; i < this->m_v->point().point().dimension(); i++)
	  oss << this->m_v->point().point()[i] << " ";
	std::string str = oss.str();
	ar & make_nvp("vertex", str);
	double r = CGAL::to_double(this->m_v->point().weight());
	ar & make_nvp("weight", r);
	ar << make_nvp("info", this->m_v->info());

      }

      template<class Archive> 
      inline void load(Archive& ar, const unsigned version)
      {
	assert(false);
      }
      
      BOOST_SERIALIZATION_SPLIT_MEMBER();

      //! @}

    };// struct Serialized_vertex_with_info

    template<class RegularTriangulation>
    template <class SerializedVertex>
    struct 
    T_Serialized_regular_triangulation_toolbox<RegularTriangulation>::
    Serialized_edge
    {

      //! \name Attributes
      //! @{ 

    private:

      Edge m_e;

      //! @}
      //! \name Constructors
      //! @{ 

    public:

      Serialized_edge(const Edge& e)
	: m_e(e)
      {
      }

      //! @}
      //! \name Serialization
      //! @{

    public:

      template<class Archive> 
      inline void save(Archive& ar, const unsigned version)const
      {
	using boost::serialization::make_nvp;

	SerializedVertex su(this->m_e.first->vertex(this->m_e.second));
	SerializedVertex sv(this->m_e.first->vertex(this->m_e.third));
	ar & make_nvp("source", su);
	ar & make_nvp("target", sv);
      }

      template<class Archive> 
      inline void load(Archive& ar, const unsigned version)
      {
	assert(false);
      }
      
      BOOST_SERIALIZATION_SPLIT_MEMBER();

      //! @}

    };// struct Serialized_edge

    template<class RegularTriangulation>
    template <class SerializedVertex>
    struct 
    T_Serialized_regular_triangulation_toolbox<RegularTriangulation>::
    Serialized_facet
    {

      //! \name Attributes
      //! @{ 

    private:

      Facet m_f;

      //! @}
      //! \name Constructors
      //! @{ 

    public:

      Serialized_facet(const Facet& f)
	: m_f(f)
      {
      }

      //! @}
      //! \name Serialization
      //! @{

    public:

      template<class Archive> 
      inline void save(Archive& ar, const unsigned version)const
      {
	using boost::serialization::make_nvp;

	SerializedVertex sv1(this->m_f.first->vertex((this->m_f.second + 1) % 4));
	SerializedVertex sv2(this->m_f.first->vertex((this->m_f.second + 2) % 4));
	SerializedVertex sv3(this->m_f.first->vertex((this->m_f.second + 3) % 4));
	ar & make_nvp("v_1", sv1);
	ar & make_nvp("v_2", sv2);
	ar & make_nvp("v_3", sv3);
      }

      template<class Archive> 
      inline void load(Archive& ar, const unsigned version)
      {
	assert(false);
      }
      
      BOOST_SERIALIZATION_SPLIT_MEMBER();

      //! @}

    };// struct Serialized_facet

    template<class RegularTriangulation>  
    template <class SerializedVertex>
    struct 
    T_Serialized_regular_triangulation_toolbox<RegularTriangulation>::
    Serialized_cell
    {

      //! \name Attributes
      //! @{ 

    private:

      Cell_handle m_c;

      //! @}
      //! \name Constructors
      //! @{ 

    public:

      Serialized_cell(const Cell_handle& c)
	: m_c(c)
      {
      }

      //! @}
      //! \name Serialization
      //! @{

    public:

      template<class Archive> 
      inline void save(Archive& ar, const unsigned version)const
      {
	using boost::serialization::make_nvp;

	SerializedVertex sv1(this->m_c->vertex(0));
	SerializedVertex sv2(this->m_c->vertex(1));
	SerializedVertex sv3(this->m_c->vertex(2));
	SerializedVertex sv4(this->m_c->vertex(3));
	ar & make_nvp("v_1", sv1);
	ar & make_nvp("v_2", sv2);
	ar & make_nvp("v_3", sv3);
	ar & make_nvp("v_4", sv3);
      }

      template<class Archive> 
      inline void load(Archive& ar, const unsigned version)
      {
	assert(false);
      }
      
      BOOST_SERIALIZATION_SPLIT_MEMBER();

      //! @}

    };// struct Serialized_cell

    template<class RegularTriangulation>
    template <class SerializedVertex>
    struct 
    T_Serialized_regular_triangulation_toolbox<RegularTriangulation>::
    Serialized_Voronoi_vertex
    {

      //! \name Attributes
      //! @{ 

    private:

      Cell_handle                 m_c;

      const RegularTriangulation* m_t_ptr;

      //! @}
      //! \name Constructors
      //! @{ 

    public:

      Serialized_Voronoi_vertex(const Cell_handle& c, const RegularTriangulation& RT)
	: m_c(c),
	  m_t_ptr(&RT)
      {
      }

      //! @}
      //! \name Serialization
      //! @{

    public:

      template<class Archive> 
      inline void save(Archive& ar, const unsigned version)const
      {
	using boost::serialization::make_nvp;

	std::ostringstream oss;
	oss << this->m_t_ptr->dual(this->m_c) << " ";
	std::string str = oss.str();
	ar & make_nvp("Voronoi_vertex", str);
	Serialized_cell<SerializedVertex> sc(this->m_c);
	ar & make_nvp("Dual_cell", sc);
      }

      template<class Archive> 
      inline void load(Archive& ar, const unsigned version)
      {
	assert(false);
      }
      
      BOOST_SERIALIZATION_SPLIT_MEMBER();

      //! @}

    };// struct Serialized_Voronoi_vertex

    template<class RegularTriangulation>
    template <class SerializedVertex>
    struct 
    T_Serialized_regular_triangulation_toolbox<RegularTriangulation>::
    Serialized_Voronoi_edge
    {

      //! \name Attributes
      //! @{ 

    private:

      Facet                       m_f;

      const RegularTriangulation* m_t_ptr;

      //! @}
      //! \name Constructors
      //! @{ 

    public:

      Serialized_Voronoi_edge(const Facet& f, const RegularTriangulation& RT)
	: m_f(f),
	  m_t_ptr(&RT)
      {
      }

      //! @}
      //! \name Serialization
      //! @{

    public:

      template<class Archive> 
      inline void save(Archive& ar, const unsigned version)const
      {
	using boost::serialization::make_nvp;
	
	Serialized_Voronoi_vertex<Serialized_vertex> su(this->m_f.first, *this->m_t_ptr);
	Serialized_Voronoi_vertex<Serialized_vertex> sv(this->m_f.first->neighbor(this->m_f.second), *this->m_t_ptr);
	ar & make_nvp("source", su);
	ar & make_nvp("target", sv);
	Serialized_facet<SerializedVertex> sf(this->m_f);
	ar & make_nvp("Dual_facet", sf);
      }

      template<class Archive> 
      inline void load(Archive& ar, const unsigned version)
      {
	assert(false);
      }
      
      BOOST_SERIALIZATION_SPLIT_MEMBER();

      //! @}

    };// struct Serialized_Voronoi_edge

    template<class RegularTriangulation>
    template <class SerializedVertex>
    struct 
    T_Serialized_regular_triangulation_toolbox<RegularTriangulation>::
    Serialized_Voronoi_face
    {

      //! \name Attributes
      //! @{ 

    private:

      Edge                        m_e;

      const RegularTriangulation* m_t_ptr;

      //! @}
      //! \name Constructors
      //! @{ 

    public:

      Serialized_Voronoi_face(const Edge& e, const RegularTriangulation& RT)
	: m_e(e),
	  m_t_ptr(&RT)
      {
      }

      //! @}
      //! \name Serialization
      //! @{

    public:

      template<class Archive> 
      inline void save(Archive& ar, const unsigned version)const
      {
	using boost::serialization::make_nvp;
	
	Cell_circulator it(this->m_e);
	Cell_circulator end = it;
	unsigned n = 0;
	do
	  {
	    n++;
	    it++;
	  }
	while(it != end);
	ar & make_nvp("number_of_bounding_Voronoi_vertices", n);
	
	do
	  {
	    Serialized_Voronoi_vertex<Serialized_vertex> sv(it, *this->m_t_ptr);
	    ar & make_nvp("bounding_Voronoi_vertex", sv);
	    it++;
	  }
	while(it != end);
	Serialized_edge<SerializedVertex> se(this->m_e);
	ar & make_nvp("Dual_edge", se);
      }

      template<class Archive> 
      inline void load(Archive& ar, const unsigned version)
      {
	assert(false);
      }
      
      BOOST_SERIALIZATION_SPLIT_MEMBER();

      //! @}

    };// struct Serialized_Voronoi_face

  };//end namespace GT

#endif
