#ifndef _UNION_OF_BALLS_BOUNDARY_3_MODULE_HPP_
#define _UNION_OF_BALLS_BOUNDARY_3_MODULE_HPP_

/**
   \file Union_of_balls_boundary_3_module.hpp

   \brief Application's module for building the alpha-complex of a molecular model

   \author Tom Dreyfus
 */

#ifndef _BOOST_PROGRAM_OPTIONS_HPP_
#define _BOOST_PROGRAM_OPTIONS_HPP_
#include <boost/program_options.hpp>
#endif

#ifndef _SBL_MODULES_MODULE_BASE_HPP_
#include <SBL/Modules/Module_base.hpp>
#endif

#ifndef _SBL_GT_UNION_OF_BALLS_BOUNDARY_3_BUILDER_HPP_
#include <SBL/GT/Union_of_balls_boundary_3_builder.hpp>
#endif

namespace SBL
{

  namespace Modules
  {

    //List of classes
    template <class ModuleTraits, class ExactNT> class T_Union_of_balls_boundary_3_module;

    /**
       \addModule{Union_of_balls_boundary_3, T_Union_of_balls_boundary_3_module,
       Application's module for building the alpha-complex of a molecular model.,

       \details

       Computes the boundary of the union of the input 3D balls / particles.

      The boundary of the union of balls\, which consists of
      spherical polygons bounded by circle arcs themselves bounded by
      points\, is represented using the <a
      href="http://doc.cgal.org/latest/HalfedgeDS/index.html">Halfedge
      Data Structure</a> of the CGAL library: each spherical cap is
      represented by a face\, each face being possibly bounded by one
      or more oriented edges called the halfedges. When two faces are
      adjacent\, they share a common edge represented by two halfedges
      with opposite orientations.

      The package \refPackage{Union_of_balls_boundary_3} provides the
      class
      SBL::GT::T_Union_of_balls_boundary_3_data_structure<\TParam{WeightedAlphaComplex3}\,
      \TParam{bool IS_CCW}\, \TParam{HalfedgeDSBase}> for
      representing this halfedge data structure. The first template
      parameter is the representation of the \eql{\alpha}-complex of
      the input data. The second parameter is a tag determining the
      orientation of all the half-edges around a face (by default\, the
      face lies to the left of the bounding half-edges). Finally\, the
      third parameter is the base class for the used halfedge data structure
      (a base minimal structure is given by default).

       \tparam ModuleTraits Traits class for the module (see \refUserManual{Union_of_balls_boundary_3} user's manual).

       \tparam ExactNT Optional parameter for the exact number type used with the filtered algebraic kernel.

       \tparam ModuleInput should define get_alpha_complex
       }
    */
    template <class ModuleTraits, class ExactNT = CGAL::Gmpq>
    class T_Union_of_balls_boundary_3_module : public SBL::Modules::Module_base
    {

      //Types

    public:

      typedef T_Union_of_balls_boundary_3_module<ModuleTraits, ExactNT>             Self;

      typedef SBL::Modules::Module_base                                             Base;

      //! \name Traits Requirements
      //! @{

    public:

      //! Model of the boundary of an union of 3D balls.
      typedef typename ModuleTraits::Union_of_balls_boundary_3     Union_of_balls_boundary_3;

      //! Model of the alpha-complex.
      typedef typename Union_of_balls_boundary_3::Weighted_alpha_complex_3              Alpha_complex;

      //! @}
      //! \name Internal Types
      //! @{

      private:

      typedef SBL::GT::T_Union_of_balls_boundary_3_builder 
      <Union_of_balls_boundary_3, ExactNT>                                              Union_of_balls_boundary_3_builder;

      //! @}
      //! \name Attributes
      //! @{

    private:

      //! Input
      Alpha_complex*                m_alpha_complex;
      

      //! Output boundaries
      Union_of_balls_boundary_3*    m_boundary;

      //! @}
      //! \name Constructors
      //! @{
    
    public:
  
      //! Constructs the module.
      inline T_Union_of_balls_boundary_3_module(void);
  
      //! Constructs the module.
      inline T_Union_of_balls_boundary_3_module(const Self& other);

      //! \cond INTERNAL_PUBLIC_METHODS \brief Destructs the alpha-complex.
      inline ~T_Union_of_balls_boundary_3_module(void);
      //! \endcond

      inline Self* clone(void)const;

      //! @}
      //! \name Accessors
      //! @{
    
    public:

      inline Alpha_complex*& get_alpha_complex(void);

      //! Const access to the alpha-complex.
      inline const Union_of_balls_boundary_3& get_boundary(void)const;

      //! Access to the alpha-complex.
      inline Union_of_balls_boundary_3& get_boundary(void);

      //! @}
      //! \name Requirements
      //! @{
    
    public:

      inline std::string get_name(void)const;

      //! Report high-level statistics on the built alpha-complex.
      inline void statistics(std::ostream& out);

      //! Report the alpha-complex in an output file.
      inline void report(const std::string& prefix);

      inline bool is_runnable(void)const;

      //! \brief Run the module by building the boundary of balls represented by the input alpha-complex.
      inline void run(Alpha_complex& alpha_complex);

      inline void run(bool verbose, std::ostream& out);

      inline void reset(void);

      //! @}

    };//end class T_Union_of_balls_boundary_3_module
  
    //Implementation

    template <class ModuleTraits, class ExactNT>
    T_Union_of_balls_boundary_3_module<ModuleTraits, ExactNT>::
    T_Union_of_balls_boundary_3_module(void)
      : m_alpha_complex(NULL),
	m_boundary(NULL)
    {
    }

    template <class ModuleTraits, class ExactNT>
    T_Union_of_balls_boundary_3_module<ModuleTraits, ExactNT>::
    T_Union_of_balls_boundary_3_module(const Self& other)
      : m_alpha_complex(NULL),
	m_boundary(NULL)
    {
    }
  
    //! \cond INTERNAL_PUBLIC_METHODS
    template <class ModuleTraits, class ExactNT>
    T_Union_of_balls_boundary_3_module<ModuleTraits, ExactNT>::
    ~T_Union_of_balls_boundary_3_module(void)
    {
      if(this->m_boundary != NULL)
	delete this->m_boundary;
      this->m_boundary = NULL;
    }
    //! \endcond

    template <class ModuleTraits, class ExactNT>
    T_Union_of_balls_boundary_3_module<ModuleTraits, ExactNT>*
    T_Union_of_balls_boundary_3_module<ModuleTraits, ExactNT>::
    clone(void)const
    {
      return new Self(*this);
    }

    template <class ModuleTraits, class ExactNT>
    typename T_Union_of_balls_boundary_3_module<ModuleTraits, ExactNT>::Alpha_complex*&
    T_Union_of_balls_boundary_3_module<ModuleTraits, ExactNT>::
    get_alpha_complex(void)
    {
      return this->m_alpha_complex;
    }

    template <class ModuleTraits, class ExactNT>
    const typename T_Union_of_balls_boundary_3_module<ModuleTraits, ExactNT>::Union_of_balls_boundary_3&
    T_Union_of_balls_boundary_3_module<ModuleTraits, ExactNT>::
    get_boundary(void)const
    {
      assert(this->m_boundary != NULL);
      return *this->m_boundary;
    }

    template <class ModuleTraits, class ExactNT>
    typename T_Union_of_balls_boundary_3_module<ModuleTraits, ExactNT>::Union_of_balls_boundary_3&
    T_Union_of_balls_boundary_3_module<ModuleTraits, ExactNT>::
    get_boundary(void)
    {
      assert(this->m_boundary != NULL);
      return *this->m_boundary;
    }

    template <class ModuleTraits, class ExactNT>
    bool
    T_Union_of_balls_boundary_3_module<ModuleTraits, ExactNT>::
    is_runnable(void)const
    {
      return this->m_alpha_complex != NULL;
    }

    template <class ModuleTraits, class ExactNT>
    void
    T_Union_of_balls_boundary_3_module<ModuleTraits, ExactNT>::
    run(Alpha_complex& alpha_complex)
    {
      if(this->m_boundary != NULL)
	delete this->m_boundary;
      this->m_boundary = new Union_of_balls_boundary_3(alpha_complex);
      Union_of_balls_boundary_3_builder()(*this->m_boundary);
    }

    template <class ModuleTraits, class ExactNT>
    void
    T_Union_of_balls_boundary_3_module<ModuleTraits, ExactNT>::
    run(bool verbose, std::ostream& out)
    {
      this->run(*this->get_alpha_complex());
    }

    template <class ModuleTraits, class ExactNT>
    void
    T_Union_of_balls_boundary_3_module<ModuleTraits, ExactNT>::
    reset(void)
    {
      this->m_alpha_complex = NULL;
    }

    template <class ModuleTraits, class ExactNT>
    std::string
    T_Union_of_balls_boundary_3_module<ModuleTraits, ExactNT>::
    get_name(void)const
    {
      return "SBL::Modules::T_Union_of_balls_boundary_3_module";
    }

    template <class ModuleTraits, class ExactNT>
    void
    T_Union_of_balls_boundary_3_module<ModuleTraits, ExactNT>::
    statistics(std::ostream& out)
    {
      if(this->m_boundary == NULL)
	return;

      out << "Number of items on the boundary: " << std::endl;
      out << "-- (vertices / halfedges / faces): ";
      out << this->get_boundary().size_of_vertices() << " ";
      out << this->get_boundary().size_of_halfedges() << " " ;
      out << this->get_boundary().size_of_faces() << std::endl; 

    }

    template <class ModuleTraits, class ExactNT>
    void
    T_Union_of_balls_boundary_3_module<ModuleTraits, ExactNT>::
    report(const std::string& prefix)
    {
      //nothing to report for the moment
      assert(false);
    }

  }//end namespace Modules

}//end namespace SBL

#endif
