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
#ifndef _SBL_MODULES_UNION_OF_BALLS_BOUNDARY_3_MODULE_HPP_
#define _SBL_MODULES_UNION_OF_BALLS_BOUNDARY_3_MODULE_HPP_

/**
   \file Union_of_balls_boundary_3_module.hpp

   \brief Module building the boundary of the union of input 3D balls.

   \author Fredereic Cazals and Tom Dreyfus

   \details 

   <b>Namespace</b>: Modules\n

   <b>Dependency level</b>: 0\n

   <b>Dependency list</b>: None\n
 
   <b>External Dependency list</b> :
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

#ifndef _SBL_IO_UNION_OF_BALLS_BOUNDARY_3_MOLECULAR_VIEW_HPP_
#include <SBL/IO/Union_of_balls_boundary_3_molecular_view.hpp>
#endif

#ifndef _SBL_IO_VMD_VIEWER_HPP_
#include <SBL/IO/VMD_viewer.hpp>
#endif

#ifndef _SBL_IO_PYMOL_VIEWER_HPP_
#include <SBL/IO/PyMOL_viewer.hpp>
#endif

#ifndef _SBL_IO_CHIMERAX_VIEWER_HPP_
#include <SBL/IO/ChimeraX_viewer.hpp>
#endif

namespace SBL
{

  namespace Modules
  {

    //List of classes
    template <class ModuleTraits, class ExactNT> class T_Union_of_balls_boundary_3_module;

    /**
       \sbl_add_module{Union_of_balls_boundary_3,T_Union_of_balls_boundary_3_module,
       Module building the boundary of the union of input 3D balls.,
       Module building the boundary of the union of input 3D balls
       \details The boundary of the union of balls\, which consists of
      spherical polygons bounded by circle arcs themselves bounded by
      points\, is represented using the <a
      href="http://doc.cgal.org/latest/HalfedgeDS/index.html">Halfedge
      Data Structure</a> of the CGAL library: each spherical cap is
      represented by a face\, each face being possibly bounded by one
      or more oriented edges called the halfedges. When two faces are
      adjacent\, they share a common edge represented by two halfedges
      with opposite orientations.

      The package \sbl_ref_package{Union_of_balls_boundary_3} provides the
      class
      SBL::GT::T_Union_of_balls_boundary_3_data_structure<\sbl_tparam{WeightedAlphaComplex3}\,
      \sbl_tparam{bool IS_CCW}\, \sbl_tparam{HalfedgeDSBase}> for
      representing this halfedge data structure. The first template
      parameter is the representation of the \sbl_eql{\alpha}-complex of
      the input data. The second parameter is a tag determining the
      orientation of all the half-edges around a face (by default\, the
      face lies to the left of the bounding half-edges). Finally\, the
      third parameter is the base class for the used halfedge data structure
      (a base minimal structure is given by default).

      The input is the \sbl_eql{\alpha}-complex of the input 3D balls and
      can be set with the method
      SBL::Modules::T_Union_of_balls_boundary_3_module::get_alpha_complex
      that returns a reference to a pointer over the input
      \sbl_eql{\alpha}-complex.

      The output boundary is accessible using the method
      SBL::Modules::T_Union_of_balls_boundary_3_module::get_boundary

       \tparam ModuleTraits Traits class defining the types
       SBL::Modules::T_Union_of_balls_boundary_3_module::Union_of_balls_boundary_3.

       \tparam ExactNT Optional parameter for the exact number type used with the filtered algebraic kernel (<a href="http://doc.cgal.org/latest/Number_types/index.html">CGAL::Gmpq</a> by default).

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

      //! \copydoc SBL::GT::T_Union_of_balls_boundary_3_data_structure
      typedef typename ModuleTraits::Union_of_balls_boundary_3     Union_of_balls_boundary_3;

      //! \name Other Types
      //! @{

    public:

      //! \copydoc SBL::GT::T_Union_of_balls_boundary_3_data_structure::Weighted_alpha_complex_3
      typedef typename Union_of_balls_boundary_3::Weighted_alpha_complex_3              Alpha_complex;

    private:
      

      //! \copydoc SBL::GT::T_Union_of_balls_boundary_3_builder
      typedef SBL::GT::T_Union_of_balls_boundary_3_builder 
      <Union_of_balls_boundary_3, ExactNT>                                              Union_of_balls_boundary_3_builder;

      //! @}
      //! \name Attributes
      //! @{

    private:

      //! Input \sbl_eql{\alpha}-complex representing the union of the input 3D balls.
      Alpha_complex*                m_alpha_complex;
      
      //! Output boundary of  the union of the input 3D balls.
      Union_of_balls_boundary_3*    m_boundary;

      static std::string            s_molecular_viewer_name;
    
      //! \cond INTERNAL_PUBLIC_METHODS

      //! @}
      //! \name Constructors / Destructors
      //! @{
        
    public:
  
      //! Constructs the module with default parameters, and no input / output.
      inline T_Union_of_balls_boundary_3_module(void);
  
      //! Constructs the module by cloning the parameters but not the input / output.
      inline T_Union_of_balls_boundary_3_module(const Self& other);

      //! Destructs the output boundary.
      inline ~T_Union_of_balls_boundary_3_module(void);

      //! \endcond

      //! @}
      //! \name Input Accessors
      //! @{
    
    public:

      //! Reference to a pointer over the input \sbl_eql{\alpha}-complex.
      inline Alpha_complex*& get_alpha_complex(void);

      //! @}
      //! \name Output Accessors
      //! @{
    
    public:

      //! Const reference to the output boundary of the union of the input 3D balls.
      inline const Union_of_balls_boundary_3& get_boundary(void)const;

      //! Reference to the output boundary of the union of the input 3D balls.
      inline Union_of_balls_boundary_3& get_boundary(void);

      //! @}
      //! \name Mandatory Requirements
      //! @{
    
    public:

      //! \copydoc SBL::Modules::Module_base::run
      inline void run(unsigned verbose, std::ostream& out) override;

      //! \copydoc SBL::Modules::Module_base::is_runnable
      inline bool is_runnable(void) const override;

      //! \copydoc SBL::Modules::Module_base::statistics
      inline void statistics(std::ostream& out) override;

      //! \copydoc SBL::Modules::Module_base::get_name
      inline std::string get_name(void) const override;

      //! @}
      //! \name Optional Requirements
      //! @{
    
    public:

      //! \copydoc SBL::Modules::Module_base::add_options
      inline boost::program_options::options_description add_options(void) override;

      //! \copydoc SBL::Modules::Module_base::check_options
      inline bool check_options(std::string& message) const override;

      //! \copydoc SBL::Modules::Module_base::get_output_prefix
      inline std::string get_output_prefix(void) const override;

      //! \copydoc SBL::Modules::Module_base::report
      inline void report(const std::string& prefix) override;

      //! @}
      //! \name Internal Methods
      //! @{
    
    private:

      //! Runs the module by building the boundary from the input \sbl_eql{\alpha}-complex.
      inline void run(Alpha_complex& alpha_complex);

      //! @}

    };//end class T_Union_of_balls_boundary_3_module
  
    //Implementation

    template <class ModuleTraits, class ExactNT>
    std::string T_Union_of_balls_boundary_3_module<ModuleTraits, ExactNT>::s_molecular_viewer_name = "none";

    //! \cond INTERNAL_PUBLIC_METHODS

    template <class ModuleTraits, class ExactNT>
    T_Union_of_balls_boundary_3_module<ModuleTraits, ExactNT>::
    T_Union_of_balls_boundary_3_module(void)
      : Base(),
	m_alpha_complex(NULL),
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
    void
    T_Union_of_balls_boundary_3_module<ModuleTraits, ExactNT>::
    run(unsigned verbose, std::ostream& out)
    {
      this->run(*this->get_alpha_complex());
    }

    template <class ModuleTraits, class ExactNT>
    bool
    T_Union_of_balls_boundary_3_module<ModuleTraits, ExactNT>::
    is_runnable(void)const
    {
      return true;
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
      out << "Number of cavities: " << this->get_boundary().get_number_of_cavities() << std::endl;

    }

    template <class ModuleTraits, class ExactNT>
    std::string
    T_Union_of_balls_boundary_3_module<ModuleTraits, ExactNT>::
    get_name(void)const
    {
      return "Union_of_balls_boundary_3";
    }
    template <class ModuleTraits, class ExactNT>
    boost::program_options::options_description
    T_Union_of_balls_boundary_3_module<ModuleTraits, ExactNT>::
    add_options(void)
    {
      boost::program_options::options_description options("Union of Balls Boundary");
      options.add_options()
	("boundary-viewer",
	 boost::program_options::value<std::string>(&Self::s_molecular_viewer_name)->default_value("none"), "Viewer for the boundary (vmd, pymol, chimerax or none)");
      return options;
    }

    template <class ModuleTraits, class ExactNT>
    bool
    T_Union_of_balls_boundary_3_module<ModuleTraits, ExactNT>::
    check_options(std::string& message)const
    {
      if(Self::s_molecular_viewer_name.compare("none") != 0 && Self::s_molecular_viewer_name.compare("vmd") != 0 && Self::s_molecular_viewer_name.compare("pymol") != 0 && Self::s_molecular_viewer_name.compare("chimerax") != 0)
	{
	  message = "Error: molecular viewer should be none, vmd, pymol or chimerax !";
	  return false;
	}
      return Base::check_options(message);
    }

    template <class ModuleTraits, class ExactNT>
    std::string
    T_Union_of_balls_boundary_3_module<ModuleTraits, ExactNT>::
    get_output_prefix(void)const
    {
      return Base::get_output_prefix();
    }

    template <class ModuleTraits, class ExactNT>
    void
    T_Union_of_balls_boundary_3_module<ModuleTraits, ExactNT>::
    report(const std::string& prefix)
    {
      if(Self::s_molecular_viewer_name.compare("vmd") == 0)
	{
	  std::ofstream out((prefix + "_boundary.vmd").c_str());
	  SBL::IO::VMD_viewer viewer(out);
	  viewer.set_cloning(true);
	  viewer.set_color_id(viewer.get_color_id("red"));
	  for(typename Union_of_balls_boundary_3::Halfedge_iterator it = this->m_boundary->halfedges_begin(); 
	      it != this->m_boundary->halfedges_end(); it++)
	    if(it == this->m_boundary->halfedges_begin())
	      {
		if(it->face()->is_exterior())
		  viewer.set_color_id(viewer.get_color_id("red"));
		else
		  viewer.set_color_id(viewer.get_color_id("blue"));
		viewer << std::make_pair("Boundary_Halfedges", std::make_pair((const Union_of_balls_boundary_3*)this->m_boundary, 
									      (typename Union_of_balls_boundary_3::Halfedge_handle)it));
	      }
	    else
	      {
		if(it->face()->is_exterior())
		  viewer.set_graphics_color("red");
		else
		  viewer.set_graphics_color("blue");
		viewer << std::make_pair((const Union_of_balls_boundary_3*)this->m_boundary, 
					 (typename Union_of_balls_boundary_3::Halfedge_handle)it);
	      }
	  viewer.finalize_molecule();
	}
      else if(Self::s_molecular_viewer_name.compare("pymol") == 0)
	{
	  std::ofstream out((prefix + "_boundary.py").c_str());
	  SBL::IO::PyMOL_viewer viewer(out);
	  viewer.set_cloning(true);
	  for(typename Union_of_balls_boundary_3::Halfedge_iterator it = this->m_boundary->halfedges_begin(); 
	      it != this->m_boundary->halfedges_end(); it++)
	    {
	      if(it->face()->is_exterior())
		viewer.set_graphics_color("red");
	      else
		viewer.set_graphics_color("blue");
	      if(it == this->m_boundary->halfedges_begin())
		viewer << std::make_pair("Boundary_Halfedges", std::make_pair((const Union_of_balls_boundary_3*)this->m_boundary, 
									      (typename Union_of_balls_boundary_3::Halfedge_handle)it));
	      else
		viewer << std::make_pair((const Union_of_balls_boundary_3*)this->m_boundary, 
					 (typename Union_of_balls_boundary_3::Halfedge_handle)it);
	    }
	  viewer.finalize_molecule();
	}
      else if(Self::s_molecular_viewer_name.compare("chimerax") == 0)
	{
	  std::ofstream out((prefix + "_boundary_chimerax.py").c_str());
	  SBL::IO::ChimeraX_viewer viewer(out);
	  viewer.set_cloning(true);
	  for(typename Union_of_balls_boundary_3::Halfedge_iterator it = this->m_boundary->halfedges_begin(); 
	      it != this->m_boundary->halfedges_end(); it++)
	    {
	      if(it->face()->is_exterior())
		viewer.set_graphics_color("red");
	      else
		viewer.set_graphics_color("blue");
	      if(it == this->m_boundary->halfedges_begin())
		viewer << std::make_pair("Boundary_Halfedges", std::make_pair((const Union_of_balls_boundary_3*)this->m_boundary, 
									      (typename Union_of_balls_boundary_3::Halfedge_handle)it));
	      else
		viewer << std::make_pair((const Union_of_balls_boundary_3*)this->m_boundary, 
					 (typename Union_of_balls_boundary_3::Halfedge_handle)it);
	    }
	  viewer.finalize_molecule();
	}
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

  }//end namespace Modules

}//end namespace SBL

#endif
