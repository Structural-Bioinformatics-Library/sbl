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
#ifndef _UNION_OF_BALLS_BOUNDARY_PATCH_SHELLING_3_MODULE_HPP_
#define _UNION_OF_BALLS_BOUNDARY_PATCH_SHELLING_3_MODULE_HPP_

/**
   \file Union_of_balls_boundary_patch_shelling_3_module.hpp

   \brief Module computing the shelling order forests of particles in a binding patch.

   \author Fredereic Cazals and Tom Dreyfus

   \details 

   <b>Namespace</b>: Modules\n

   <b>Dependency level</b>: 0\n

   <b>Dependency list</b>: None\n
 
   <b>External Dependency list</b> :
 */

#ifndef _SBL_IO_CELL_COMPLEX_SHELLING_DIAGRAM_SERIALIZE_HPP_
#include <SBL/IO/Cell_complex_shelling_diagram_serialize.hpp>
#endif

#ifndef  _SBL_GT_UNION_OF_BALLS_BOUNDARY_PATCH_SHELLING_3_HPP_
#include <SBL/GT/Union_of_balls_boundary_patch_shelling_3.hpp>
#endif

#ifndef _SBL_MODULES_MODULE_BASE_HPP_
#include <SBL/Modules/Module_base.hpp>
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

#ifndef _SBL_IO_UNION_OF_BALLS_BOUNDARY_3_MOLECULAR_VIEW_HPP_
#include <SBL/IO/Union_of_balls_boundary_3_molecular_view.hpp>
#endif

namespace SBL
{

  namespace Modules
  {

    //List of classes
    template <class ModuleTraits, class OutputArchive>
    class T_Union_of_balls_boundary_patch_shelling_3_module;

    /**
       \sbl_add_module{Union_of_balls_boundary_patch_shelling_3,T_Union_of_balls_boundary_patch_shelling_3_module,
       Module computing the shelling order forests of particles in a binding patch.,
       Module computing the shelling order forests of particles in a binding patch
       \details Remind that the the shelling order forest of the input
       balls in a patch requires to compute the boundary of the union
       of all the input balls. This boundary is represented using the
       class SBL::GT::T_Union_of_balls_boundary_3_data_structure that
       follows the concept <a
       href="http://doc.cgal.org/latest/HalfedgeDS/index.html">
       HalfEdgeDataStructure </a> of the <a
       href="http://www.cgal.org">CGAL</a> library. As fully explained
       in the user manual
       \sbl_ref_package{Union_of_balls_boundary_patch_shelling_3}\, the
       computation is done on five steps:

       \li computes the CCBS of patches using Union-Find over the
       halfedges.

       \li computes the CCS of patches using Union-Find over the
       faces.

       \li marks the largest CCB for each patch.

       \li builds the Face Shelling Forest of the patches using the
       SBL::CADS::T_Cell_complex_shelling_diagram builder.

       \li builds the Ball Shelling Forests of the patches by editing
       the corresponding Face Shelling Forests.

       The input boundary of the union of all the input balls be set
       using the method
       SBL::Modules::T_Union_of_balls_boundary_patch_shelling_3_module::get_boundary\,
       that returns a reference to a pointer over the input boundary.

       The definition of the patch is given using a functor of type
       SBL::Modules::T_Union_of_balls_boundary_patch_shelling_3_module::Is_in_patch\,
       that takes a face of the boundary as input\, and returns true
       iff its associated ball is in the patch. This functor can be
       set using the method
       SBL::Modules::T_Union_of_balls_boundary_patch_shelling_3_module::get_is_in_patch\,
       that returns a reference to a pointer over the input functor.

       The output Ball Shelling Forest is accessible using the method
       SBL::Modules::T_Union_of_balls_boundary_patch_shelling_3_module::get_ball_shelling_forest.

       Note that the Face Shelling Forest is also accessible  using the method
       SBL::Modules::T_Union_of_balls_boundary_patch_shelling_3_module::get_face_shelling_forest.
      

       \tparam ModuleTraits Traits class defining the types
       SBL::Modules::T_Union_of_balls_boundary_patch_shelling_3_module::Union_of_balls_boundary_3 and 
       SBL::Modules::T_Union_of_balls_boundary_patch_shelling_3_module::Is_in_patch.
       
       \tparam OutputArchive <a href="http://www.boost.org/doc/libs/1_39_0/libs/serialization/doc/archives.html">Archive</a> concept from the <a href="http://www.boost.org">Boost</a> library\, allowing to switch between a full serialization of the output data with for example the class <a href="http://www.boost.org/doc/libs/1_39_0/boost/archive/xml_oarchive.hpp"> boost::archive::xml_oarchive</a>\, or a multiple archives serialization with the class SBL::IO::T_Multiple_archives_serialization_xml_oarchive. 

       }
    */
    template <class ModuleTraits,
	      class OutputArchive = boost::archive::xml_oarchive>
    class T_Union_of_balls_boundary_patch_shelling_3_module : public SBL::Modules::Module_base
    {

      //Types

    public:

      typedef T_Union_of_balls_boundary_patch_shelling_3_module<ModuleTraits, OutputArchive> Self;

      typedef SBL::Modules::Module_base                                                      Base;


      //! \name Traits Requirements
      //! @{

    public:

      //! \copydoc SBL::GT::T_Union_of_balls_boundary_3_data_structure
      typedef typename ModuleTraits::Union_of_balls_boundary_3                               Union_of_balls_boundary_3;

      //! Predicate checking that an input face of the boundary has its ball on a given patch.
      typedef typename ModuleTraits::Is_in_patch       Is_in_patch;

      //! @}
      //! \name Other Types
      //! @{

    public:

      //! \copydoc SBL::GT::T_Union_of_balls_boundary_patch_shelling_3
      typedef SBL::GT::T_Union_of_balls_boundary_patch_shelling_3
      <Union_of_balls_boundary_3, Is_in_patch>                                           Union_of_balls_boundary_patch_shelling_3;

      //! \copydoc SBL::GT::T_Union_of_balls_boundary_patch_shelling_3::Face_shelling_forest
      typedef typename Union_of_balls_boundary_patch_shelling_3::Face_shelling_forest    Face_shelling_forest;

      //! \copydoc SBL::GT::T_Union_of_balls_boundary_patch_shelling_3::Ball_shelling_forest
      typedef typename Union_of_balls_boundary_patch_shelling_3::Ball_shelling_forest    Ball_shelling_forest;

      //! @}
      //! \name Attributes
      //! @{

    private:

      //! Input boundary of all the 3D balls.
      Union_of_balls_boundary_3*                   m_boundary;

      //! Input predicate checking that a face on the boundary corresponds  to a ball in a given patch.
      Is_in_patch*                                 m_is_in_patch;

      //! Output Face Shelling Forest.
      Face_shelling_forest                         m_face_shelling_forest;

      //! Output Ball Shelling Forest.
      Ball_shelling_forest                         m_ball_shelling_forest;

      //! Parameter checking that patches with no boundary will not be skipped, and will be represented in a shell.
      static bool                                  s_no_boundary_shell;

      //! Parameter checking that only the largest patch will be taken, making a shelling tree rather than a forest.
      static bool                                  s_is_tree;

      //! Parameter threshold for removing all shells with not enough balls in the Ball Shelling Forest.
      static unsigned                              s_treshold_remove_shells;

      //! Parameter checking that the Face Shelling Forest will be also reported.
      static bool                                  s_report_faces;

      static std::string                           s_molecular_viewer_name;

      static bool                                  s_view_boundaries;
    
      //! \cond INTERNAL_PUBLIC_METHODS

      //! @}
      //! \name Constructors / Destructors
      //! @{
    
    public:
  
      //! Constructs the module with default parameters, and no input / output.
      inline T_Union_of_balls_boundary_patch_shelling_3_module(void);
  
      //! Constructs the module by cloning the parameters but not the input / output.
      inline T_Union_of_balls_boundary_patch_shelling_3_module(const Self& other);

      //! \endcond

      //! @}
      //! \name Input Accessors
      //! @{
    
    public:

      //! Reference to a pointer over the input boundary.
      inline Union_of_balls_boundary_3*& get_boundary(void);

      //! Reference to a pointer over the predicate representing the input patch.
      inline Is_in_patch*& get_is_in_patch(void);

      //! @}
      //! \name Output Accessors
      //! @{
    
    public:

      //! Const reference to the output Face Shelling Forest.
      inline const Face_shelling_forest& get_face_shelling_forest(void)const;

      //! Reference to the output Face Shelling Forest.
      inline Face_shelling_forest& get_face_shelling_forest(void);

      //! Const reference to the output Ball Shelling Forest.
      inline const Ball_shelling_forest& get_ball_shelling_forest(void)const;

      //! Reference to the output Ball Shelling Forest.
      inline Ball_shelling_forest& get_ball_shelling_forest(void);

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

      //! \copydoc SBL::Modules::Module_base::add_options(void)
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

      //! Runs the module by building the shelling forest of the input boundary and patch.
      inline void run(Union_of_balls_boundary_3& boundary, const Is_in_patch& is_in_patch = Is_in_patch());

      //! Report the shelling for the viewer.
      template <class Viewer>
      inline void report_viewer(Viewer& viewer);

      //! @}

    };//end class T_Union_of_balls_boundary_patch_shelling_3_module
  
    //Implementation,

    template <class ModuleTraits, class OutputArchive>
    bool T_Union_of_balls_boundary_patch_shelling_3_module<ModuleTraits, OutputArchive>::s_no_boundary_shell = false;

    template <class ModuleTraits, class OutputArchive>
    bool T_Union_of_balls_boundary_patch_shelling_3_module<ModuleTraits, OutputArchive>::s_is_tree = false;

    template <class ModuleTraits, class OutputArchive>
    unsigned T_Union_of_balls_boundary_patch_shelling_3_module<ModuleTraits, OutputArchive>::s_treshold_remove_shells = 0;

    template <class ModuleTraits, class OutputArchive>
    bool T_Union_of_balls_boundary_patch_shelling_3_module<ModuleTraits, OutputArchive>::s_report_faces = false;

    template <class ModuleTraits, class OutputArchive>
    std::string T_Union_of_balls_boundary_patch_shelling_3_module<ModuleTraits, OutputArchive>::s_molecular_viewer_name = "none";

    template <class ModuleTraits, class OutputArchive>
    bool T_Union_of_balls_boundary_patch_shelling_3_module<ModuleTraits, OutputArchive>::s_view_boundaries = false;

    //! \cond INTERNAL_PUBLIC_METHODS

    template <class ModuleTraits, class OutputArchive>
    T_Union_of_balls_boundary_patch_shelling_3_module<ModuleTraits, OutputArchive>::
    T_Union_of_balls_boundary_patch_shelling_3_module(void)
      : Base(),
	m_boundary(NULL),
	m_is_in_patch(NULL)
    {
    }

    template <class ModuleTraits, class OutputArchive>
    T_Union_of_balls_boundary_patch_shelling_3_module<ModuleTraits, OutputArchive>::
    T_Union_of_balls_boundary_patch_shelling_3_module(const Self& other)
      : Base(),
	m_boundary(NULL),
	m_is_in_patch(NULL)
    {
    }

    //! \endcond
    
    template <class ModuleTraits, class OutputArchive>
    typename T_Union_of_balls_boundary_patch_shelling_3_module<ModuleTraits, OutputArchive>::Union_of_balls_boundary_3*&
    T_Union_of_balls_boundary_patch_shelling_3_module<ModuleTraits, OutputArchive>::
    get_boundary(void)
    {
      return this->m_boundary;
    }
    
    template <class ModuleTraits, class OutputArchive>
    typename T_Union_of_balls_boundary_patch_shelling_3_module<ModuleTraits, OutputArchive>::Is_in_patch*&
    T_Union_of_balls_boundary_patch_shelling_3_module<ModuleTraits, OutputArchive>::
    get_is_in_patch(void)
    {
      return this->m_is_in_patch;
    }
    
    template <class ModuleTraits, class OutputArchive>
    const typename T_Union_of_balls_boundary_patch_shelling_3_module<ModuleTraits, OutputArchive>::Face_shelling_forest&
    T_Union_of_balls_boundary_patch_shelling_3_module<ModuleTraits, OutputArchive>::
    get_face_shelling_forest(void)const
    {
      return this->m_face_shelling_forest;
    }

    template <class ModuleTraits, class OutputArchive>
    typename T_Union_of_balls_boundary_patch_shelling_3_module<ModuleTraits, OutputArchive>::Face_shelling_forest&
    T_Union_of_balls_boundary_patch_shelling_3_module<ModuleTraits, OutputArchive>::
    get_face_shelling_forest(void)
    {
      return this->m_face_shelling_forest;
    }

    template <class ModuleTraits, class OutputArchive>
    const typename T_Union_of_balls_boundary_patch_shelling_3_module<ModuleTraits, OutputArchive>::Ball_shelling_forest&
    T_Union_of_balls_boundary_patch_shelling_3_module<ModuleTraits, OutputArchive>::
    get_ball_shelling_forest(void)const
    {
      return this->m_ball_shelling_forest;
    }

    template <class ModuleTraits, class OutputArchive>
    typename T_Union_of_balls_boundary_patch_shelling_3_module<ModuleTraits, OutputArchive>::Ball_shelling_forest&
    T_Union_of_balls_boundary_patch_shelling_3_module<ModuleTraits, OutputArchive>::
    get_ball_shelling_forest(void)
    {
      return this->m_ball_shelling_forest;
    }

    template <class ModuleTraits, class OutputArchive>
    void
    T_Union_of_balls_boundary_patch_shelling_3_module<ModuleTraits, OutputArchive>::
    run(unsigned verbose, std::ostream& out)
    {
      this->run(*this->get_boundary(), *this->get_is_in_patch());
    }

    template <class ModuleTraits, class OutputArchive>
    bool
    T_Union_of_balls_boundary_patch_shelling_3_module<ModuleTraits, OutputArchive>::
    is_runnable(void)const
    {
      return true;
    }

    template <class ModuleTraits, class OutputArchive>
    void
    T_Union_of_balls_boundary_patch_shelling_3_module<ModuleTraits, OutputArchive>::
    statistics(std::ostream& out)
    {
      if(Self::s_report_faces)
	{
	  out << "Face Shelling Forest: " << std::endl;
	  out << "-- maximal shelling order: " << this->m_face_shelling_forest.get_maximal_shelling_order() << std::endl;
	  out << "-- number of connected components per shelling order:";
	  for(unsigned i = 1; i <= this->m_face_shelling_forest.get_maximal_shelling_order(); i++)
	    out << " " << this->m_face_shelling_forest.get_number_of_shells_of_same_order(i);
	  out << std::endl;
	  out << "-- number of cells per shelling order:";
	  unsigned n = 0;
	  for(unsigned i = 1; i <= this->m_face_shelling_forest.get_maximal_shelling_order(); i++)
	    {
	      n += this->m_face_shelling_forest.get_number_of_cells_of_shelling_order(i);
	      out << " " << this->m_face_shelling_forest.get_number_of_cells_of_shelling_order(i);
	    }
	  out << std::endl;
	  out << "-- total number of cells: " << n << std::endl << std::endl;
	}

      out << "Ball Shelling Forest:" << std::endl;
      out << "-- maximal shelling order: " << this->m_ball_shelling_forest.get_maximal_shelling_order() << std::endl;
      out << "-- number of connected components per shelling order:";
      for(unsigned i = 1; i <= this->m_ball_shelling_forest.get_maximal_shelling_order(); i++)
	out << " " << this->m_ball_shelling_forest.get_number_of_shells_of_same_order(i);
      out << std::endl;
      out << "-- number of cells per shelling order:";
      unsigned n = 0;
      for(unsigned i = 1; i <= this->m_ball_shelling_forest.get_maximal_shelling_order(); i++)
	{
	  n += this->m_ball_shelling_forest.get_number_of_cells_of_shelling_order(i);
	  out << " " << this->m_ball_shelling_forest.get_number_of_cells_of_shelling_order(i);
	}
      out << std::endl;
      out << "-- total number of cells: " << n << std::endl;
	  
    }

    template <class ModuleTraits, class OutputArchive>
    std::string
    T_Union_of_balls_boundary_patch_shelling_3_module<ModuleTraits, OutputArchive>::
    get_name(void)const
    {
      return "Union_of_balls_boundary_patch_shelling_3";
    }

    template <class ModuleTraits, class OutputArchive>
    boost::program_options::options_description
    T_Union_of_balls_boundary_patch_shelling_3_module<ModuleTraits, OutputArchive>::
    add_options(void)
    {
      boost::program_options::options_description options("Boundary Patch Shelling");
      options.add_options()
	("no-boundary-shell",
	 boost::program_options::bool_switch(&Self::s_no_boundary_shell)->default_value(false)->implicit_value(true), 
	 "Includes patches with no boundary")
	("is-tree",
	 boost::program_options::bool_switch(&Self::s_is_tree)->default_value(false)->implicit_value(true), 
	 "Builds a tree rather than a forest for the ball shelling forest")
	("minimal-shell-size",
	 boost::program_options::value<unsigned>(&Self::s_treshold_remove_shells)->default_value(0), 
	 "Treshold on the minimal size of a shell to be included in the ball shelling forest")
	("report-face-shelling-forest",
	 boost::program_options::bool_switch(&Self::s_report_faces)->default_value(false)->implicit_value(true), 
	 "Report the face shelling forest and do its statistics in addition")
	("patch-viewer",
	 boost::program_options::value<std::string>(&Self::s_molecular_viewer_name)->default_value("none"), "Viewer for the patches (none, vmd, pymol or chimerax)")
	("view-patch-boundaries",
	 boost::program_options::bool_switch(&Self::s_view_boundaries)->default_value(false)->implicit_value(true),
	 "If the patch is viewn, draw also the boundaries (could be heavy)");

      return options;
    }

    template <class ModuleTraits, class OutputArchive>
    bool
    T_Union_of_balls_boundary_patch_shelling_3_module<ModuleTraits, OutputArchive>::
    check_options(std::string& message)const
    {
      if(Self::s_molecular_viewer_name.compare("none") != 0 && Self::s_molecular_viewer_name.compare("vmd") != 0 && Self::s_molecular_viewer_name.compare("pymol") != 0 && Self::s_molecular_viewer_name.compare("chimerax") != 0)
	{
	  message = "Error: molecular viewer should be none, vmd, pymol or chimerax !";
	  return false;
	}
      return Base::check_options(message);
    }

    template <class ModuleTraits, class OutputArchive>
    std::string
    T_Union_of_balls_boundary_patch_shelling_3_module<ModuleTraits, OutputArchive>::
    get_output_prefix(void)const
    {
      std::string prefix = "";
      if(Base::get_options() != NULL)
	{
	  if(Self::s_no_boundary_shell)
	    prefix += "_no_boundary_shell_";
	  if(Self::s_is_tree)
	    prefix += "_is_tree_";
	  if(Self::s_treshold_remove_shells > 0)
	    {
	      std::ostringstream treshold;
	      treshold << Self::s_treshold_remove_shells;
	      prefix += "_minimal_shell_size_" + treshold.str() + "_";
	    }
	}
      return prefix;
    }

    template <class ModuleTraits, class OutputArchive>
    void
    T_Union_of_balls_boundary_patch_shelling_3_module<ModuleTraits, OutputArchive>::
    report(const std::string& prefix)
    {
 
      if(Self::s_report_faces)
	{
	  std::ostringstream f_name_faces_dot;
	  f_name_faces_dot << prefix << "_face_shelling_forest.dot";
	  std::ofstream out_faces_dot(f_name_faces_dot.str().c_str());
	  this->m_face_shelling_forest.print(out_faces_dot);
	  out_faces_dot.close();
	  
	  std::ostringstream f_name_faces_xml;
	  f_name_faces_xml << prefix << "_face_shelling_forest.xml";
	  std::ofstream out_xml_faces(f_name_faces_xml.str().c_str());
	  OutputArchive* xml_faces = new OutputArchive(out_xml_faces);
	  *xml_faces << boost::serialization::make_nvp("face_shelling_forest", this->m_face_shelling_forest);
	  delete xml_faces;
	  out_xml_faces.close();
	}
  
      std::ostringstream f_name_balls_dot;
      f_name_balls_dot << prefix << "_ball_shelling_forest.dot";
      std::ofstream out_balls_dot(f_name_balls_dot.str().c_str());
      this->m_ball_shelling_forest.print(out_balls_dot);
      out_balls_dot.close();
  
      std::ostringstream f_name_balls_xml;
      f_name_balls_xml << prefix << "_ball_shelling_forest.xml";
      std::ofstream out_xml_balls(f_name_balls_xml.str().c_str());
      OutputArchive* xml_balls = new OutputArchive(out_xml_balls);
      *xml_balls << boost::serialization::make_nvp("ball_shelling_forest", this->m_ball_shelling_forest);
      delete xml_balls;
      out_xml_balls.close();

      if(Self::s_molecular_viewer_name.compare("vmd") == 0)
	{
	  std::ostringstream f_name_balls_vmd;
	  f_name_balls_vmd << prefix << "_ball_shelling_forest.vmd";
	  std::ofstream out_vmd_balls(f_name_balls_vmd.str().c_str());
	  SBL::IO::VMD_viewer viewer(out_vmd_balls);
	  viewer.set_cloning(true);
	  this->report_viewer(viewer);
	}
      else if(Self::s_molecular_viewer_name.compare("pymol") == 0)
	{
	  std::ostringstream f_name_balls_pymol;
	  f_name_balls_pymol << prefix << "_ball_shelling_forest.py";
	  std::ofstream out_pymol_balls(f_name_balls_pymol.str().c_str());
	  SBL::IO::PyMOL_viewer viewer(out_pymol_balls);
	  viewer.set_cloning(true);
	  this->report_viewer(viewer);
	}
      else if(Self::s_molecular_viewer_name.compare("chimerax") == 0)
	{
	  std::ostringstream f_name_balls_chimerax;
	  f_name_balls_chimerax << prefix << "_ball_shelling_forest_chimerax.py";
	  std::ofstream out_chimerax_balls(f_name_balls_chimerax.str().c_str());
	  SBL::IO::ChimeraX_viewer viewer(out_chimerax_balls);
	  viewer.set_cloning(true);
	  this->report_viewer(viewer);
	}


	
    }

    template <class ModuleTraits, class OutputArchive>
    void
    T_Union_of_balls_boundary_patch_shelling_3_module<ModuleTraits, OutputArchive>::
    run(Union_of_balls_boundary_3& boundary, const Is_in_patch& is_in_patch)
    {
      this->m_face_shelling_forest.clear();
      this->m_ball_shelling_forest.clear();
      Union_of_balls_boundary_patch_shelling_3()(boundary, 
						 this->m_face_shelling_forest, 
						 Self::s_no_boundary_shell, is_in_patch);
      Union_of_balls_boundary_patch_shelling_3()(this->m_face_shelling_forest, 
						 this->m_ball_shelling_forest, 
						 Self::s_is_tree, Self::s_treshold_remove_shells);
    }

    template <class ModuleTraits, class OutputArchive>
    template <class Viewer>
    void
    T_Union_of_balls_boundary_patch_shelling_3_module<ModuleTraits, OutputArchive>::
    report_viewer(Viewer& viewer)
    {

      std::list<std::pair<const Union_of_balls_boundary_3*, typename Union_of_balls_boundary_3::Halfedge_handle> > boundaries;
      for(unsigned i = 1; i <= this->m_ball_shelling_forest.get_maximal_shelling_order(); i++)
	{
	  std::list<typename Union_of_balls_boundary_3::Weighted_alpha_complex_3::Vertex*> particles;
	  //viewing particles with same shelling color
	  for(typename Ball_shelling_forest::Shells_of_same_order_iterator 
		it = this->m_ball_shelling_forest.shells_of_same_order_begin(i); it != this->m_ball_shelling_forest.shells_of_same_order_end(i); it++)
	    {
	      for(typename Ball_shelling_forest::Cells_of_shell_iterator 
		    jt = this->m_ball_shelling_forest.cells_begin(*it); jt != this->m_ball_shelling_forest.cells_end(*it); jt++)
		particles.push_back(&***jt);
	    }
	  if(particles.empty())
	    continue;

	  std::ostringstream oss;
	  oss << "Shells_order_" << i;
	  viewer << std::make_pair(oss.str().c_str(), std::make_pair(particles.begin(), particles.end()));
	  viewer.finalize_molecule();
	  viewer.set_representation("vdw");
	  viewer.set_color(this->m_ball_shelling_forest.get_color_of_shell(*this->m_ball_shelling_forest.shells_of_same_order_begin(i)));
	  viewer.set_graphics_color(this->m_ball_shelling_forest.get_color_of_shell(*this->m_ball_shelling_forest.shells_of_same_order_begin(i)));
	  
	  if(Self::s_view_boundaries)
	    {
	      for(typename Face_shelling_forest::Shells_of_same_order_iterator 
		    it = this->m_face_shelling_forest.shells_of_same_order_begin(i); it != this->m_face_shelling_forest.shells_of_same_order_end(i); it++)
		{
		  for(typename Face_shelling_forest::Cells_of_shell_iterator 
			jt = this->m_face_shelling_forest.cells_begin(*it); jt != this->m_face_shelling_forest.cells_end(*it); jt++)
		    {
		      if((**jt)->is_full_sphere())
			continue;
		      typename Union_of_balls_boundary_3::Halfedge_handle h = (**jt)->halfedge();
		      typename Union_of_balls_boundary_3::Halfedge_handle end = h;
		      do
			{
			  boundaries.push_back(std::make_pair((const Union_of_balls_boundary_3*)this->m_boundary, h));
			  boundaries.push_back(std::make_pair((const Union_of_balls_boundary_3*)this->m_boundary, h->opposite()));
			  h = h->next();
			}
		      while(h != end);
		    }
		}
	    }
	}

      
      if(Self::s_view_boundaries)
	{
	  viewer.set_graphics_color("green");
	  viewer << std::make_pair("Shell_Boundaries", std::make_pair(boundaries.begin(), boundaries.end()));
	  viewer.finalize_molecule();
	}
    }

  }//end namespace Modules

}//end namespace SBL

#endif
