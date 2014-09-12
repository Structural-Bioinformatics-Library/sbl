#ifndef _UNION_OF_BALLS_BOUNDARY_PATCH_SHELLING_3_MODULE_HPP_
#define _UNION_OF_BALLS_BOUNDARY_PATCH_SHELLING_3_MODULE_HPP_

/**
   \file Union_of_balls_boundary_patch_shelling_3_module.hpp

   \brief Application's module for building the alpha-complex of a molecular model

   \author Tom Dreyfus
 */

#ifndef _SBL_IO_HIERARCHCIAL_SERIALIZATION_XML_ARCHIVE_HPP_
#include <SBL/IO/Hierarchical_serialization_xml_archive.hpp>
#endif

#ifndef  _UNION_OF_BALLS_BOUNDARY_PATCH_SHELLING_3_HPP_
#include <SBL/GT/Union_of_balls_boundary_patch_shelling_3.hpp>
#endif

#ifndef _SBL_MODULES_MODULE_BASE_HPP_
#include <SBL/Modules/Module_base.hpp>
#endif

#ifndef _SBL_IO_VMD_DRAWER_HPP_
#include <SBL/IO/VMD_drawer.hpp>
#endif

namespace SBL
{

  namespace Modules
  {

    //List of classes
    template <class ModuleTraits,
	      class Archive>
    class T_Union_of_balls_boundary_patch_shelling_3_module;

    /**
       \addModule{Union_of_balls_boundary_patch_shelling_3, T_Union_of_balls_boundary_patch_shelling_3_module,
       Application's module for building the alpha-complex of a molecular model.,

       \details

       Step 5: Computes the CCBS of binding patches of the two partners using Union-Find over the halfedges.

       The CCBs are simply computed using Union-Find operations over
       the half-edges bounding the binding patch.  As mentioned in
       T_Space_filling_model_shelling_diagram_surface_encoding_manager::step_4_build_binding_patches_boundaries
       \, the class SBL::CADS::T_Union_find_specializes<\TParam{T}> is
       used\, where \TParam{T} is the base half-edge type of the
       HDS. The vertices of the Union-Find structure inherits from
       this base half-edge type and then are used as half-edges
       themselves.

       Step 6: Computes the CCS of binding patches of the two partners using Union-Find over the faces.

       The CCs are also computed using Union-Find operations by
       connecting all the faces of the HDS in a patch sharing opposite
       half-edges. Again\, the class
       SBL::CADS::T_Union_find_specializes<\TParam{T}> is used\, where
       \TParam{T} is the base face type of the HDS.

       Step 7: Marks the largest CCB for each binding patch of the two partners.

       The largest CCB of each CC is marked as the boundary of the CC\,
       all other CCBs being considered as holes. As mentionned in
       section \ref sec-patches-properties\, only marking the faces of
       the largest CCB is not sufficient for computing the shelling
       forest. This step is done as follows:

       \li for each CC\, we find the largest CCB bounding the CC;

       \li we glue together the CCBS having each one halfedge bounding
       the same particle: in this way\, we glue the holes to larger
       CCBS sharing a common particle;

       \li we mark the faces bounding a halfedge in the recorded
       largest CCBS as at the boundary of its CC;

       \li if a binding patch has no boundary\, we mark all the faces
       of the corresponding CC as at the boundary of this CC;

       Step 8: Builds the Face Shelling Forests of the two partners using the SBL::CADS::T_Cell_complex_shelling_diagram builder.

       The face shelling forest is computed using the package
       \refPackage{Cell_complex_shelling_diagram}. This package
       provides data structures and algorithms for computing the
       shelling order diagram of the (d\,d-1)-skeleton of a cell
       complex of dimension d. In particular\, the class
       SBL::CADS::T_Cell_complex_shelling_diagram<\TParam{Cell}\,\TParam{IsLowerCell}>
       allows to construct such a diagram from a given cell
       complex. The parameter \TParam{Cell} is the representation of
       the cell in the cell-complex\, that is a face of the HDS in this
       case. The parameter \TParam{IsLowerCell} is a less-operator for
       the cells and is set by default to the default less operator\,
       if any. (NB: this operator is a <em>less</em> operator\, not an
       operator checking that a cell is a face of codimension one of
       another cell.)`

       The construction of the shelling order diagram is done with the
       method SBL::CADS::T_Cell_complex_shelling_diagram::build
       <\TParam{CellComplexTraits}>(CellComplexTraits::Cell_complex)
       that performs the following operations:

       \li compute the dual graph of the (d\,d-1)-skeleton of the input
       cell complex\, where all cells located on the boundary are glued
       into a unique vertex called the boundary vertex.

       \li compute the distance of all vertices of the dual graph from
       the boundary vertex and set the shelling order of each cell
       following this distance\,

       \li compute the connected components of cells having the same
       shelling order using Union-Find operations\, and create one
       shell per connected component\,

       \li link the shells of consecutive orders that are incident\,
       i.e having at least two cells that are neighbors in the cell
       complex.

       For the requirements of the template parameter
       \TParam{CellComplexTraits}\, see the package
       \refPackage{Cell_complex_shelling_diagram}.


       Step 9: Builds the Atom Shelling Forests of the two partners by editing the corresponding Face Shelling Forests.

       The atom shelling tree is also computed using the package
       \refPackage{Cell_complex_shelling_diagram}. However\, since the
       topology of the atom shelling tree can be deduced from the
       topology of the face shelling forest\, we use the edit
       properties of the class
       SBL::CADS::T_Cell_complex_shelling_diagram. In particular\, one
       can:

       \li copy a tree rooted at a given shell into a new
       SBL::CADS::T_Cell_complex_shelling_diagram (note that the
       shells in the new diagram will be empty\, only the topology is
       copied)\,

       \li add any cell to a given shell\,
   
       \li remove the empty shells that are not incident to any shell
       of higher order\,
   
       \li reorder all the shells incident to a given shell of lower
       order by increasing size of cells\,

       These four operations yield the atom shelling tree.

       \tparam ModuleTraits Traits class for the module (see \refUserManual{Union_of_balls_boundary_patch_shelling_3} user's manual).

       \tparam ModuleInput should define get_boundary and get_is_in_patch

       }
    */
    template <class ModuleTraits,
	      class Archive = boost::archive::xml_oarchive>
    class T_Union_of_balls_boundary_patch_shelling_3_module : public SBL::Modules::Module_base
    {

      //Types

    public:

      typedef T_Union_of_balls_boundary_patch_shelling_3_module<ModuleTraits, Archive> Self;

      typedef SBL::Modules::Module_base                                                                         Base;

      //! @}
      //! \name Traits Requirements
      //! @{

    public:

      //! Representation of the boundary of the union of 3D balls.
      typedef typename ModuleTraits::
      Union_of_balls_boundary_3                                                          Union_of_balls_boundary_3;

      //! Check that a face of the boundary is in a patch.
      typedef typename ModuleTraits::Is_in_patch       Is_in_patch;

    public:

      typedef SBL::GT::T_Union_of_balls_boundary_patch_shelling_3
      <Union_of_balls_boundary_3, Is_in_patch>                                           Union_of_balls_boundary_patch_shelling_3;

      //! Computation of the shelling order of the faces in a patch of the boundary.
      typedef typename Union_of_balls_boundary_patch_shelling_3::Face_shelling_forest    Face_shelling_forest;

      //! Computation of the shelling order of the balls in a patch of the boundary.
      typedef typename Union_of_balls_boundary_patch_shelling_3::Ball_shelling_forest    Ball_shelling_forest;

      //! @}
      //! \name Attributes
      //! @{

    private:

      //Input

      Union_of_balls_boundary_3*                   m_boundary;

      Is_in_patch*                                 m_is_in_patch;

      //Output

      bool                                         m_no_boundary_shell;

      bool                                         m_is_tree;

      unsigned                                     m_treshold_remove_shells;

      bool                                         m_report_faces;

      Face_shelling_forest                         m_face_shelling_forest;

      Ball_shelling_forest                         m_ball_shelling_forest;

      //! @}
      //! \name Constructors
      //! @{
    
    public:
  
      //! Constructs the module.
      inline T_Union_of_balls_boundary_patch_shelling_3_module(void);
  
      //! Constructs the module.
      inline T_Union_of_balls_boundary_patch_shelling_3_module(const Self& other);

      inline Self* clone(void)const;

      //! @}
      //! \name Accessors
      //! @{
    
    public:

      inline Union_of_balls_boundary_3*& get_boundary(void);

      inline Is_in_patch*& get_is_in_patch(void);

      //! Const access to the shelling forest.
      inline const Face_shelling_forest& get_face_shelling_forest(void)const;

      //! Access to the shelling forest.
      inline Face_shelling_forest& get_face_shelling_forest(void);

      //! Const access to the shelling forest.
      inline const Ball_shelling_forest& get_ball_shelling_forest(void)const;

      //! Access to the shelling forest.
      inline Ball_shelling_forest& get_ball_shelling_forest(void);

      //! @}
      //! \name Requirements
      //! @{
    
    public:

      inline std::string get_name(void)const;

      inline std::string get_output_prefix(void)const;

      //! Report high-level statistics on the built shelling forest.
      inline void statistics(std::ostream& out);

      //! Report the shelling forest in an output file.
      inline void report(const std::string& prefix);
      
      inline bool is_runnable(void)const;

      //! \brief Run the module by building the shelling forest of the input boundary and patch.
      inline void run(Union_of_balls_boundary_3& boundary, const Is_in_patch& is_in_patch = Is_in_patch());

      inline void run(bool verbose, std::ostream& out);

      inline void reset(void);

      //! @}

    };//end class T_Union_of_balls_boundary_patch_shelling_3_module
  
    //Implementation

    template <class ModuleTraits, class Archive>
    T_Union_of_balls_boundary_patch_shelling_3_module<ModuleTraits, Archive>::
    T_Union_of_balls_boundary_patch_shelling_3_module(void)
      : Base("Boundary Patch Shelling"),
	m_boundary(NULL),
	m_is_in_patch(NULL)
    {
      Base::get_options()->add_options()
	("no-boundary-shell",
	 boost::program_options::value<bool>(&this->m_no_boundary_shell)->default_value(false)->implicit_value(true), 
	 "Includes patches with no boundary")
	("is-tree",
	 boost::program_options::value<bool>(&this->m_is_tree)->default_value(false)->implicit_value(true), 
	 "Builds a tree rather than a forest for the ball shelling forest")
	("minimal-shell-size",
	 boost::program_options::value<unsigned>(&this->m_treshold_remove_shells)->default_value(0), 
	 "Treshold on the minimal size of a shell to be included in the ball shelling forest")
	("report-face-shelling-forest",
	 boost::program_options::value<bool>(&this->m_report_faces)->default_value(false)->implicit_value(true), 
	 "Report the face shelling forest and do its statistics in addition");
    }

    template <class ModuleTraits, class Archive>
    T_Union_of_balls_boundary_patch_shelling_3_module<ModuleTraits, Archive>::
    T_Union_of_balls_boundary_patch_shelling_3_module(const Self& other)
      : Base(),
	m_boundary(NULL),
	m_is_in_patch(NULL),
	m_no_boundary_shell(other.m_no_boundary_shell),
	m_is_tree(other.m_is_tree),
	m_treshold_remove_shells(other.m_treshold_remove_shells),
	m_report_faces(other.m_report_faces)
    {
    }
    
    template <class ModuleTraits, class Archive>
    T_Union_of_balls_boundary_patch_shelling_3_module<ModuleTraits, Archive>*
    T_Union_of_balls_boundary_patch_shelling_3_module<ModuleTraits, Archive>::
    clone(void)const
    {
      return new Self(*this);
    }
    
    template <class ModuleTraits, class Archive>
    typename T_Union_of_balls_boundary_patch_shelling_3_module<ModuleTraits, Archive>::Union_of_balls_boundary_3*&
    T_Union_of_balls_boundary_patch_shelling_3_module<ModuleTraits, Archive>::
    get_boundary(void)
    {
      return this->m_boundary;
    }
    
    template <class ModuleTraits, class Archive>
    typename T_Union_of_balls_boundary_patch_shelling_3_module<ModuleTraits, Archive>::Is_in_patch*&
    T_Union_of_balls_boundary_patch_shelling_3_module<ModuleTraits, Archive>::
    get_is_in_patch(void)
    {
      return this->m_is_in_patch;
    }
    
    template <class ModuleTraits, class Archive>
    const typename T_Union_of_balls_boundary_patch_shelling_3_module<ModuleTraits, Archive>::Face_shelling_forest&
    T_Union_of_balls_boundary_patch_shelling_3_module<ModuleTraits, Archive>::
    get_face_shelling_forest(void)const
    {
      return this->m_face_shelling_forest;
    }

    template <class ModuleTraits, class Archive>
    typename T_Union_of_balls_boundary_patch_shelling_3_module<ModuleTraits, Archive>::Face_shelling_forest&
    T_Union_of_balls_boundary_patch_shelling_3_module<ModuleTraits, Archive>::
    get_face_shelling_forest(void)
    {
      return this->m_face_shelling_forest;
    }

    template <class ModuleTraits, class Archive>
    const typename T_Union_of_balls_boundary_patch_shelling_3_module<ModuleTraits, Archive>::Ball_shelling_forest&
    T_Union_of_balls_boundary_patch_shelling_3_module<ModuleTraits, Archive>::
    get_ball_shelling_forest(void)const
    {
      return this->m_ball_shelling_forest;
    }

    template <class ModuleTraits, class Archive>
    typename T_Union_of_balls_boundary_patch_shelling_3_module<ModuleTraits, Archive>::Ball_shelling_forest&
    T_Union_of_balls_boundary_patch_shelling_3_module<ModuleTraits, Archive>::
    get_ball_shelling_forest(void)
    {
      return this->m_ball_shelling_forest;
    }

    template <class ModuleTraits, class Archive>
    std::string
    T_Union_of_balls_boundary_patch_shelling_3_module<ModuleTraits, Archive>::
    get_name(void)const
    {
      return "SBL::Modules::T_Union_of_balls_boundary_patch_shelling_3_module";
    }

    template <class ModuleTraits, class Archive>
    std::string
    T_Union_of_balls_boundary_patch_shelling_3_module<ModuleTraits, Archive>::
    get_output_prefix(void)const
    {
      std::string prefix = "";
      if(Base::get_options() != NULL)
	{
	  if(this->m_no_boundary_shell)
	    prefix += "_no_boundary_shell_";
	  if(this->m_is_tree)
	    prefix += "_is_tree_";
	  if(this->m_treshold_remove_shells > 0)
	    {
	      std::ostringstream treshold;
	      treshold << this->m_treshold_remove_shells;
	      prefix += "_minimal_shell_size_" + treshold.str() + "_";
	    }
	}
      return prefix;
    }

    template <class ModuleTraits, class Archive>
    void
    T_Union_of_balls_boundary_patch_shelling_3_module<ModuleTraits, Archive>::
    run(Union_of_balls_boundary_3& boundary, const Is_in_patch& is_in_patch)
    {
      this->m_face_shelling_forest.clear();
      this->m_ball_shelling_forest.clear();
      Union_of_balls_boundary_patch_shelling_3()(boundary, 
						 this->m_face_shelling_forest, 
						 this->m_no_boundary_shell, is_in_patch);
      Union_of_balls_boundary_patch_shelling_3()(this->m_face_shelling_forest, 
						 this->m_ball_shelling_forest, 
						 this->m_is_tree, this->m_treshold_remove_shells);
    }

    template <class ModuleTraits, class Archive>
    bool
    T_Union_of_balls_boundary_patch_shelling_3_module<ModuleTraits, Archive>::
    is_runnable(void)const
    {
      if(this->m_boundary == NULL || this->m_is_in_patch == NULL)
	return false;

      if(this->m_boundary->faces_begin() == this->m_boundary->faces_end())
	return false;

      for(typename Union_of_balls_boundary_3::Face_iterator 
	    it = this->m_boundary->faces_begin(); it != this->m_boundary->faces_end(); it++)
	if((*this->m_is_in_patch)(it))
	  return true;

      return false;
    }

    template <class ModuleTraits, class Archive>
    void
    T_Union_of_balls_boundary_patch_shelling_3_module<ModuleTraits, Archive>::
    run(bool verbose, std::ostream& out)
    {
      this->run(*this->get_boundary(), *this->get_is_in_patch());
    }

    template <class ModuleTraits, class Archive>
    void
    T_Union_of_balls_boundary_patch_shelling_3_module<ModuleTraits, Archive>::
    reset(void)
    {
      this->m_boundary = NULL;
      this->m_is_in_patch = NULL;
    }

    template <class ModuleTraits, class Archive>
    void
    T_Union_of_balls_boundary_patch_shelling_3_module<ModuleTraits, Archive>::
    statistics(std::ostream& out)
    {
      if(this->m_report_faces)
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

    template <class ModuleTraits, class Archive>
    void
    T_Union_of_balls_boundary_patch_shelling_3_module<ModuleTraits, Archive>::
    report(const std::string& prefix)
    {
 
      if(this->m_report_faces)
	{
	  std::ostringstream f_name_faces_dot;
	  f_name_faces_dot << prefix << "_face_shelling_forest.dot";
	  std::ofstream out_faces_dot(f_name_faces_dot.str().c_str());
	  this->m_face_shelling_forest.print(out_faces_dot);
	  out_faces_dot.close();
	  
	  std::ostringstream f_name_faces_xml;
	  f_name_faces_xml << prefix << "_face_shelling_forest.xml";
	  std::ofstream out_xml_faces(f_name_faces_xml.str().c_str());
	  Archive* xml_faces = new Archive(out_xml_faces);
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
      Archive* xml_balls = new Archive(out_xml_balls);
      *xml_balls << boost::serialization::make_nvp("ball_shelling_forest", this->m_ball_shelling_forest);
      delete xml_balls;
      out_xml_balls.close();

      std::ostringstream f_name_balls_vmd;
      f_name_balls_vmd << prefix << "_ball_shelling_forest.vmd";
      std::ofstream out_vmd_balls(f_name_balls_vmd.str().c_str());
      SBL::IO::VMD_drawer drawer(out_vmd_balls);
      drawer.set_cloning(true);
	
      for(unsigned i = 1; i <= this->m_ball_shelling_forest.get_maximal_shelling_order(); i++)
	{
	  //drawing particles with same shelling color
	  for(typename Ball_shelling_forest::Shells_of_same_order_iterator 
		it = this->m_ball_shelling_forest.shells_of_same_order_begin(i); it != this->m_ball_shelling_forest.shells_of_same_order_end(i); it++)
	    {
	      std::list<typename Union_of_balls_boundary_3::Weighted_alpha_complex_3::Vertex> particles;
	      for(typename Ball_shelling_forest::Cells_of_shell_iterator 
		    jt = this->m_ball_shelling_forest.cells_begin(*it); jt != this->m_ball_shelling_forest.cells_end(*it); jt++)
		particles.push_back(***jt);

	      if(it != this->m_ball_shelling_forest.shells_of_same_order_begin(i))
		{
		  drawer.add_new_representation();
		}
	      else
		{
		  std::ostringstream oss;
		  oss << "Shells order " << i;
		  drawer.make_new_molecule(oss.str());
		  drawer.set_default_representation("vdw");
		  drawer.set_default_color(this->m_ball_shelling_forest.get_color_of_shell(*it));
		  drawer.set_graphics_color(this->m_ball_shelling_forest.get_color_of_shell(*it));
		  drawer.set_added_radius(CGAL::to_double(this->get_boundary()->get_alpha_complex().get_added_radius()));
		  drawer.delete_first_representation();
		  drawer.add_new_representation();
		}
	      drawer << std::make_pair(particles.begin(), particles.end());
	    }
	}

    }

  }//end namespace Modules

}//end namespace SBL

#endif
