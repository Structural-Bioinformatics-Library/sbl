#ifndef _UNION_OF_BALLS_BOUNDARY_PATCH_SHELLING_3_MODULE_HPP_
#define _UNION_OF_BALLS_BOUNDARY_PATCH_SHELLING_3_MODULE_HPP_

/**
   \file Union_of_balls_boundary_patch_shelling_3_module.hpp

   \brief Application's module for building the alpha-complex of a molecular model

   \author Tom Dreyfus
 */

#ifndef _BOOST_PROGRAM_OPTIONS_HPP_
#define _BOOST_PROGRAM_OPTIONS_HPP_
#include <boost/program_options.hpp>
#endif

#ifndef _BOOST_SERIALIZATION_NVP_HPP_
#define _BOOST_SERIALIZATION_NVP_HPP_
#include <boost/serialization/nvp.hpp>
#endif

#ifndef  _UNION_OF_BALLS_BOUNDARY_PATCH_SHELLING_3_HPP_
#include <SBL/GT/Union_of_balls_boundary_patch_shelling_3.hpp>
#endif

#ifndef _SBL_MODULES_APPLICATION_MODULE_BASE_HPP_
#include <SBL/Modules/Application_module_base.hpp>
#endif

namespace SBL
{

  namespace Modules
  {

    //List of classes
    template <class UnionOfBallsBoundaryPatchShelling3ModuleTraits> class T_Union_of_balls_boundary_patch_shelling_3_module;

    /**
       \addPackageComponent{Union_of_balls_boundary_patch_shelling_3, T_Union_of_balls_boundary_patch_shelling_3_module,
       Application's module for building the alpha-complex of a molecular model.,


       Step 5: Computes the CCBS of binding patches of the two partners using Union-Find over the halfedges.

       The CCBs are simply computed using Union-Find operations over
       the half-edges bounding the binding patch.  As mentioned in
       T_Space_filling_model_shelling_diagram_surface_encoding_manager::step_4_build_binding_patches_boundaries
       , the class SBL::CADS::T_Union_find_specializes<\TParam{T}> is
       used, where \TParam{T} is the base half-edge type of the
       HDS. The vertices of the Union-Find structure inherits from
       this base half-edge type and then are used as half-edges
       themselves.

       Step 6: Computes the CCS of binding patches of the two partners using Union-Find over the faces.

       The CCs are also computed using Union-Find operations by
       connecting all the faces of the HDS in a patch sharing opposite
       half-edges. Again, the class
       SBL::CADS::T_Union_find_specializes<\TParam{T}> is used, where
       \TParam{T} is the base face type of the HDS.

       Step 7: Marks the largest CCB for each binding patch of the two partners.

       The largest CCB of each CC is marked as the boundary of the CC,
       all other CCBs being considered as holes. As mentionned in
       section \ref sec-patches-properties, only marking the faces of
       the largest CCB is not sufficient for computing the shelling
       forest. This step is done as follows:

       \li for each CC, we find the largest CCB bounding the CC;

       \li we glue together the CCBS having each one halfedge bounding
       the same particle: in this way, we glue the holes to larger
       CCBS sharing a common particle;

       \li we mark the faces bounding a halfedge in the recorded
       largest CCBS as at the boundary of its CC;

       \li if a binding patch has no boundary, we mark all the faces
       of the corresponding CC as at the boundary of this CC;

       Step 8: Builds the Face Shelling Forests of the two partners using the SBL::CADS::T_Cell_complex_shelling_diagram builder.

       The face shelling forest is computed using the package
       \refPackage{Cell_complex_shelling_diagram}. This package
       provides data structures and algorithms for computing the
       shelling order diagram of the (d,d-1)-skeleton of a cell
       complex of dimension d. In particular, the class
       SBL::CADS::T_Cell_complex_shelling_diagram<\TParam{Cell},\TParam{IsLowerCell}>
       allows to construct such a diagram from a given cell
       complex. The parameter \TParam{Cell} is the representation of
       the cell in the cell-complex, that is a face of the HDS in this
       case. The parameter \TParam{IsLowerCell} is a less-operator for
       the cells and is set by default to the default less operator,
       if any. (NB: this operator is a <em>less</em> operator, not an
       operator checking that a cell is a face of codimension one of
       another cell.)`

       The construction of the shelling order diagram is done with the
       method SBL::CADS::T_Cell_complex_shelling_diagram::build
       <\TParam{CellComplexTraits}>(CellComplexTraits::Cell_complex)
       that performs the following operations:

       \li compute the dual graph of the (d,d-1)-skeleton of the input
       cell complex, where all cells located on the boundary are glued
       into a unique vertex called the boundary vertex.

       \li compute the distance of all vertices of the dual graph from
       the boundary vertex and set the shelling order of each cell
       following this distance,

       \li compute the connected components of cells having the same
       shelling order using Union-Find operations, and create one
       shell per connected component,

       \li link the shells of consecutive orders that are incident,
       i.e having at least two cells that are neighbors in the cell
       complex.

       For the requirements of the template parameter
       \TParam{CellComplexTraits}, see the package
       \refPackage{Cell_complex_shelling_diagram}.


       Step 9: Builds the Atom Shelling Forests of the two partners by editing the corresponding Face Shelling Forests.

       The atom shelling tree is also computed using the package
       \refPackage{Cell_complex_shelling_diagram}. However, since the
       topology of the atom shelling tree can be deduced from the
       topology of the face shelling forest, we use the edit
       properties of the class
       SBL::CADS::T_Cell_complex_shelling_diagram. In particular, one
       can:

       \li copy a tree rooted at a given shell into a new
       SBL::CADS::T_Cell_complex_shelling_diagram (note that the
       shells in the new diagram will be empty, only the topology is
       copied),

       \li add any cell to a given shell,
   
       \li remove the empty shells that are not incident to any shell
       of higher order,
   
       \li reorder all the shells incident to a given shell of lower
       order by increasing size of cells,

       These four operations yield the atom shelling tree.

       \tparam UnionOfBallsBoundaryPatchShelling3ModuleTraits Traits class for the module (see \refUserManual{Union_of_balls_boundary_patch_shelling_3} user's manual).

       }
    */
    template <class UnionOfBallsBoundaryPatchShelling3ModuleTraits>
    class T_Union_of_balls_boundary_patch_shelling_3_module : public SBL::Modules::Application_module_base
    {

      //Types

    public:

      typedef T_Union_of_balls_boundary_patch_shelling_3_module<UnionOfBallsBoundaryPatchShelling3ModuleTraits> Self;

      typedef SBL::Modules::Application_module_base                                                             Base;

      struct Module_input_base;

      //! @}
      //! \name Traits Requirements
      //! @{

    public:

      //! Representation of the boundary of the union of 3D balls.
      typedef typename UnionOfBallsBoundaryPatchShelling3ModuleTraits::
      Union_of_balls_boundary_3                                                          Union_of_balls_boundary_3;

      //! Check that a face of the boundary is in a patch.
      typedef typename UnionOfBallsBoundaryPatchShelling3ModuleTraits::Is_in_patch       Is_in_patch;

      typedef typename UnionOfBallsBoundaryPatchShelling3ModuleTraits:: template
      Union_of_balls_boundary_patch_shelling_3_module_input<Module_input_base>           Module_input;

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

      bool                                         m_no_boundary_shell;

      bool                                         m_is_tree;

      unsigned                                     m_treshold_remove_shells;

      std::vector<Face_shelling_forest>            m_face_shelling_forests;

      std::vector<Ball_shelling_forest>            m_ball_shelling_forests;

      std::vector<std::string>                     m_names;

      //! @}
      //! \name Constructors
      //! @{
    
    public:
  
      //! Constructs the module.
      inline T_Union_of_balls_boundary_patch_shelling_3_module(void);
  
      //! Constructs the module.
      inline T_Union_of_balls_boundary_patch_shelling_3_module(const Self& other);

      //! @}
      //! \name Accessors
      //! @{
    
    public:

      //! Const access to the shelling forest.
      inline const Face_shelling_forest& get_face_shelling_forest(void)const;

      //! Access to the shelling forest.
      inline Face_shelling_forest& get_face_shelling_forest(void);

      //! Const access to the shelling forest.
      inline const Ball_shelling_forest& get_ball_shelling_forest(void)const;

      //! Access to the shelling forest.
      inline Ball_shelling_forest& get_ball_shelling_forest(void);

      inline unsigned get_number_of_shelling_forests(void)const;

      //! Const access to the shelling forest.
      inline const Face_shelling_forest& get_face_shelling_forest(unsigned i)const;

      //! Access to the shelling forest.
      inline Face_shelling_forest& get_face_shelling_forest(unsigned i);

      //! Const access to the shelling forest.
      inline const Ball_shelling_forest& get_ball_shelling_forest(unsigned i)const;

      //! Access to the shelling forest.
      inline Ball_shelling_forest& get_ball_shelling_forest(unsigned i);

      //! @}
      //! \name Requirements
      //! @{
    
    public:

      inline std::string get_output_prefix(void)const;

      //! Report high-level statistics on the built shelling forest.
      inline void statistics(std::ostream& out);

      //! Report the shelling forest in an output file.
      inline void report(const std::string& prefix);

      //! \brief Run the module by building the shelling forest of the input boundary and patch.
      inline void run(Union_of_balls_boundary_3& boundary, const Is_in_patch& is_in_patch = Is_in_patch(), const std::string& name = "");

      inline void run(typename Base::Module_input* input);

      //! @}

    };//end class T_Union_of_balls_boundary_patch_shelling_3_module
  
    //Implementation

    template <class UnionOfBallsBoundaryPatchShelling3ModuleTraits>
    struct T_Union_of_balls_boundary_patch_shelling_3_module<UnionOfBallsBoundaryPatchShelling3ModuleTraits>::
      Module_input_base : public T_Union_of_balls_boundary_patch_shelling_3_module<UnionOfBallsBoundaryPatchShelling3ModuleTraits>::Base::Module_input
    {

      Union_of_balls_boundary_3* boundary;

      Is_in_patch*               is_in_patch;

      std::vector<std::pair<Union_of_balls_boundary_3*, Is_in_patch*> > is_in_patches;

      std::vector<std::string>                names;

      inline Module_input_base(void)
	: boundary(NULL),
	  is_in_patch(NULL)
      {
      }
      
    };//end struct Module_input_base

    template <class UnionOfBallsBoundaryPatchShelling3ModuleTraits>
    T_Union_of_balls_boundary_patch_shelling_3_module<UnionOfBallsBoundaryPatchShelling3ModuleTraits>::
    T_Union_of_balls_boundary_patch_shelling_3_module(void)
      : Base("Boundary Patch Shelling")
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
	 "Treshold on the minimal size of a shell to be included in the ball shelling forest");
    }

    template <class UnionOfBallsBoundaryPatchShelling3ModuleTraits>
    T_Union_of_balls_boundary_patch_shelling_3_module<UnionOfBallsBoundaryPatchShelling3ModuleTraits>::
    T_Union_of_balls_boundary_patch_shelling_3_module(const Self& other)
      : Base(),
	m_no_boundary_shell(other.m_no_boundary_shell),
	m_is_tree(other.m_is_tree),
	m_treshold_remove_shells(other.m_treshold_remove_shells)
    {
    }
    
    template <class UnionOfBallsBoundaryPatchShelling3ModuleTraits>
    const typename T_Union_of_balls_boundary_patch_shelling_3_module<UnionOfBallsBoundaryPatchShelling3ModuleTraits>::Face_shelling_forest&
    T_Union_of_balls_boundary_patch_shelling_3_module<UnionOfBallsBoundaryPatchShelling3ModuleTraits>::
    get_face_shelling_forest(void)const
    {
      assert(this->m_face_shelling_forests.size() == 1);
      return this->m_face_shelling_forests[0];
    }

    template <class UnionOfBallsBoundaryPatchShelling3ModuleTraits>
    typename T_Union_of_balls_boundary_patch_shelling_3_module<UnionOfBallsBoundaryPatchShelling3ModuleTraits>::Face_shelling_forest&
    T_Union_of_balls_boundary_patch_shelling_3_module<UnionOfBallsBoundaryPatchShelling3ModuleTraits>::
    get_face_shelling_forest(void)
    {
      assert(this->m_face_shelling_forests.size() == 1);
      return this->m_face_shelling_forests[0];
    }

    template <class UnionOfBallsBoundaryPatchShelling3ModuleTraits>
    const typename T_Union_of_balls_boundary_patch_shelling_3_module<UnionOfBallsBoundaryPatchShelling3ModuleTraits>::Ball_shelling_forest&
    T_Union_of_balls_boundary_patch_shelling_3_module<UnionOfBallsBoundaryPatchShelling3ModuleTraits>::
    get_ball_shelling_forest(void)const
    {
      assert(this->m_ball_shelling_forests.size() == 1);
      return this->m_ball_shelling_forests[0];
    }

    template <class UnionOfBallsBoundaryPatchShelling3ModuleTraits>
    typename T_Union_of_balls_boundary_patch_shelling_3_module<UnionOfBallsBoundaryPatchShelling3ModuleTraits>::Ball_shelling_forest&
    T_Union_of_balls_boundary_patch_shelling_3_module<UnionOfBallsBoundaryPatchShelling3ModuleTraits>::
    get_ball_shelling_forest(void)
    {
      assert(this->m_ball_shelling_forests.size() == 1);
      return this->m_ball_shelling_forests[0];
    }

    template <class UnionOfBallsBoundaryPatchShelling3ModuleTraits>
    unsigned 
    T_Union_of_balls_boundary_patch_shelling_3_module<UnionOfBallsBoundaryPatchShelling3ModuleTraits>::
    get_number_of_shelling_forests(void)const
    {
      return this->m_face_shelling_forests.size();
    }
    
    template <class UnionOfBallsBoundaryPatchShelling3ModuleTraits>
    const typename T_Union_of_balls_boundary_patch_shelling_3_module<UnionOfBallsBoundaryPatchShelling3ModuleTraits>::Face_shelling_forest&
    T_Union_of_balls_boundary_patch_shelling_3_module<UnionOfBallsBoundaryPatchShelling3ModuleTraits>::
    get_face_shelling_forest(unsigned i)const
    {
      assert(i < this->m_face_shelling_forests.size());
      return this->m_face_shelling_forests[i];
    }

    template <class UnionOfBallsBoundaryPatchShelling3ModuleTraits>
    typename T_Union_of_balls_boundary_patch_shelling_3_module<UnionOfBallsBoundaryPatchShelling3ModuleTraits>::Face_shelling_forest&
    T_Union_of_balls_boundary_patch_shelling_3_module<UnionOfBallsBoundaryPatchShelling3ModuleTraits>::
    get_face_shelling_forest(unsigned i)
    {
      assert(i < this->m_face_shelling_forests.size());
      return this->m_face_shelling_forests[i];
    }

    template <class UnionOfBallsBoundaryPatchShelling3ModuleTraits>
    const typename T_Union_of_balls_boundary_patch_shelling_3_module<UnionOfBallsBoundaryPatchShelling3ModuleTraits>::Ball_shelling_forest&
    T_Union_of_balls_boundary_patch_shelling_3_module<UnionOfBallsBoundaryPatchShelling3ModuleTraits>::
    get_ball_shelling_forest(unsigned i)const
    {
      assert(i < this->m_ball_shelling_forests.size());
      return this->m_ball_shelling_forests[i];
    }

    template <class UnionOfBallsBoundaryPatchShelling3ModuleTraits>
    typename T_Union_of_balls_boundary_patch_shelling_3_module<UnionOfBallsBoundaryPatchShelling3ModuleTraits>::Ball_shelling_forest&
    T_Union_of_balls_boundary_patch_shelling_3_module<UnionOfBallsBoundaryPatchShelling3ModuleTraits>::
    get_ball_shelling_forest(unsigned i)
    {
      assert(i < this->m_ball_shelling_forests.size());
      return this->m_ball_shelling_forests[i];
    }

    template <class UnionOfBallsBoundaryPatchShelling3ModuleTraits>
    std::string
    T_Union_of_balls_boundary_patch_shelling_3_module<UnionOfBallsBoundaryPatchShelling3ModuleTraits>::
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

    template <class UnionOfBallsBoundaryPatchShelling3ModuleTraits>
    void
    T_Union_of_balls_boundary_patch_shelling_3_module<UnionOfBallsBoundaryPatchShelling3ModuleTraits>::
    run(Union_of_balls_boundary_3& boundary, const Is_in_patch& is_in_patch, const std::string& name)
    {
      this->m_face_shelling_forests.push_back(Face_shelling_forest());
      this->m_ball_shelling_forests.push_back(Ball_shelling_forest());
      this->m_names.push_back(name);
      Union_of_balls_boundary_patch_shelling_3()(boundary, 
						 this->m_face_shelling_forests.back(), 
						 this->m_no_boundary_shell, is_in_patch);
      Union_of_balls_boundary_patch_shelling_3()(this->m_face_shelling_forests.back(), 
						 this->m_ball_shelling_forests.back(), 
						 this->m_is_tree, this->m_treshold_remove_shells);
    }

    template <class UnionOfBallsBoundaryPatchShelling3ModuleTraits>
    void
    T_Union_of_balls_boundary_patch_shelling_3_module<UnionOfBallsBoundaryPatchShelling3ModuleTraits>::
    run(typename Base::Module_input* input)
    {
      assert(input != NULL);

      Module_input* input_spe = (Module_input*)input;

      if(input_spe->is_in_patches.empty())
	{
	  assert(input_spe->boundary != NULL && input_spe->is_in_patch != NULL);
	  this->run(*input_spe->boundary, *input_spe->is_in_patch);
	}
      else
	{
	  assert(input_spe->names.empty() || input_spe->names.size() == input_spe->is_in_patches.size());
	  for(unsigned i = 0; i < input_spe->is_in_patches.size(); i++)
	    {
	      assert(input_spe->is_in_patches[i].first != NULL && input_spe->is_in_patches[i].second != NULL);
	      if(input_spe->names.empty())
		this->run(*input_spe->is_in_patches[i].first, *input_spe->is_in_patches[i].second);
	      else
		this->run(*input_spe->is_in_patches[i].first, *input_spe->is_in_patches[i].second, input_spe->names[i]);
	    }
	}
    }

    template <class UnionOfBallsBoundaryPatchShelling3ModuleTraits>
    void
    T_Union_of_balls_boundary_patch_shelling_3_module<UnionOfBallsBoundaryPatchShelling3ModuleTraits>::
    statistics(std::ostream& out)
    {
      out << "Statistics on the shelling forests..."<< std::endl;
      for(unsigned j = 0; j < this->get_number_of_shelling_forests(); j++)
	{
	  std::string name = "";
	  if(this->get_number_of_shelling_forests() > 1)
	    if(this->m_names[j].compare("") == 0)
	      {
		std::ostringstream oss;
		oss << j;
		name = " " + oss.str();
	      }
	    else
	      name = " " + this->m_names[j];
	      
	  out << "-- Face Shelling Forest" << name << ":" << std::endl;
	  out << "-- -- maximal shelling order: " << this->m_face_shelling_forests[j].get_maximal_shelling_order() << std::endl;
	  out << "-- -- number of connected components per shelling order:";
	  for(unsigned i = 1; i <= this->m_face_shelling_forests[j].get_maximal_shelling_order(); i++)
	    out << " " << this->m_face_shelling_forests[j].get_number_of_shells_of_same_order(i);
	  out << std::endl;
	  out << "-- -- number of cells per shelling order:";
	  unsigned n = 0;
	  for(unsigned i = 1; i <= this->m_face_shelling_forests[j].get_maximal_shelling_order(); i++)
	    {
	      n += this->m_face_shelling_forests[j].get_number_of_cells_of_shelling_order(i);
	      out << " " << this->m_face_shelling_forests[j].get_number_of_cells_of_shelling_order(i);
	    }
	  out << std::endl;
	  out << "-- -- total number of cells: " << n << std::endl << std::endl;
	  out << "-- Ball Shelling Forest" << name << ":" << std::endl;
	  out << "-- -- maximal shelling order: " << this->m_ball_shelling_forests[j].get_maximal_shelling_order() << std::endl;
	  out << "-- -- number of connected components per shelling order:";
	  for(unsigned i = 1; i <= this->m_ball_shelling_forests[j].get_maximal_shelling_order(); i++)
	    out << " " << this->m_ball_shelling_forests[j].get_number_of_shells_of_same_order(i);
	  out << std::endl;
	  out << "-- -- number of cells per shelling order:";
	  n = 0;
	  for(unsigned i = 1; i <= this->m_ball_shelling_forests[j].get_maximal_shelling_order(); i++)
	    {
	      n += this->m_ball_shelling_forests[j].get_number_of_cells_of_shelling_order(i);
	      out << " " << this->m_ball_shelling_forests[j].get_number_of_cells_of_shelling_order(i);
	    }
	  out << std::endl;
	  out << "-- -- total number of cells: " << n << std::endl << std::endl;
	}
    }

    template <class UnionOfBallsBoundaryPatchShelling3ModuleTraits>
    void
    T_Union_of_balls_boundary_patch_shelling_3_module<UnionOfBallsBoundaryPatchShelling3ModuleTraits>::
    report(const std::string& prefix)
    {

      for(unsigned j = 0; j < this->get_number_of_shelling_forests(); j++)
	{
	  std::string name = "";
	  if(this->get_number_of_shelling_forests() > 1)
	    if(this->m_names[j].compare("") == 0)
	      {
		std::ostringstream oss;
		oss << "_" << j << "_";
		name = oss.str();
	      }
	    else
	      name = "_" + this->m_names[j] + "_";
  
	  std::ostringstream f_name_faces_dot;
	  f_name_faces_dot << prefix << "_face_shelling_forest" << name << ".dot";
	  std::ofstream out_faces_dot(f_name_faces_dot.str().c_str());
	  this->m_face_shelling_forests[j].print(out_faces_dot);
	  out_faces_dot.close();
  
	  std::ostringstream f_name_balls_dot;
	  f_name_balls_dot << prefix << "_ball_shelling_forest" << name << ".dot";
	  std::ofstream out_balls_dot(f_name_balls_dot.str().c_str());
	  this->m_ball_shelling_forests[j].print(out_balls_dot);
	  out_balls_dot.close();
  
	  std::ostringstream f_name_xml;
	  f_name_xml << prefix << "_shelling_forest" << name << ".xml";
	  std::ofstream out_xml(f_name_xml.str().c_str());
	  // OutputArchive* xml = new OutputArchive(out_xml);
	  // *xml << boost::serialization::make_nvp("face_shelling_forest", *this->m_face_shelling_forest);
	  // *xml << boost::serialization::make_nvp("ball_shelling_forest", *this->m_ball_shelling_forest);
	  // assert(false);
	  // delete xml;
	  out_xml.close();

	}

    }

  }//end namespace Modules

}//end namespace SBL

#endif
