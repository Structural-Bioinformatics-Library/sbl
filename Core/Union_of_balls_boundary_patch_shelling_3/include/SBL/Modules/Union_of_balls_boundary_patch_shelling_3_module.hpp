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


       \tparam UnionOfBallsBoundaryPatchShelling3ModuleTraits Traits class for the module (see \refUserManual{Union_of_balls_boundary_patch_shelling_3} user's manual).

       }
    */
    template <class UnionOfBallsBoundaryPatchShelling3ModuleTraits>
    class T_Union_of_balls_boundary_patch_shelling_3_module : public SBL::Modules::Application_module_base
    {

      //Types

    public:

      typedef T_Union_of_balls_boundary_patch_shelling_3_module<UnionOfBallsBoundaryPatchShelling3ModuleTraits> Self;

      //! @}
      //! \name Traits Requirements
      //! @{

    public:

      //! Representation of the bounadry of the union of 3D balls.
      typedef typename UnionOfBallsBoundaryPatchShelling3ModuleTraits::
      Union_of_balls_boundary_3                                                          Union_of_balls_boundary_3;

      //! Check that a face of the boundary is in a patch.
      typedef typename UnionOfBallsBoundaryPatchShelling3ModuleTraits::Is_in_patch       Is_in_patch;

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

      Face_shelling_forest*                        m_face_shelling_forest;

      Ball_shelling_forest*                        m_ball_shelling_forest;

      boost::program_options::options_description* m_description;

      //! @}
      //! \name Constructors
      //! @{
    
    public:
  
      //! Constructs the module.
      inline T_Union_of_balls_boundary_patch_shelling_3_module(void);
  
      //! Constructs the module.
      inline T_Union_of_balls_boundary_patch_shelling_3_module(const Self& other);

      //! \cond INTERNAL_PUBLIC_METHODS \brief Destructs the alpha-complex.
      inline ~T_Union_of_balls_boundary_patch_shelling_3_module(void);
      //! \endcond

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

      //! @}
      //! \name Requirements
      //! @{
    
    public:

      //! Const access to the options' description of the module.
      inline const boost::program_options::options_description* get_options(void)const;

      //! Access to the options' description of the module.
      inline boost::program_options::options_description* get_options(void);

      inline std::string get_output_prefix(void)const;

      //! Report high-level statistics on the built shelling forest.
      inline void statistics(std::ostream& out);

      //! Report the shelling forest in an output file.
      template <class OutputArchive>
      inline void report(const std::string& prefix);

      //! \brief Run the module by building the shelling forest of the input boundary and patch.
      inline void run(Union_of_balls_boundary_3& boundary, const Is_in_patch& is_in_patch = Is_in_patch());

      //! @}

    };//end class T_Union_of_balls_boundary_patch_shelling_3_module
  
    //Implementation

    template <class UnionOfBallsBoundaryPatchShelling3ModuleTraits>
    T_Union_of_balls_boundary_patch_shelling_3_module<UnionOfBallsBoundaryPatchShelling3ModuleTraits>::
    T_Union_of_balls_boundary_patch_shelling_3_module(void)
      : m_description(new boost::program_options::options_description("Boundary Patch Shelling")),
	m_no_boundary_shell(false)
    {
      this->m_description->add_options()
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
      : m_description(NULL),
	m_no_boundary_shell(other.m_no_boundary_shell),
	m_is_tree(other.m_is_tree),
	m_treshold_remove_shells(other.m_treshold_remove_shells)
    {
    }
  
    //! \cond INTERNAL_PUBLIC_METHODS
    template <class UnionOfBallsBoundaryPatchShelling3ModuleTraits>
    T_Union_of_balls_boundary_patch_shelling_3_module<UnionOfBallsBoundaryPatchShelling3ModuleTraits>::
    ~T_Union_of_balls_boundary_patch_shelling_3_module(void)
    {
      if(this->m_face_shelling_forest != NULL)
	delete this->m_face_shelling_forest;
      this->m_face_shelling_forest = NULL;
      if(this->m_ball_shelling_forest != NULL)
	delete this->m_ball_shelling_forest;
      this->m_ball_shelling_forest = NULL;
      if(this->m_description != NULL) 
	delete this->m_description;
      this->m_description = NULL;
    }
    //! \endcond

    template <class UnionOfBallsBoundaryPatchShelling3ModuleTraits>
    const typename T_Union_of_balls_boundary_patch_shelling_3_module<UnionOfBallsBoundaryPatchShelling3ModuleTraits>::Face_shelling_forest&
    T_Union_of_balls_boundary_patch_shelling_3_module<UnionOfBallsBoundaryPatchShelling3ModuleTraits>::
    get_face_shelling_forest(void)const
    {
      assert(this->m_face_shelling_forest != NULL);
      return *this->m_face_shelling_forest;
    }

    template <class UnionOfBallsBoundaryPatchShelling3ModuleTraits>
    typename T_Union_of_balls_boundary_patch_shelling_3_module<UnionOfBallsBoundaryPatchShelling3ModuleTraits>::Ball_shelling_forest&
    T_Union_of_balls_boundary_patch_shelling_3_module<UnionOfBallsBoundaryPatchShelling3ModuleTraits>::
    get_ball_shelling_forest(void)
    {
      assert(this->m_face_shelling_forest != NULL);
      return *this->m_face_shelling_forest;
    }

    template <class UnionOfBallsBoundaryPatchShelling3ModuleTraits>
    const typename T_Union_of_balls_boundary_patch_shelling_3_module<UnionOfBallsBoundaryPatchShelling3ModuleTraits>::Ball_shelling_forest&
    T_Union_of_balls_boundary_patch_shelling_3_module<UnionOfBallsBoundaryPatchShelling3ModuleTraits>::
    get_ball_shelling_forest(void)const
    {
      assert(this->ball_face_shelling_forest != NULL);
      return *this->m_ball_shelling_forest;
    }

    template <class UnionOfBallsBoundaryPatchShelling3ModuleTraits>
    typename T_Union_of_balls_boundary_patch_shelling_3_module<UnionOfBallsBoundaryPatchShelling3ModuleTraits>::Face_shelling_forest&
    T_Union_of_balls_boundary_patch_shelling_3_module<UnionOfBallsBoundaryPatchShelling3ModuleTraits>::
    get_face_shelling_forest(void)
    {
      assert(this->ball_face_shelling_forest != NULL);
      return *this->m_ball_shelling_forest;
    }

    template <class UnionOfBallsBoundaryPatchShelling3ModuleTraits>
    const boost::program_options::options_description*
    T_Union_of_balls_boundary_patch_shelling_3_module<UnionOfBallsBoundaryPatchShelling3ModuleTraits>::
    get_options(void)const
    {
      return this->m_description;
    }

    template <class UnionOfBallsBoundaryPatchShelling3ModuleTraits>
    boost::program_options::options_description*
    T_Union_of_balls_boundary_patch_shelling_3_module<UnionOfBallsBoundaryPatchShelling3ModuleTraits>::
    get_options(void)
    {
      return this->m_description;
    }

    template <class UnionOfBallsBoundaryPatchShelling3ModuleTraits>
    std::string
    T_Union_of_balls_boundary_patch_shelling_3_module<UnionOfBallsBoundaryPatchShelling3ModuleTraits>::
    get_output_prefix(void)const
    {
      std::string prefix = "";
      if(this->m_description != NULL)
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
    run(Union_of_balls_boundary_3& boundary, const Is_in_patch& is_in_patch)
    {
      this->m_face_shelling_forest = new Face_shelling_forest();
      this->m_ball_shelling_forest = new Ball_shelling_forest();
      Union_of_balls_boundary_patch_shelling_3()(boundary, 
						 *this->m_face_shelling_forest, 
						 this->m_no_boundary_shell, is_in_patch);
      Union_of_balls_boundary_patch_shelling_3()(*this->m_face_shelling_forest, 
						 *this->m_ball_shelling_forest, 
						 this->m_is_tree, this->m_treshold_remove_shells);
    }

    template <class UnionOfBallsBoundaryPatchShelling3ModuleTraits>
    void
    T_Union_of_balls_boundary_patch_shelling_3_module<UnionOfBallsBoundaryPatchShelling3ModuleTraits>::
    statistics(std::ostream& out)
    {
      if(this->m_face_shelling_forest == NULL)
	return;
      out << "Statistics on the shelling forests..."<< std::endl;
      out << "-- Face Shelling Forest:" << std::endl;
      out << "-- -- maximal shelling order: " << this->m_face_shelling_forest->get_maximal_shelling_order() << std::endl;
      out << "-- -- number of connected components per shelling order:";
      for(unsigned i = 1; i <= this->m_face_shelling_forest->get_maximal_shelling_order(); i++)
	out << " " << this->m_face_shelling_forest->get_number_of_shells_of_same_order(i);
      out << std::endl;
      out << "-- -- number of cells per shelling order:";
      unsigned n = 0;
      for(unsigned i = 1; i <= this->m_face_shelling_forest->get_maximal_shelling_order(); i++)
	{
	  n += this->m_face_shelling_forest->get_number_of_cells_of_shelling_order(i);
	  out << " " << this->m_face_shelling_forest->get_number_of_cells_of_shelling_order(i);
	}
      out << std::endl;
      out << "-- -- total number of cells: " << n << std::endl << std::endl;
      out << "-- Ball Shelling Forest:" << std::endl;
      out << "-- -- maximal shelling order: " << this->m_ball_shelling_forest->get_maximal_shelling_order() << std::endl;
      out << "-- -- number of connected components per shelling order:";
      for(unsigned i = 1; i <= this->m_ball_shelling_forest->get_maximal_shelling_order(); i++)
	out << " " << this->m_ball_shelling_forest->get_number_of_shells_of_same_order(i);
      out << std::endl;
      out << "-- -- number of cells per shelling order:";
      n = 0;
      for(unsigned i = 1; i <= this->m_ball_shelling_forest->get_maximal_shelling_order(); i++)
	{
	  n += this->m_ball_shelling_forest->get_number_of_cells_of_shelling_order(i);
	  out << " " << this->m_ball_shelling_forest->get_number_of_cells_of_shelling_order(i);
	}
      out << std::endl;
      out << "-- -- total number of cells: " << n << std::endl << std::endl;
    }

    template <class UnionOfBallsBoundaryPatchShelling3ModuleTraits>
    template <class OutputArchive>
    void
    T_Union_of_balls_boundary_patch_shelling_3_module<UnionOfBallsBoundaryPatchShelling3ModuleTraits>::
    report(const std::string& prefix)
    {
  
      std::ostringstream f_name_balls_dot;
      f_name_balls_dot << prefix << "_ball_shelling_forest.dot";
      std::ofstream out_balls_dot(f_name_balls_dot.str().c_str());
      this->m_ball_shelling_forest->print(out_balls_dot);
      out_balls_dot.close();
  
      std::ostringstream f_name_faces_dot;
      f_name_faces_dot << prefix << "_face_shelling_forest.dot";
      std::ofstream out_faces_dot(f_name_faces_dot.str().c_str());
      this->m_face_shelling_forest->print(out_faces_dot);
      out_faces_dot.close();
  
      std::ostringstream f_name_xml;
      f_name_xml << prefix << "_shelling_forest.xml";
      std::ofstream out_xml(f_name_xml.str().c_str());
      OutputArchive* xml = new OutputArchive(out_xml);
      // *xml << boost::serialization::make_nvp("face_shelling_forest", *this->m_face_shelling_forest);
      // *xml << boost::serialization::make_nvp("ball_shelling_forest", *this->m_ball_shelling_forest);
      // assert(false);
      delete xml;
      out_xml.close();


    }

  }//end namespace Modules

}//end namespace SBL

#endif
