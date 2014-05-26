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

      std::vector<Union_of_balls_boundary_3*>      m_boundaries;

      std::vector<Face_shelling_forest*>           m_face_shelling_forests;

      std::vector<Ball_shelling_forest*>           m_ball_shelling_forests;

      boost::program_options::options_description* m_description;

      //! @}
      //! \name Constructors
      //! @{
    
    public:
  
      //! Constructs the module.
      inline T_Union_of_balls_boundary_patch_shelling_3_module(void);

      //! \cond INTERNAL_PUBLIC_METHODS \brief Destructs the alpha-complex.
      inline ~T_Union_of_balls_boundary_patch_shelling_3_module(void);
      //! \endcond

      //! @}
      //! \name Accessors
      //! @{
    
    public:

      //! Access to the number of shelling forests.
      inline unsigned get_number_of_shelling_forests(void)const;

      //! Const access to the boundary.
      inline const Union_of_balls_boundary_3& get_boundary(unsigned i = 0)const;

      //! Access to the boundary.
      inline Union_of_balls_boundary_3& get_boundary(unsigned i = 0);

      //! Const access to the shelling forest.
      inline const Face_shelling_forest& get_face_shelling_forest(unsigned i = 0)const;

      //! Access to the shelling forest.
      inline Face_shelling_forest& get_face_shelling_forest(unsigned i = 0);

      //! Const access to the shelling forest.
      inline const Ball_shelling_forest& get_ball_shelling_forest(unsigned i = 0)const;

      //! Access to the shelling forest.
      inline Ball_shelling_forest& get_ball_shelling_forest(unsigned i = 0);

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
  
    //! \cond INTERNAL_PUBLIC_METHODS
    template <class UnionOfBallsBoundaryPatchShelling3ModuleTraits>
    T_Union_of_balls_boundary_patch_shelling_3_module<UnionOfBallsBoundaryPatchShelling3ModuleTraits>::
    ~T_Union_of_balls_boundary_patch_shelling_3_module(void)
    {
      this->m_boundaries.clear();
      for(unsigned i = 0; i < this->m_face_shelling_forests.size(); i++)
	delete this->m_face_shelling_forests[i];
      this->m_face_shelling_forests.clear();
      for(unsigned i = 0; i < this->m_ball_shelling_forests.size(); i++)
	delete this->m_ball_shelling_forests[i];
      this->m_ball_shelling_forests.clear();
      if(this->m_description != NULL) 
	delete this->m_description;
      this->m_description = NULL;
    }
    //! \endcond

    template <class UnionOfBallsBoundaryPatchShelling3ModuleTraits>
    unsigned
    T_Union_of_balls_boundary_patch_shelling_3_module<UnionOfBallsBoundaryPatchShelling3ModuleTraits>::
    get_number_of_shelling_forests(void)const
    {
      return this->m_face_shelling_forests.size();
    }

    template <class UnionOfBallsBoundaryPatchShelling3ModuleTraits>
    const typename T_Union_of_balls_boundary_patch_shelling_3_module<UnionOfBallsBoundaryPatchShelling3ModuleTraits>::Union_of_balls_boundary_3&
    T_Union_of_balls_boundary_patch_shelling_3_module<UnionOfBallsBoundaryPatchShelling3ModuleTraits>::
    get_boundary(unsigned i)const
    {
      assert(i < this->m_boundaries.size());
      return *this->m_boundaries[i];
    }


    template <class UnionOfBallsBoundaryPatchShelling3ModuleTraits>
    typename T_Union_of_balls_boundary_patch_shelling_3_module<UnionOfBallsBoundaryPatchShelling3ModuleTraits>::Union_of_balls_boundary_3&
    T_Union_of_balls_boundary_patch_shelling_3_module<UnionOfBallsBoundaryPatchShelling3ModuleTraits>::
    get_boundary(unsigned i)
    {
      assert(i < this->m_boundaries.size());
      return *this->m_boundaries[i];
    }

    template <class UnionOfBallsBoundaryPatchShelling3ModuleTraits>
    const typename T_Union_of_balls_boundary_patch_shelling_3_module<UnionOfBallsBoundaryPatchShelling3ModuleTraits>::Face_shelling_forest&
    T_Union_of_balls_boundary_patch_shelling_3_module<UnionOfBallsBoundaryPatchShelling3ModuleTraits>::
    get_face_shelling_forest(unsigned i)const
    {
      assert(i < this->m_face_shelling_forests.size());
      return *this->m_face_shelling_forests[i];
    }

    template <class UnionOfBallsBoundaryPatchShelling3ModuleTraits>
    typename T_Union_of_balls_boundary_patch_shelling_3_module<UnionOfBallsBoundaryPatchShelling3ModuleTraits>::Ball_shelling_forest&
    T_Union_of_balls_boundary_patch_shelling_3_module<UnionOfBallsBoundaryPatchShelling3ModuleTraits>::
    get_ball_shelling_forest(unsigned i)
    {
      assert(i < this->m_ball_shelling_forests.size());
      return *this->m_ball_shelling_forests[i];
    }

    template <class UnionOfBallsBoundaryPatchShelling3ModuleTraits>
    const typename T_Union_of_balls_boundary_patch_shelling_3_module<UnionOfBallsBoundaryPatchShelling3ModuleTraits>::Ball_shelling_forest&
    T_Union_of_balls_boundary_patch_shelling_3_module<UnionOfBallsBoundaryPatchShelling3ModuleTraits>::
    get_ball_shelling_forest(unsigned i)const
    {
      assert(i < this->m_ball_shelling_forests.size());
      return *this->m_ball_shelling_forests[i];
    }

    template <class UnionOfBallsBoundaryPatchShelling3ModuleTraits>
    typename T_Union_of_balls_boundary_patch_shelling_3_module<UnionOfBallsBoundaryPatchShelling3ModuleTraits>::Face_shelling_forest&
    T_Union_of_balls_boundary_patch_shelling_3_module<UnionOfBallsBoundaryPatchShelling3ModuleTraits>::
    get_face_shelling_forest(unsigned i)
    {
      assert(i < this->m_face_shelling_forests.size());
      return *this->m_face_shelling_forests[i];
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
      if(this->m_no_boundary_shell)
	prefix += "_no_boundary_shell_";
      if(this->m_is_tree)
	prefix += "_is_tree_";
      if(this->m_treshold_remove_shells)
	{
	  std::ostringstream treshold;
	  treshold << this->m_treshold_remove_shells;
	  prefix += "_minimal_shell_size_" + treshold.str() + "_";
	}
      return prefix;
    }

    template <class UnionOfBallsBoundaryPatchShelling3ModuleTraits>
    void
    T_Union_of_balls_boundary_patch_shelling_3_module<UnionOfBallsBoundaryPatchShelling3ModuleTraits>::
    run(Union_of_balls_boundary_3& boundary, const Is_in_patch& is_in_patch)
    {
      this->m_boundaries.push_back(&boundary);
      this->m_face_shelling_forests.push_back(new Face_shelling_forest());
      this->m_ball_shelling_forests.push_back(new Ball_shelling_forest());
      Union_of_balls_boundary_patch_shelling_3()(*this->m_boundaries.back(), 
						 *this->m_face_shelling_forests.back(), 
						 this->m_no_boundary_shell, is_in_patch);
      Union_of_balls_boundary_patch_shelling_3()(*this->m_face_shelling_forests.back(), 
						 *this->m_ball_shelling_forests.back(), 
						 this->m_is_tree, this->m_treshold_remove_shells);
    }

    template <class UnionOfBallsBoundaryPatchShelling3ModuleTraits>
    void
    T_Union_of_balls_boundary_patch_shelling_3_module<UnionOfBallsBoundaryPatchShelling3ModuleTraits>::
    statistics(std::ostream& out)
    {
      out << "Statistics on the shelling forests..."<< std::endl;
      for(unsigned i = 0; i < this->get_number_of_shelling_forests(); i++)
	{
	  out << "-- Patch " << i << ":" << std::endl;
	  out << "-- Face Shelling Forest:" << std::endl;
	  out << "-- -- maximal shelling order: " << this->m_face_shelling_forests[i]->get_maximal_shelling_order() << std::endl;
	  out << "-- -- number of connected components per shelling order:";
	  for(unsigned j = 1; j <= this->m_face_shelling_forests[i]->get_maximal_shelling_order(); j++)
	    out << " " << this->m_face_shelling_forests[i]->get_number_of_shells_of_same_order(j);
	  out << std::endl;
	  out << "-- -- number of cells per shelling order:";
	  unsigned n = 0;
	  for(unsigned j = 1; j <= this->m_face_shelling_forests[i]->get_maximal_shelling_order(); j++)
	    {
	      n += this->m_face_shelling_forests[i]->get_number_of_cells_of_shelling_order(j);
	      out << " " << this->m_face_shelling_forests[i]->get_number_of_cells_of_shelling_order(j);
	    }
	  out << std::endl;
	  out << "-- -- total number of cells: " << n << std::endl << std::endl;
	  out << "-- Ball Shelling Forest:" << std::endl;
	  out << "-- -- maximal shelling order: " << this->m_ball_shelling_forests[i]->get_maximal_shelling_order() << std::endl;
	  out << "-- -- number of connected components per shelling order:";
	  for(unsigned j = 1; j <= this->m_ball_shelling_forests[i]->get_maximal_shelling_order(); j++)
	    out << " " << this->m_ball_shelling_forests[i]->get_number_of_shells_of_same_order(j);
	  out << std::endl;
	  out << "-- -- number of cells per shelling order:";
	  n = 0;
	  for(unsigned j = 1; j <= this->m_ball_shelling_forests[i]->get_maximal_shelling_order(); j++)
	    {
	      n += this->m_ball_shelling_forests[i]->get_number_of_cells_of_shelling_order(j);
	      out << " " << this->m_ball_shelling_forests[i]->get_number_of_cells_of_shelling_order(j);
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

      for(unsigned i = 0; i < this->get_number_of_shelling_forests.size(); i++)
	{
  
	  std::ostringstream f_name_balls_dot;
	  f_name_balls_dot << prefix << "_ball_ shelling_forest_" << i << ".dot";
	  std::ofstream out_balls_dot(f_name_balls_dot.str().c_str());
	  this->m_ball_shelling_forests[i].print(out_balls_dot);
	  out_balls_dot.close();
  
	  std::ostringstream f_name_faces_dot;
	  f_name_faces_dot << prefix << "_face_shelling_forest_" << i << ".dot";
	  std::ofstream out_faces_dot(f_name_faces_dot.str()..c_str());
	  this->m_face_shelling_forests[i].print(out_faces_dot);
	  out_faces_dot.close();

	}

      //nothing to report for the moment
      assert(false);
    }

  }//end namespace Modules

}//end namespace SBL

#endif
