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
//                 Noel Malod-Dognin 
// Contact       : sbl-contact@inria.fr  
//                
//                
#ifndef _SPACE_FILLING_MODEL_SHELLING_DIAGRAM_COMPARISON_TRAITS_HPP_
#define _SPACE_FILLING_MODEL_SHELLING_DIAGRAM_COMPARISON_TRAITS_HPP_

/**
   \file Space_filling_model_shelling_diagram_comparison_traits.hpp

   \brief  Traits class for instantiating the workflow T_Space_filling_model_shelling_diagram_comparison_workflow.

 */

#ifndef _SBL_MODELS_ARCHIVE_FILE_LOADER_HPP_
#include <SBL/Models/Archive_file_loader.hpp>
#endif

#ifndef _SBL_CADS_CELL_COMPLEX_SHELLING_DIAGRAM_HPP_
#include <SBL/CADS/Cell_complex_shelling_diagram.hpp>
#endif

#ifndef _SBL_IO_CELL_COMPLEX_SHELLING_DIAGRAM_SERIALIZE_HPP_
#include <SBL/IO/Cell_complex_shelling_diagram_serialize.hpp>
#endif

#ifndef _STL_IOSTREAM_
#define _STL_IOSTREAM_
#include <iostream>
#endif

#ifndef _STL_FSTREAM_
#define _STL_FSTREAM_
#include <fstream>
#endif

//List of classes
template <class ParticleTraits>
struct T_Space_filling_model_shelling_diagram_comparison_traits;

/**
   \sbl_add_package_main_class{Space_filling_model_shelling_diagram_comparison, T_Space_filling_model_shelling_diagram_comparison_traits,
   Traits class for instantiating the workflow T_Space_filling_model_shelling_diagram_comparison_workflow.,
  
   \details The only input being the shelling diagrams\, this
   application is designed such that any shelling diagram whose cells
   are particles can be used. The definition of the particle used in
   the shelling diagrams as to be defined in a model of the concept \sbl_ref_package{ParticleTraits}.

   \tparam ParticleTraits Traits class defining the type of particles (atoms or pseudo-atoms) following the concept \sbl_ref_package{ParticleTraits}.
 }
*/
template <class ParticleTraits>
struct T_Space_filling_model_shelling_diagram_comparison_traits
{

  //! Traits class defining the type of particles (atoms or pseudo-atoms) following the concept \sbl_ref_package{ParticleTraits}.
  typedef ParticleTraits                                            Particle_traits;

  //! Representation of a particle of the molecular structure (see \sbl_ref_package{ParticleTraits}).
  typedef typename ParticleTraits::Particle_type                    Particle;

  //! \copydoc SBL::CADS::T_Cell_complex_shelling_diagram
  typedef SBL::CADS::T_Cell_complex_shelling_diagram<Particle>      Atom_shelling_forest;
     
  //! \copydoc SBL::Models::T_Archive_file_loader
  typedef SBL::Models::T_Archive_file_loader
  <boost::archive::xml_iarchive,  Atom_shelling_forest>             Molecular_geometric_model_loader;

  //! @}
  
};//end struct T_Space_filling_model_shelling_diagram_comparison_traits

#endif
