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
#ifndef _SBL_GT_TRIGONOMETRIC_INTERVAL_KERNEL_HPP_
#define _SBL_GT_TRIGONOMETRIC_INTERVAL_KERNEL_HPP_

/** \file Trigonometric_interval_kernel.hpp
    \brief Kernel defining trigonometric operations over number types.
    \author Sebastien Loriot
    \details 
    <b>Namespace</b>: GT\n

    <b>Dependency level</b>: 0\n
 
    <b>External Dependency list</b> :\n

    \li CGAL
*/

#ifdef SBL_WITH_MPFI
#ifndef _SBL_GT_TRIGONOMETRIC_INTERVAL_KERNEL_MPFI_HPP_
#include <SBL/GT/Trigonometric_interval_kernel_mpfi.hpp>
#endif
#else
#ifndef _SBL_GT_TRIGONOMETRIC_INTERVAL_KERNEL_BOOST_HPP_
#include <SBL/GT/Trigonometric_interval_kernel_boost.hpp>
#endif
#endif

#endif 
