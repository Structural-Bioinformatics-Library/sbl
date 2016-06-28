// Copyright (c) 2008-2016 Inria Sophia Antipolis - Méditerranée (France).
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
// Author(s)     : Noel Malod-Dognin
//                 Rumen Andonov
// Contact       : sbl-contact@inria.fr
//                
//

#ifndef SYMBOLS_1
#define SYMBOLS_1
using namespace std;

//Real special values
#warning "The following INFINITY macro has been removed, check stability of the code. Infinite tags have been replaced by maximal and lowest possible values"
//#define INFINITY 1000000

//Stats of an object
#define NOT_INITIALIZED 0
#define INITIALIZED     1
#define WORKING         2
#define FINISHED        3

//Stats of a solution
#define OPTIMAL         100
#define EPSILON         101
#define APPROXIMATE     102
#define MAX_ITER        103

//Reason of an approximation
#define TIME_LIMIT      200
#define NODE_NUMBER     201
#define ERROR           202

//Error codes
#define MEM_ALLOCATION  300
#define UNKNOW          301

#endif
