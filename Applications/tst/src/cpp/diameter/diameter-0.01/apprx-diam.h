/*************************************************************************
 *  -
 *
 * $Id: apprx-diam.h 440 2012-11-30 14:25:44Z alheriti $
 *
 * Copyright INRIA
 *
 * Author:
 * Gregoire Malandain (greg@sophia.inria.fr)
 * 
 * CREATION DATE: 
 * Mon May 15 2000
 *
 *
 * ADDITIONS, CHANGES
 * 
 *
 */

 #ifdef __cplusplus
 extern "C" {
 #endif 

#ifndef _apprx_diam_h_
#define _apprx_diam_h_

#include <exact-diam.h>

extern void _VerboseInApprxDiam();
extern void _NoVerboseInApprxDiam();

extern double _EstimeDiameterInOneList( typeSegment *theDiam,
					double **theList,
					const int first,
					const int last,
					const int dim,
					double _epsilon_ );

#endif


 #ifdef __cplusplus
 }
 #endif 