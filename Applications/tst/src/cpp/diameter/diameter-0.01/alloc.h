/*************************************************************************
 *  -
 *
 * $Id: alloc.h 150 2012-03-08 19:26:01Z fcazals $
 *
 * Copyright INRIA
 *
 * AUTHOR:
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

#ifndef _alloc_h_
#define _alloc_h_

#include <stdlib.h>
#include <string.h>


extern void *_AllocateListOfPoints( const int n, const int dim );



typedef struct {
  double *extremity1;
  double *extremity2;
  double squareDiameter;
  int reduction_mode;
} typeSegment;



extern void *_AllocateListOfSegments( const int n );



typedef struct {
  int n;
  int nalloc;
  typeSegment *seg;
} typeListOfSegments;



extern int _AddSegmentToList( typeSegment *s, typeListOfSegments *list );


#endif
