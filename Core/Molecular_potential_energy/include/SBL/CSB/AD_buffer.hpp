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
//
#ifndef _SBL_CSB_AD_BUFFER_HPP_
#define _SBL_CSB_AD_BUFFER_HPP_


/**
   \file AD_buffer.hpp
   \brief Todo
   \author Frederic Cazals and Tom Dreyfus
   \details
   <b>Namespace</b>: CSB\n

  <b>Dependency level</b>: 0\n
 
   <b>Dependency list</b> : None\n

   <b>External Dependency list</b> : 

*/

#ifndef _SBL_CSB_AD_STACK_HPP_
#include <SBL/CSB/AD_stack.hpp>
#endif

namespace SBL
{
  namespace CSB
  {
    //List of classes
    template <class Dummy> class T_AD_buffer;


    /**
       \sbl_add_package_internal_class{Molecular_potential_energy,

       \class T_AD_buffer
       
       \brief Todo

       \details Todo

       \tparam Dummy Does nothing.
       }
    */    
    template <class Dummy = void>
    class T_AD_buffer
    {
      typedef T_AD_stack<> AD_stack;
    public:
      /************ MEASUREMENT OF PUSH/POP TRAFFIC *************/

      static int mmftraffic;
      static int mmftrafficM;

      static void addftraffic(int n) {
	mmftraffic = mmftraffic+n ;
	while (mmftraffic >= 1000000) {
	  mmftraffic = mmftraffic-1000000 ;
	  ++mmftrafficM ;
	}
	while (mmftraffic < 0) {
	  mmftraffic = mmftraffic+1000000 ;
	  --mmftraffic ;
	}
      }

      static void printtraffic() {
	AD_stack::printctraffic_() ;
	printf(" F Traffic: ") ;
	AD_stack::printbigbytes(mmftrafficM, 1000000, mmftraffic) ;
	printf(" bytes\n") ;
      }

      /************************** integer*4 ************************/
      static int adi4buf[512] ;
      static int adi4ibuf;
      static int adi4lbuf[512] ;
      static int adi4ilbuf;
      static int adi4inlbuf; /*=FALSE*/

      template <class Integer>
      static void pushinteger4(Integer x) {
	addftraffic(4) ;
	if (adi4ilbuf != -1) {
	  adi4ilbuf = -1 ;
	  adi4inlbuf = 0 ; /*=FALSE*/
	}
	if (adi4ibuf >= 511) {
	  adi4buf[511] = x ;
	  AD_stack::pushNarray((char *)adi4buf, 512*4) ;
	  addftraffic(-512*4) ;
	  adi4ibuf = 0 ;
	} else {
	  adi4buf[adi4ibuf] = x ;
	  ++adi4ibuf ;
	}
      }

      template <class Integer>
      static void lookinteger4(Integer *x) {
	if (adi4ilbuf == -1) {
	  adi4ilbuf = adi4ibuf ;
	  AD_stack::resetadlookstack_() ;
	}
	if (adi4ilbuf <= 0) {
	  AD_stack::lookNarray((char *)adi4lbuf, 512*4) ;
	  adi4inlbuf = 1 ; /*=TRUE*/
	  adi4ilbuf = 511 ;
	  *x = adi4lbuf[511] ;
	} else {
	  --adi4ilbuf ;
	  if (adi4inlbuf)
	    *x = adi4lbuf[adi4ilbuf] ;
	  else
	    *x = adi4buf[adi4ilbuf] ;
	}
      }

      template <class Integer>
      static void popinteger4(Integer *x) {
	if (adi4ilbuf != -1) {
	  adi4ilbuf = -1 ;
	  adi4inlbuf = 0 ; /*=FALSE*/
	}
	if (adi4ibuf <= 0) {
	  AD_stack::popNarray((char *)adi4buf, 512*4) ;
	  adi4ibuf = 511 ;
	  *x = adi4buf[511] ;
	} else {
	  --adi4ibuf ;
	  *x = adi4buf[adi4ibuf] ;
	}
      }

      /*************************** bits *************************/
      static unsigned int adbitbuf;
      static int adbitibuf;
      static unsigned int adbitlbuf;
      static int adbitilbuf;
      static int adbitinlbuf; /*=FALSE*/

      static void pushbit(int bit) {
	if (adbitilbuf != -1) {
	  adbitilbuf = -1 ;
	  adbitinlbuf = 0 ; /*=FALSE*/
	}
	adbitbuf<<=1 ;
	if (bit) adbitbuf++ ;
	if (adbitibuf>=32) {
	  pushinteger4(adbitbuf) ;
	  adbitbuf = 0 ;
	  adbitibuf = 1 ;
	} else
	  adbitibuf++ ;
      }

      static int lookbit() {
	int bit ;
	if (adbitilbuf==-1) {
	  adbitilbuf=adbitibuf ;
	  AD_stack::resetadlookstack_() ;
	  adbitlbuf = adbitbuf ;
	  adbitinlbuf = 1 ; /*=TRUE*/
	}
	if (adbitilbuf<=1) {
	  lookinteger4((int*)&adbitlbuf) ;
	  adbitilbuf = 32 ;
	} else
	  adbitilbuf-- ;
	bit = adbitlbuf%2 ;
	adbitlbuf>>=1 ;
	return bit ;
      }

      static int popbit() {
	int bit ;
	if (adbitilbuf != -1) {
	  adbitilbuf = -1 ;
	  adbitinlbuf = 0 ; /*=FALSE*/
	}
	if (adbitibuf<=1) {
	  popinteger4((int*)&adbitbuf) ;
	  adbitibuf = 32 ;
	} else
	  adbitibuf-- ;
	bit = adbitbuf%2 ;
	adbitbuf>>=1 ;
	return bit ;
      }

      /************************* controls ***********************/

      static void pushcontrol1b(int cc) {
	pushbit(cc) ;
      }

      static void popcontrol1b(int *cc) {
	*cc = (popbit()?1:0) ;
      }

      static void lookcontrol1b(int *cc) {
	*cc = (lookbit()?1:0) ;
      }

      static void pushcontrol2b(int cc) {
	pushbit(cc%2) ;
	cc >>= 1 ;
	pushbit(cc) ;
      }

      static void popcontrol2b(int *cc) {
	*cc = (popbit()?2:0) ;
	if (popbit()) (*cc)++ ;
      }

      static void lookcontrol2b(int *cc) {
	*cc = (lookbit()?2:0) ;
	if (lookbit()) (*cc)++ ;
      }

      static void pushcontrol3b(int cc) {
	pushbit(cc%2) ;
	cc >>= 1 ;
	pushbit(cc%2) ;
	cc >>= 1 ;
	pushbit(cc) ;
      }

      static void popcontrol3b(int *cc) {
	*cc = (popbit()?2:0) ;
	if (popbit()) (*cc)++ ;
	(*cc) <<= 1 ;
	if (popbit()) (*cc)++ ;
      }

      static void lookcontrol3b(int *cc) {
	*cc = (lookbit()?2:0) ;
	if (lookbit()) (*cc)++ ;
	(*cc) <<= 1 ;
	if (lookbit()) (*cc)++ ;
      }

      static void pushcontrol4b(int cc) {
	pushbit(cc%2) ;
	cc >>= 1 ;
	pushbit(cc%2) ;
	cc >>= 1 ;
	pushbit(cc%2) ;
	cc >>= 1 ;
	pushbit(cc) ;
      }

      static void popcontrol4b(int *cc) {
	*cc = (popbit()?2:0) ;
	if (popbit()) (*cc)++ ;
	(*cc) <<= 1 ;
	if (popbit()) (*cc)++ ;
	(*cc) <<= 1 ;
	if (popbit()) (*cc)++ ;
      }

      static void lookcontrol4b(int *cc) {
	*cc = (lookbit()?2:0) ;
	if (lookbit()) (*cc)++ ;
	(*cc) <<= 1 ;
	if (lookbit()) (*cc)++ ;
	(*cc) <<= 1 ;
	if (lookbit()) (*cc)++ ;
      }

      static void pushcontrol5b(int cc) {
	pushbit(cc%2) ;
	cc >>= 1 ;
	pushbit(cc%2) ;
	cc >>= 1 ;
	pushbit(cc%2) ;
	cc >>= 1 ;
	pushbit(cc%2) ;
	cc >>= 1 ;
	pushbit(cc) ;
      }

      static void popcontrol5b(int *cc) {
	*cc = (popbit()?2:0) ;
	if (popbit()) (*cc)++ ;
	(*cc) <<= 1 ;
	if (popbit()) (*cc)++ ;
	(*cc) <<= 1 ;
	if (popbit()) (*cc)++ ;
	(*cc) <<= 1 ;
	if (popbit()) (*cc)++ ;
      }

      static void lookcontrol5b(int *cc) {
	*cc = (lookbit()?2:0) ;
	if (lookbit()) (*cc)++ ;
	(*cc) <<= 1 ;
	if (lookbit()) (*cc)++ ;
	(*cc) <<= 1 ;
	if (lookbit()) (*cc)++ ;
	(*cc) <<= 1 ;
	if (lookbit()) (*cc)++ ;
      }

      /************************** real*4 ************************/
      static float adr4buf[512] ;
      static int adr4ibuf ;
      static float adr4lbuf[512] ;
      static int adr4ilbuf ;
      static int adr4inlbuf ;

      static void pushreal4(float x) {
	addftraffic(4) ;
	if (adr4ilbuf != -1) {
	  adr4ilbuf = -1 ;
	  adr4inlbuf = 0 ;
	}
	if (adr4ibuf >= 511) {
	  adr4buf[511] = x ;
	  AD_stack::pushNarray((char *)adr4buf, 512*4) ;
	  addftraffic(-512*4) ;
	  adr4ibuf = 0 ;
	} else {
	  adr4buf[adr4ibuf] = x ;
	  ++adr4ibuf ;
	}
      }

      static void lookreal4(float *x) {
	if (adr4ilbuf == -1) {
	  adr4ilbuf = adr4ibuf ;
	  AD_stack::resetadlookstack_() ;
	}
	if (adr4ilbuf <= 0) {
	  AD_stack::lookNarray((char *)adr4lbuf, 512*4) ;
	  adr4inlbuf = 1 ;
	  adr4ilbuf = 511 ;
	  *x = adr4lbuf[511] ;
	} else {
	  --adr4ilbuf ;
	  if (adr4inlbuf)
	    *x = adr4lbuf[adr4ilbuf] ;
	  else
	    *x = adr4buf[adr4ilbuf] ;
	}
      }

      static void popreal4(float *x) {
	if (adr4ilbuf != -1) {
	  adr4ilbuf = -1 ;
	  adr4inlbuf = 0 ;
	}
	if (adr4ibuf <= 0) {
	  AD_stack::popNarray((char *)adr4buf, 512*4) ;
	  adr4ibuf = 511 ;
	  *x = adr4buf[511] ;
	} else {
	  --adr4ibuf ;
	  *x = adr4buf[adr4ibuf] ;
	}
      }

      /************************** real*8 ************************/
      static double adr8buf[512] ;
      static int adr8ibuf ;
      static double adr8lbuf[512] ;
      static int adr8ilbuf ;
      static int adr8inlbuf ;

      static void pushreal8(double x) {
	addftraffic(8) ;
	if (adr8ilbuf != -1) {
	  adr8ilbuf = -1 ;
	  adr8inlbuf = 0 ;
	}
	if (adr8ibuf >= 511) {
	  adr8buf[511] = x ;
	  AD_stack::pushNarray((char *)adr8buf, 512*8) ;
	  addftraffic(-4096) ;
	  adr8ibuf = 0 ;
	} else {
	  adr8buf[adr8ibuf] = x ;
	  ++adr8ibuf ;
	}
      }

      static void lookreal8(double *x) {
	if (adr8ilbuf == -1) {
	  adr8ilbuf = adr8ibuf ;
	  AD_stack::resetadlookstack_() ;
	}
	if (adr8ilbuf <= 0) {
	  AD_stack::lookNarray((char *)adr8lbuf, 512*8) ;
	  adr8inlbuf = 1 ;
	  adr8ilbuf = 511 ;
	  *x = adr8lbuf[511] ;
	} else {
	  --adr8ilbuf ;
	  if (adr8inlbuf)
	    *x = adr8lbuf[adr8ilbuf] ;
	  else
	    *x = adr8buf[adr8ilbuf] ;
	}
      }

      static void popreal8(double *x) {
	if (adr8ilbuf != -1) {
	  adr8ilbuf = -1 ;
	  adr8inlbuf = 0 ;
	}
	if (adr8ibuf <= 0) {
	  AD_stack::popNarray((char *)adr8buf, 512*8) ;
	  adr8ibuf = 511 ;
	  *x = adr8buf[511] ;
	} else {
	  --adr8ibuf ;
	  *x = adr8buf[adr8ibuf] ;
	}
      }

      /************************** character ************************/
      static char ads1buf[512] ;
      static int ads1ibuf ;
      static char ads1lbuf[512] ;
      static int ads1ilbuf ;
      static int ads1inlbuf ;

      static void pushcharacter(char x) {
	addftraffic(1) ;
	if (ads1ilbuf != -1) {
	  ads1ilbuf = -1 ;
	  ads1inlbuf = 0 ;
	}
	if (ads1ibuf >= 511) {
	  ads1buf[511] = x ;
	  AD_stack::pushNarray((char *)ads1buf, 512) ;
	  addftraffic(-512) ;
	  ads1ibuf = 0 ;
	} else {
	  ads1buf[ads1ibuf] = x ;
	  ++ads1ibuf ;
	}
      }

      static void lookcharacter(char *x) {
	if (ads1ilbuf == -1) {
	  ads1ilbuf = ads1ibuf ;
	  AD_stack::resetadlookstack_() ;
	}
	if (ads1ilbuf <= 0) {
	  AD_stack::lookNarray((char *)ads1lbuf, 512) ;
	  ads1inlbuf = 1 ;
	  ads1ilbuf = 511 ;
	  *x = ads1lbuf[511] ;
	} else {
	  --ads1ilbuf ;
	  if (ads1inlbuf)
	    *x = ads1lbuf[ads1ilbuf] ;
	  else
	    *x = ads1buf[ads1ilbuf] ;
	}
      }

      static void popcharacter(char *x) {
	if (ads1ilbuf != -1) {
	  ads1ilbuf = -1 ;
	  ads1inlbuf = 0 ;
	}
	if (ads1ibuf <= 0) {
	  AD_stack::popNarray((char *)ads1buf, 512) ;
	  ads1ibuf = 511 ;
	  *x = ads1buf[511] ;
	} else {
	  --ads1ibuf ;
	  *x = ads1buf[ads1ibuf] ;
	}
      }

      /******************* POINTERS (old short 32 bits) ******************/
      static void *adp4buf[512] ;
      static int adp4ibuf ;
      static void *adp4lbuf[512] ;
      static int adp4ilbuf ;
      static int adp4inlbuf ;

      static void pushpointer4(void *x) {
	addftraffic(4) ;
	if (adp4ilbuf != -1) {
	  adp4ilbuf = -1 ;
	  adp4inlbuf = 0 ;
	}
	if (adp4ibuf >= 511) {
	  adp4buf[511] = x ;
	  AD_stack::pushNarray((char *)adp4buf, 512*4) ;
	  addftraffic(-512*4) ;
	  adp4ibuf = 0 ;
	} else {
	  adp4buf[adp4ibuf] = x ;
	  ++adp4ibuf ;
	}
      }

      static void lookpointer4(void **x) {
	if (adp4ilbuf == -1) {
	  adp4ilbuf = adp4ibuf ;
	  AD_stack::resetadlookstack_() ;
	}
	if (adp4ilbuf <= 0) {
	  AD_stack::lookNarray((char *)adp4lbuf, 512*4) ;
	  adp4inlbuf = 1 ;
	  adp4ilbuf = 511 ;
	  *x = adp4lbuf[511] ;
	} else {
	  --adp4ilbuf ;
	  if (adp4inlbuf)
	    *x = adp4lbuf[adp4ilbuf] ;
	  else
	    *x = adp4buf[adp4ilbuf] ;
	}
      }

      static void poppointer4(void **x) {
	if (adp4ilbuf != -1) {
	  adp4ilbuf = -1 ;
	  adp4inlbuf = 0 ;
	}
	if (adp4ibuf <= 0) {
	  AD_stack::popNarray((char *)adp4buf, 512*4) ;
	  adp4ibuf = 511 ;
	  *x = adp4buf[511] ;
	} else {
	  --adp4ibuf ;
	  *x = adp4buf[adp4ibuf] ;
	}
      }

      /********************** POINTERS (new long 64 bits) *****************/
      static void *adp8buf[512] ;
      static int adp8ibuf ;
      static void *adp8lbuf[512] ;
      static int adp8ilbuf ;
      static int adp8inlbuf ;

      template <class Pointer>
      static void pushpointer8(Pointer x) {
	addftraffic(8) ;
	if (adp8ilbuf != -1) {
	  adp8ilbuf = -1 ;
	  adp8inlbuf = 0 ;
	}
	if (adp8ibuf >= 511) {
	  adp8buf[511] = x ;
	  AD_stack::pushNarray((char *)adp8buf, 512*8) ;
	  addftraffic(-512*8) ;
	  adp8ibuf = 0 ;
	} else {
	  adp8buf[adp8ibuf] = x ;
	  ++adp8ibuf ;
	}
      }

      template <class Pointer>
      static void lookpointer8(Pointer*x) {
	if (adp8ilbuf == -1) {
	  adp8ilbuf = adp8ibuf ;
	  AD_stack::resetadlookstack_() ;
	}
	if (adp8ilbuf <= 0) {
	  AD_stack::lookNarray((char *)adp8lbuf, 512*8) ;
	  adp8inlbuf = 1 ;
	  adp8ilbuf = 511 ;
	  *x = adp8lbuf[511] ;
	} else {
	  --adp8ilbuf ;
	  if (adp8inlbuf)
	    *x = adp8lbuf[adp8ilbuf] ;
	  else
	    *x = adp8buf[adp8ilbuf] ;
	}
      }

      template <class Pointer>
      static void poppointer8(Pointer*x) {
	if (adp8ilbuf != -1) {
	  adp8ilbuf = -1 ;
	  adp8inlbuf = 0 ;
	}
	if (adp8ibuf <= 0) {
	  AD_stack::popNarray((char *)adp8buf, 512*8) ;
	  adp8ibuf = 511 ;
	  *x = static_cast<Pointer>(adp8buf[511]);
	} else {
	  --adp8ibuf ;
	  *x = static_cast<Pointer>(adp8buf[adp8ibuf]);
	}
      }

      /********* PRINTING THE SIZE OF STACKS AND BUFFERS ********/

      /** Very complete display of the current size in bytes of
       * the global C stack followed by the auxiliary stacks.
       * Also shows the "looking" stack position if relevant,
       * and -999 if not relevant. */
      static void printallbuffers() {
	int cblocks,csize,lookcblocks,lookcsize,lookbufsize ;
	AD_stack::getbigcsizes_(&cblocks,&csize,&lookcblocks,&lookcsize) ;
	printf("MAIN C stack size :%8iB +%5i bytes (looking:%8iB +%5i)\n",
	       cblocks,csize,lookcblocks,lookcsize) ;
	lookbufsize = ((adi4inlbuf&&adi4ilbuf>=0)?adi4ilbuf*4:-999) ;
	printf(" plus INTs4    :%4i bytes (looking:%4i)\n", adi4ibuf*4, lookbufsize) ;
	lookbufsize = ((adr4inlbuf&&adr4ilbuf>=0)?adr4ilbuf*4:-999) ;
	printf(" plus REALs4   :%4i bytes (looking:%4i)\n", adr4ibuf*4, lookbufsize) ;
	lookbufsize = ((adr8inlbuf&&adr8ilbuf>=0)?adr8ilbuf*8:-999) ;
	printf(" plus REALs8   :%4i bytes (looking:%4i)\n", adr8ibuf*8, lookbufsize) ;
	lookbufsize = ((adp4inlbuf&&adp4ilbuf>=0)?adp4ilbuf*4:-999) ;
	printf(" plus POINTERs4:%4i bytes (looking:%4i)\n", adp4ibuf*4, lookbufsize) ;
	lookbufsize = ((adp8inlbuf&&adp8ilbuf>=0)?adp8ilbuf*8:-999) ;
	printf(" plus POINTERs8:%4i bytes (looking:%4i)\n", adp8ibuf*8, lookbufsize) ;
      }

      static void printbuffertop() {
	int size = 0 ;
	size += adi4ibuf*4 ;
	size += adr4ibuf*4 ;
	size += adr8ibuf*8 ;
	size += adp4ibuf*4 ;
	size += adp8ibuf*8 ;
	size += ads1ibuf ;
	printf("Buffer size:%i bytes i.e. %f Kbytes\n",
	       size, ((float)size)/1024.0) ;
      }

      static void showallstacks() {
	int i ;
	printf("BIT STACK      : %x == %i\n",adbitbuf,adbitbuf) ; 
	printf("INTEGER*4 BUFFER[%i]:",adi4ibuf) ;
	for (i=0 ; i<adi4ibuf ; ++i) printf(" %i",adi4buf[i]) ;
	printf("\n") ;
	printf("REAL*8 BUFFER[%i]:",adr8ibuf) ;
	for (i=0 ; i<adr8ibuf ; ++i) printf(" %d",adr8buf[i]) ;
	printf("\n") ;
	printf("REAL*4 BUFFER[%i]:",adr4ibuf) ;
	for (i=0 ; i<adr4ibuf ; ++i) printf(" %f",adr4buf[i]) ;
	printf("\n") ;
	printf("POINTER*8 BUFFER[%i]:",adp8ibuf) ;
	for (i=0 ; i<adp8ibuf ; ++i) printf(" %x",adp8buf[i]) ;
	printf("\n") ;
	AD_stack::showrecentcstack_() ;
      }

    };//end class T_AD_buffer

    template <class Dummy> int T_AD_buffer<Dummy>::mmftraffic = 0 ;
    template <class Dummy> int T_AD_buffer<Dummy>::mmftrafficM = 0 ;
    template <class Dummy> int T_AD_buffer<Dummy>::adi4buf[512] ;
    template <class Dummy> int T_AD_buffer<Dummy>::adi4ibuf = 0 ;
    template <class Dummy> int T_AD_buffer<Dummy>::adi4lbuf[512] ;
    template <class Dummy> int T_AD_buffer<Dummy>::adi4ilbuf = -1 ;
    template <class Dummy> int T_AD_buffer<Dummy>::adi4inlbuf = 0 ; /*=FALSE*/
    template <class Dummy> unsigned int T_AD_buffer<Dummy>::adbitbuf = 0 ;
    template <class Dummy> int T_AD_buffer<Dummy>::adbitibuf = 1 ;
    template <class Dummy> unsigned int T_AD_buffer<Dummy>::adbitlbuf = 0 ;
    template <class Dummy> int T_AD_buffer<Dummy>::adbitilbuf = -1 ;
    template <class Dummy> int T_AD_buffer<Dummy>::adbitinlbuf = 0 ; /*=FALSE*/
    template <class Dummy> float T_AD_buffer<Dummy>::adr4buf[512] ;
    template <class Dummy> int T_AD_buffer<Dummy>::adr4ibuf = 0 ;
    template <class Dummy> float T_AD_buffer<Dummy>::adr4lbuf[512] ;
    template <class Dummy> int T_AD_buffer<Dummy>::adr4ilbuf = -1 ;
    template <class Dummy> int T_AD_buffer<Dummy>::adr4inlbuf = 0 ;
    template <class Dummy> double T_AD_buffer<Dummy>::adr8buf[512] ;
    template <class Dummy> int T_AD_buffer<Dummy>::adr8ibuf = 0 ;
    template <class Dummy> double T_AD_buffer<Dummy>::adr8lbuf[512] ;
    template <class Dummy> int T_AD_buffer<Dummy>::adr8ilbuf = -1 ;
    template <class Dummy> int T_AD_buffer<Dummy>::adr8inlbuf = 0 ;
    template <class Dummy> char T_AD_buffer<Dummy>::ads1buf[512] ;
    template <class Dummy> int T_AD_buffer<Dummy>::ads1ibuf = 0 ;
    template <class Dummy> char T_AD_buffer<Dummy>::ads1lbuf[512] ;
    template <class Dummy> int T_AD_buffer<Dummy>::ads1ilbuf = -1 ;
    template <class Dummy> int T_AD_buffer<Dummy>::ads1inlbuf = 0 ;
    template <class Dummy> void* T_AD_buffer<Dummy>::adp4buf[512] ;
    template <class Dummy> int T_AD_buffer<Dummy>::adp4ibuf = 0 ;
    template <class Dummy> void* T_AD_buffer<Dummy>::adp4lbuf[512] ;
    template <class Dummy> int T_AD_buffer<Dummy>::adp4ilbuf = -1 ;
    template <class Dummy> int T_AD_buffer<Dummy>::adp4inlbuf = 0 ;
    template <class Dummy> void* T_AD_buffer<Dummy>::adp8buf[512] ;
    template <class Dummy> int T_AD_buffer<Dummy>::adp8ibuf = 0 ;
    template <class Dummy> void* T_AD_buffer<Dummy>::adp8lbuf[512] ;
    template <class Dummy> int T_AD_buffer<Dummy>::adp8ilbuf = -1 ;
    template <class Dummy> int T_AD_buffer<Dummy>::adp8inlbuf = 0 ;


  }//end namespace CSB
  
}//end namespace SBL

#endif
