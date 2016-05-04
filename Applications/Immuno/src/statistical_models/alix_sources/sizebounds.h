#ifndef __SIZEBOUNDS__
#define __SIZEBOUNDS__

//number of bits necessary to represent the alphabet
#define ALPHABET_BITS 5
// xsm: If ALPHABET_CARD > 10, the symbols whose code is > 9 
//  will be printed as A, B, C ...
// does not work for ALPHABET_CARD > 36 (see cxtstring.h) to_string() 
#define ALPHABET_CARD  20 //must be compatible

#define INDEP_CONTEXT 0

//#define DONTCHECKWITHAC

#ifndef MAX_CXT
#define MAX_CXT 64
#endif

//since MAXIJ*(2*MAXIJ + 1) + MAXIJ >= k
//taking the minimum MAXIIJ that satisfies the precedent equations yields:
//MAXIJ = ceil((-2 + sqrt(4+8*K))/4)

#if MAX_CXT <= 32
#define MAXIJ	4
#elif MAX_CXT <= 64
#define MAXIJ	6
#elif MAX_CXT <= 96
#define MAXIJ	7
#elif MAX_CXT <= 128 
#define MAXIJ	8
#elif MAX_CXT <= 256
#define MAXIJ	11
#elif MAX_CXT <= 512
#define MAXIJ	16
#elif MAX_CXT <= 1024
#define MAXIJ	23
#elif MAX_CXT <= 1536
#define MAXIJ	28
#elif MAX_CXT <= 2048
#define MAXIJ	32
#else
#define MAXIJ	33 //???
#endif
/*
#if MAXIJ <= 6 
#pragma message("MAXIJ <= 6")
#elif MAXIJ==7
#pragma message("MAXIJ = 7")
#elif MAXIJ==8
#pragma message("MAXIJ = 8")
#else
#pragma message("MAXIJ >= 9")
#endif
*/

#define DIM2D  (2*MAXIJ+1)
#define VOL2D  ((DIM2D*DIM2D)-1)
#define VOL2DCAUSAL (2*(MAXIJ+1)*MAXIJ)

#define MAXI   VOL2DCAUSAL
#define DIM1D (2*MAXI+1)
#define VOL1D (2*MAXI)
#define VOL1DCAUSAL (MAXI)


#if VOL2DCAUSAL < MAX_CXT
#   undef MAX_CXT
#	define MAX_CXT VOL2DCAUSAL
#elif VOL1DCAUSAL < MAX_CXT
#	undef MAX_CXT
#	define MAX_CXT VOL1DCAUSAL
#endif

#endif
