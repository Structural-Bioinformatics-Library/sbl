#include "random48.h"
ulong random48::A[3] = { 0x0000E66D, 0x0000DEEC, 0x00000005 }; /* the multiplier */
ulong random48::C    = 0x0000000B;  /* the constant term */
void 
random48::update_buffer(void)
{
/* This function generates the same sequence as the HP-UX implementation */
    ulong cy;

    mpy48(X,A,X);

    X[0] += C;
    cy = X[0]&0x00010000;
    X[0] &= 0xFFFF;

    if ( cy ) {
	X[1]++;
	cy = X[1]&0x00010000;
	X[1] &= 0xFFFF;
	if ( cy ) {
	    X[2]++;
	    X[2] &= 0xFFFF;
	}
    }
}

void random48::mpy48(ulong *X, ulong *A, ulong *Y)
/* multiplies 2 48-bit numbers mod 2^48 */
{
    ulong Y0, Y1, Y2;
    register ulong yh, p1, p2, p1l, p1h, p2l, p2h;

    Y0 = X[0]*A[0];
    yh = Y0 >>16;   /* high order 16 bits */
    Y0 &= 0xFFFF;     /* low order 16 bits */

    p1 = X[0]*A[1];
    p1l = p1 & 0xFFFF;
    p1h = p1 >> 16;

    p2 = X[1]*A[0];
    p2l = p2 & 0xFFFF;
    p2h = p2 >> 16;

    Y1 = yh + p1l + p2l;
    yh = (Y1 >> 16) + p1h + p2h;
    Y1 &= 0xFFFF;   /* low order 16 bits of second digit */

    Y2 = X[2]*A[0]+X[1]*A[1]+X[0]*A[2]+yh;  /* don't care about carry here */
    Y2 &= 0xFFFF;

    /* store result */
    Y[0] = Y0;
    Y[1] = Y1;
    Y[2] = Y2;
}
