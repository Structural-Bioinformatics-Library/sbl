#ifndef __RANDOM48__
#define __RANDOM48__
//#pragma message("including random48")

#include "math.h"
#include "misc.h"

/* 48-bit numbers are stored as arrays of 3 32-bit longs, each holding
   16 bits of the number (the waste is on purpose, so we can multiply 
   16-bit numbers without overflow) */

//#define ulong unsigned long
#define SEED0 0x330E

#define D_2_16 ((double)(1L<<16))
#define D_2_32 (D_2_16*D_2_16)
#define D_2_48 (D_2_32*D_2_16)

class random48 {
	ulong X[3];            // state variable
	static ulong A[3], C;  // constants
	double g, gN, log_g, c0; // quantities used in geometric dist.
	unsigned N;			// range for geometric dist.
	unsigned M, NM; // number of bins and bin size for scaled geometric dist
private:
	void mpy48(ulong *, ulong *, ulong *);
	void update_buffer();
public:
	random48() {
		X[0] = 0x0000330E; X[1]=0x00000001; X[2]=0x00000000; // default seed
	}
	random48(long seedval) { seed(seedval); }
	random48(ulong seedval) { seed(seedval); }
	void seed(long seedval) {
		ulong s = (ulong)seedval;
		X[2] = (s>> 16);
		X[1] = s & 0xFFFF;
		X[0] = SEED0;
	}
	void srand48(long seedval) { seed(seedval); }  // for compatibility
	void seed(ulong seedval) { seed((long)seedval); }
	
	long mrand48(void)  // random long
	{
		/* This function generates the same sequence as the HP-UX implementation */

		update_buffer();
		return (long)((X[2]<<16)+X[1]);
	}
	long l() { return mrand48(); } // random long
	long lrand48()
	{
		return (long)(((ulong)mrand48())>>1);
	}
	ulong u() { return (ulong)mrand48(); } // random ulong
	double d() { return drand48(); }   // random double in [0..1)
	double drand48() {
	/* This function IS NOT GUARANTEED TO generate the same sequence as the HP-UX 
		implementation (TO DO) */
		double d;

		update_buffer();
		d = (double)X[2]*D_2_32 + (double)X[1]*D_2_16 + (double)X[0];
		return d/D_2_48;
	}
	
	// uniform distribution in 0..N-1
	ulong uniform(unsigned N) {
		return (ulong)floor(N*d());
	}
	// geometric distribution in [0..(N-1)] P(i) = c0*g^i, g < 1
	void init_scaled_geom(double gamma, unsigned NN, unsigned MM) {
		g = gamma;
		N = NN;	  // range
		M = MM;   // number of bins
		NM = N/M; // bin size
		log_g = log(g);
		gN = pow(g,(int)M);
		c0 = (1-g)/(1-gN);
		log_g = log(g);
	}
	void init_geom(double gamma, unsigned NN) {
		init_scaled_geom(gamma, NN, NN);
	}

	ulong scaled_geom(double gamma, unsigned NN, unsigned MM) { 
		// when called with parameters, initializes the constants used in
		// subsequent calls
		init_scaled_geom(gamma, NN,MM);
		return scaled_geom();
	}
	ulong scaled_geom() { // must be preceeded by at least one call to scaled_geom(g,N)
		double x = d();
		unsigned i = (int)floor(log(1-(1-gN)*x)/log_g);
		return i*NM+uniform(NM);
	}
	
	ulong geom(double gamma, unsigned NN) {
		return scaled_geom(gamma, NN, NN);
	}
	ulong geom() {
		double x = d();
		unsigned i = (int)floor(log(1-(1-gN)*x)/log_g);
		return i;
	}
};
#endif