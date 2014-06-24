#ifndef __KT
#define __KT


#include "gsl/gsl_sf_gamma.h"
//#include "qfloat.h"
//#include "ehead.h"

#include <vector>
#include <math.h>
#define M_PI       3.14159265358979323846
#define M_LNPI log(M_PI)
// #define L_M_LN2  log(2.0)

//#define _CHECK_NUMERIC_

/*extern "C" {
    extern long double lgaml(long double);
};
*/


/*extern "C" {
    extern int qlgam(qfloat *,qfloat *);
};
inline qfloat qlgam (qfloat x)
{
  qfloat y;
  qlgam (&x,&y);
  return y;
}
*/

//#define FLOAT_TYPE long double
//#define FLOAT_TYPE qfloat
#define FLOAT_TYPE double

template <class VectorType>
FLOAT_TYPE KTEstimator(VectorType &v, int alpha)
{
	FLOAT_TYPE alpha_2 = (FLOAT_TYPE)alpha / 2.0;
	FLOAT_TYPE value = 0;
	FLOAT_TYPE total = 0;
	int occuring = 0;

	//Sum Log[ Gamma ( n_sa(x) + 1/2) ]
	for(int symbolIter=0; symbolIter<alpha; symbolIter++)
	{
		total += v[symbolIter];
		if (v[symbolIter] > 0)
		{
			occuring++;
                        value -= lgamma(v[symbolIter] + 0.5);
			//value -= gsl_sf_lngamma(v[symbolIter] + 0.5);
                        //value -= lgaml(v[symbolIter] + 0.5);
                        //value -= qlgam(v[symbolIter] + 0.5);
			// DEBUG
			// std::cerr << symbolIter << " " << v[symbolIter] << " " 
			//	  << value << " " << total << std::endl;
		}
		


	}
	//Add Log[ Gamma(1/2)] for non occuring symbols
	value -= (alpha-occuring) * 0.5 * M_LNPI;
	//std::cerr << alpha << " " << occuring << " "
	//	  << M_LNPI << std::endl;

        value -=  lgamma(alpha_2);  
//	value -=  gsl_sf_lngamma(alpha_2);
//        value -=  lgaml(alpha_2);
//        value -=  qlgam(alpha_2);

        value += lgamma(total + alpha_2) + alpha_2 * M_LNPI;
//	value += gsl_sf_lngamma(total + alpha_2) + alpha_2 * M_LNPI;
//        value += lgaml(total + alpha_2) + alpha_2 * M_LNPI;
//        value += qlgam(total + alpha_2) + alpha_2 * M_LNPI;

	return value / M_LN2;
}

#endif
