#ifndef _CODELENGTH_H_
#define _CODELENGTH_H_

//#include <boost/math/special_functions/gamma.hpp>

#include "CGAL/assertions.h"

template <class Kernel_d>
class Codelength{
  
public:
//  typedef typename Kernel_d::FT			FTdouble;//BE CAREFUL when uncommenting this, EXPLICIT CONVERSIONS WITH CGAL::to_double are performed :     FTdouble r2=CGAL::to_double(v.squared_length()); 
// AND (*dim)*log2(CGAL::to_double(*precision))
  typedef double FTdouble;
  typedef typename Kernel_d::FT FT;
  typedef typename Kernel_d::Point_d		Point_d;
  typedef typename Kernel_d::Vector_d		Vector_d;
  
protected:
  //finite & fixed precision
  static FT * precision;
//  static unsigned long long int * M; //for angle discretization of spherical coordinates, in fact, we just need to break Z^n into M disjoint wedges (see Demba E. Ba's thesis)
//  static FTdouble log2M;
  static int * dim;
  //precalculated constant
  static FTdouble log2C_d;
  

public:
  //log volume
  FTdouble uniform_sphere(FT squared_radius){
    CGAL_precondition(precision != NULL);
    CGAL_precondition(dim != NULL);
    FTdouble logr_to_dim=(*dim/2.0) * log2(CGAL::to_double(squared_radius));// we divide by 2 to get the length (not squared)

    return logr_to_dim + log2C_d;//log2C_d takes into account precision
  }
  
  ///Elias-Rissanen's coding of unbounded unsigned integers. Universal prior on integers. Non-integer codelengths are allowed.
  FTdouble uint_code_length(FTdouble integer){
//       if(!(integer>=0)){
// 	cout<<"integer is "<<integer<<endl;cout.flush();
//       }
      CGAL_precondition(integer>=0);
      //FTdouble aux=abs(integer);
      FTdouble aux=integer;
      if(aux>0){
	aux=log2(aux);
	FTdouble aux2=log2(aux);
	while(aux2>0){
	  aux+=aux2;
	  aux2=log2(aux2);
	}
	return aux+2.518535139;//1+1.518535139=log 2c=log2 + log c=1+log c //1 to tell if zero or not
      }else	
	return 1;
  }

  ///convert a double to integer according to precision then encode integer
  FTdouble double_code_length(FTdouble _double){
    return uint_code_length(_double/CGAL::to_double(*precision));
  }


  ///This is for calculating the codelength of an integer(>0) for which the log2 of its value is given
  FTdouble log2uint_code_length(FTdouble log2integer){
    FTdouble aux=log2integer;
    if(aux>0){
      FTdouble aux2=log2(aux);
      while(aux2>0){
	aux+=aux2;
	aux2=log2(aux2);
      }
      return aux+2.518535139;//1+1.518535139=log 2c=log2 + log c=1+log c //1 to tell if zero or not
    }else //aux==0 , the integer is 1
      return 2.518535139;// log 2c
  }



  ///Here we use the method and the approximations proposed in "Integer Polar Coordinates for Compression" (Ba, Goyal - ISIT2007)
  ///for calculating an approximated description length for a vector v defined by two points discretized to the assumed precision
  ///The vector description is based on its polar coordinates.
  ///It yields a description cost that depends only on the vector's length 
  ///the pseudoradius is estimated using the volume of the sphere wedge as an approximation of the number of lattice points contained
  ///Vol=r^d * C_d 
  ///C_d=(pi^(d/2)/gamma(d/2+1))/ (M * precision^d)
  ///Thus log(C_d)=(d/2)log(pi) - loggamma(d/2+1) - log M - d log(precision)
  ///In fact, M (#wedges) is not needed for theoretical coding
  ///Thus each vector has a codelength that depends only on sphere volume which approximates the number of discrete vector that have a shorter code length
  ///assuming that there is some enumerating algorithm with a tie breaking policy
  FTdouble cost(Point_d p1, Point_d p2){
    CGAL_precondition(precision != NULL);//we don't need to check this if this function is protected
//    CGAL_precondition(M != NULL);
    CGAL_precondition(dim != NULL);

    //HERE WE SHOULD ROUND EACH COORDINATE AFTdoubleER DIVIDING BY precision
    Vector_d v=(p2-CGAL::ORIGIN)/(*precision)-(p1-CGAL::ORIGIN)/(*precision);
    
    
    
//    FTdouble r_to_dim=pow(v.squared_length(),*dim/2.0);// we divide by 2 to get the length (not squared)
    FTdouble r2=CGAL::to_double(v.squared_length());
    if(r2>0){
    FTdouble logr_to_dim=(*dim/2.0) * log2(r2);// we divide by 2 to get the length (not squared)
    
//    return int_code_length(round(r_to_dim * C_d)) + log2M; //THIS YIELDS A TOO LARGE NUMBER
// we approximate log*(ab) as log*(a) + log(b)
      return log2uint_code_length(logr_to_dim) + log2C_d ; //+log2M // wedge description not needed for theoretical coding
    }else
      return uint_code_length(0);//codelength for 0
  }

   ///simple coordinatewise coding
   FTdouble cost(Vector_d v){
     CGAL_precondition(precision != NULL);
     
     FTdouble aux=0;
     for(int i=0;i<v.dimension();i++){
       FTdouble trunc_v_i=abs(
	 (1.0/CGAL::to_double(*precision)
	   
	) * CGAL::to_double(v[i]));
       aux=uint_code_length(trunc_v_i)+1;//one bit for sign
//       aux+=(trunc_v_i?log2(trunc_v_i)+2:1);//one bit to tell zero or non zero //+1 for the sign, log is an approximation of log*
// //      aux+=trunc_v_i+2;//UNARY ENCODING length=n+1, +1 for the sign 
     }
    return aux;
  }

  
  static void set_precision(FTdouble c){
    //check if it's already initialized
    CGAL_precondition(precision == NULL);
    precision=new FT(c);
  }
  
//   static void set_M(unsigned long long int m){
//     //check if it's already initialized
//     CGAL_precondition(M == NULL);
//     M=new unsigned long long int(m);
//     log2M=round(log2(*M));
//   }

  static void set_dim(int d){
    //check if it's already initialized
    CGAL_precondition(dim == NULL);
//    CGAL_precondition(M != NULL);
    CGAL_precondition(precision != NULL);
    dim=new int(d);  
    
    //Thus log(C_d)=(d/2)log(pi) - loggamma(d/2+1) - log M - d log(precision)
    log2C_d=(*dim/2.0)*log2(CGAL_PI) - lgamma(*dim/2.0+1.0)/log(2)  - (*dim)*log2(CGAL::to_double(*precision));//- log2(*M)//no wedges for theoretical coding
/*    FTdouble aux2=log2(log2C_d);
    while(aux2>0){
      log2C_d+=aux2;
      aux2=log2(aux2);
    }*/
    cout<<"log2C_d is : "<<log2C_d<<endl;
    
  }

};

template <class Kernel_d>
typename Codelength<Kernel_d>::FT* Codelength<Kernel_d>::precision=NULL;

// template <class Kernel_d>
// unsigned long long int* Codelength<Kernel_d>::M=NULL;

template <class Kernel_d>
int* Codelength<Kernel_d>::dim=NULL;

template <class Kernel_d>
typename Codelength<Kernel_d>::FTdouble Codelength<Kernel_d>::log2C_d=-1;


//template <class Kernel_d>
//typename Codelength<Kernel_d>::FTdouble Codelength<Kernel_d>::log2M=-1;



#endif


