#ifndef _DIMD_TOOLS_H_
#define _DIMD_TOOLS_H_

#include <iostream>
using namespace std;

#include <CGAL/constructions_d.h>
#include <CGAL/basic.h>
#include <algorithm>

///This functor calculates the barycenter (mean) of a Point_d set.
///CGAL's implementation doesn't support d-dimensional data because of their use of NULL_VECTOR. Here it is substituted by the use of ORIGIN.
template <class Kernel,  class Iterator>
class T_barycenter_d{
  
public:
  typedef typename Kernel::Point_d            Point_d;
  typedef typename Kernel::Vector_d           Vector_d; 
  typedef typename Kernel::FT           FT; 

  // cf http://www.cgal.org/Manual/latest/doc_html/cgal_manual/Kernel_d/Chapter_main.html
  Point_d operator()(Iterator c_beg, Iterator c_end){

    CGAL_precondition(c_beg != c_end);

    Vector_d v = *c_beg - CGAL::ORIGIN;
    c_beg++;
    size_t count=1;
    
    while (c_beg != c_end) {
      v = v + (*c_beg++ - CGAL::ORIGIN);
      count ++;
    }

    //  CGAL_assertion( count != 0 );

    return CGAL::ORIGIN + v / (FT)count; //no operator/ for long unsigned int
  }
  
};



///This functor calculates the average squared distance of a point_d set to some given point_d p
template <class Kernel, class Iterator>
class T_avg_sqdist_to_point_d{
  
public:
  typedef typename Kernel::Point_d            Point_d;
  typedef typename Kernel::Vector_d           Vector_d; 
  typedef typename Kernel::FT           FT; 

  // cf http://www.cgal.org/Manual/latest/doc_html/cgal_manual/Kernel_d/Chapter_main.html
  FT operator()(Point_d p, Iterator c_beg, Iterator c_end){
    CGAL_precondition(c_beg != c_end);
    
    FT avg_sqdist=0; 

    size_t count=0;

    for(Iterator i=c_beg; i!=c_end; i++){
      avg_sqdist+= CGAL::squared_distance( *i, p);
      count++;
    }

    return avg_sqdist / (FT)count;
    
  }
};

///This functor calculates the max squared distance of a point_d set to some given point_d p
template <class Kernel, class Iterator>
class T_max_sqdist_to_point_d{
  
public:
  typedef typename Kernel::Point_d            Point_d;
  typedef typename Kernel::Vector_d           Vector_d; 
  typedef typename Kernel::FT           FT; 

  // cf http://www.cgal.org/Manual/latest/doc_html/cgal_manual/Kernel_d/Chapter_main.html
  FT operator()(Point_d p, Iterator c_beg, Iterator c_end){
    CGAL_precondition(c_beg != c_end);
    
    FT max_sqdist=0; 


    for(Iterator i=c_beg; i!=c_end; i++){
      max_sqdist = CGAL::max(CGAL::squared_distance( *i, p),max_sqdist);
    }

    return max_sqdist ;
    
  }
};



// What do we need? if we need to keep track of the points which realize the diameter,
// then it is better to have a class with data members
///This functor calculates the diameter of a point_d set, using the naive O(n^2) brute-force algorithm
template <class Kernel, class Iterator>
class T_sq_diameter_d{

public:
  typedef typename Kernel::FT                 FT;
  typedef typename Kernel::Point_d            Point_d;
//  typedef typename Kernel::Vector_d           Vector_d; 
//  typedef typename Container::iterator           c_iterator; 


protected:
  Point_d diam_p, diam_q;// the 2 points which realize the diameter

public:
  FT operator()(Iterator c_beg, Iterator c_end){
    
    CGAL_precondition(c_beg != c_end);
    
    //brute-force
    FT sq_diam=0; 
    
    for(Iterator i=c_beg; i!=c_end; i++)
      for(Iterator j=c_beg; j!=c_end; j++){
	FT aux= CGAL::squared_distance( *i, *j);
	if(aux>sq_diam){
	  sq_diam=aux;
	  diam_p=*i;
	  diam_q=*j;
	}
      }
      
    //cerr<<diam_p<<endl;
    //cerr<<diam_q<<endl;
    
    return sq_diam;
  }
    
};


///This functor calculates the average square diameter of a point_d set
template <class Kernel, class Iterator>
class T_avg_sq_diameter_d{

public:
  typedef typename Kernel::FT                 FT;
  typedef typename Kernel::Point_d            Point_d;

  FT operator()(Iterator c_beg, Iterator c_end){
    
    CGAL_precondition(c_beg != c_end);
    
    FT avg_sq_diam=0.0;
    Point_d mean;//
    T_barycenter_d<Kernel, Iterator> barycentr;
    mean=barycentr(c_beg,c_end);
    T_avg_sqdist_to_point_d<Kernel, Iterator> avg_sqdist;
    //see RPTree paper (Trans. Info. Theory) Corollary 6
    avg_sq_diam=2 * avg_sqdist(mean,c_beg,c_end);
    
    return avg_sq_diam;
  }
    
};


template <class Kernel>
  struct PointdComp {
  bool operator()(const typename Kernel::Point_d & p1, const typename Kernel::Point_d & p2){
    return std::lexicographical_compare(p1.cartesian_begin(),p1.cartesian_end(),p2.cartesian_begin(),p2.cartesian_end());
    } 
  };



#include <exact-diam.h>
#include <alloc.h>
#include <apprx-diam.h>

///This functor calculates the diameter of a point_d set, using Malandain-Boissonat's algorithm and implementation.
///Point representation is converted to the one required in their implementation. 
///"The algorithm is not worst-case optimal but appears to be extremely fast
///under most circumstances, the most noticeable exception occuring when the
///points are distributed on a domain of constant width, e.g. a sphere."
template <class Kernel, class Iterator>
class T_sq_diameter_d_JDB_GM{
  
public:
  typedef typename Kernel::FT                 FT;
  FT operator()(Iterator c_beg, Iterator c_end,double allowed_error){
    CGAL_precondition(c_beg != c_end);
    //we assume that all the points have the same dimension.

    int dim=c_beg->dimension();

    bool exact=(allowed_error==0.0);
    //#ifndef NDEBUG
    //cout<<"allowed_error:"<<allowed_error<<" exact:"<<exact<<endl;
    //#endif

    //exact and approx method don't like duplicate points: let's remove them  
    typedef typename Kernel::Point_d            Point_d;
    //if(exact){
    std::list<Point_d> unique_list(c_beg,c_end);
    PointdComp<Kernel> comp;
    unique_list.sort(comp);
    //cout<<" size before unique"<<unique_list.size()<<endl;
    unique_list.unique();
    //cout<<" size after unique"<<unique_list.size()<<endl;
    
    size_t size=unique_list.size();
    double** listOfPoints = new double*[size];
    
    size_t i=0;

    for( typename std::list<Point_d>::iterator it=unique_list.begin();it!=unique_list.end();it++){
      listOfPoints[i]=new double[dim];
      for(int j=0;j<dim;j++)
	listOfPoints[i][j]=CGAL::to_double((*it)[j]);
      i++;
    }
    
      /*}else{

      for(Iterator it=c_beg;it!=c_end;it++){
	listOfPoints[i]=new double[dim];
	for(int j=0;j<dim;j++)
	  listOfPoints[i][j]=CGAL::to_double((*it)[j]);
	i++;
      }
    }
      */
    typeSegment pair1;
  
    double ret;
    if(exact)
      //THIS FAILS IF THE listOfPoints contains only a set of points that are the same, that's why te condition is checked before
      ret=_ExactDiameterInOneList( &pair1, listOfPoints, 0, size-1, dim );
    else
      ret=_EstimeDiameterInOneList( &pair1, listOfPoints, 0, size-1, dim ,allowed_error); //1% error in diameter estimation
      
    
    for(size_t i=0;i<size;i++)
      delete[] listOfPoints[i];
    delete[] listOfPoints;
    
    return ret;
  }
};

#include <peled-like.h>
///This functor calculates the diameter of a point_d set, using Malandain-Boissonat's implementation of Har-Peled algorithm.
///Point representation is converted to the one required in their implementation. 
template <class Kernel, class Iterator>
class T_sq_diameter_d_Peled{
  
public:
  typedef typename Kernel::FT                 FT;
  FT operator()(Iterator c_beg, Iterator c_end){
    CGAL_precondition(c_beg != c_end);
    //we assume that all the points have the same dimension.
    int dim=c_beg->dimension();
    size_t size=c_end-c_beg;
    double** listOfPoints = new double*[size];//(double *)malloc( sizeof( double *) * size );
    size_t i=0;
    for(Iterator it=c_beg;it!=c_end;it++){
      listOfPoints[i]=new double[dim];
      for(int j=0;j<dim;j++)
	listOfPoints[i][j]=(*it)[j];
      i++;
    }
    
    typeSegment pair1;
    double ret=_Peled_LikeDiameterInOneList( &pair1, listOfPoints, 0, size-1, dim );
    
    for(size_t i=0;i<size;i++)
      delete listOfPoints[i];
    delete listOfPoints;
    
    return ret;
  }
};




/*#include "gdiam.h"
//BE CAREFUL!! DIMENSION IS FIXED in gdiam.h GDIAM_DIM
template <class Kernel, class Iterator>
class T_sq_diameter_d_Har_Peled{

public:
  typedef typename Kernel::FT                 FT;
  typedef typename Kernel::Point_d            Point_d;
//  typedef typename Kernel::Vector_d           Vector_d; 
//  typedef typename Container::iterator           c_iterator; 


protected:
  Point_d diam_p, diam_q;// the 2 points which realize the diameter

public:
  FT operator()(Iterator c_beg, Iterator c_end){
    
    CGAL_precondition(c_beg != c_end);
    
    //gdiam_point* arr=new gdiam_point[c_end-c_beg];
    
    gdiam_point* arr = (gdiam_point *)malloc( sizeof( gdiam_point ) * (c_end-c_beg) );
    int i=0;
    for(Iterator it=c_beg;it!=c_end;it++){
      arr[i]=new gdiam_real[GDIAM_DIM];
      cout<<*it<<" DIM "<<it->dimension()<<endl;
      for(int j=0;j<GDIAM_DIM;j++)
	arr[i][j]=(*it)[j];
      i++;
    }

    GPointPair p= gdiam_approx_diam(arr,c_end-c_beg,0.0);
    return p.distance*p.distance;
  }
    
    //MEMORY NEEDS TO BE DESTROYED
    
};*/

template<class PointerType, class PointedType>
struct Deref{
  PointedType operator()(PointerType x){
    return *x;
  }
};

///This functor calculates the median value of a set of one-dimensional values using
///quick-selection algorithm implemented in std::nth_element
///this algorithm is O(n) in average, there are others that are O(n) worst case, see http://en.wikipedia.org/wiki/Selection_algorithm .
template <class Kernel, class Iterator, class Comp=std::less<typename Kernel::FT >, class Get=Deref<Iterator,typename Kernel::FT> >
class T_median{
  
public:
  typedef typename Kernel::FT                 FT;

  FT operator()(Iterator c_beg, Iterator c_end ){
    CGAL_precondition(c_beg != c_end);

    Comp comp;
    Get get;
    
    FT median;
    size_t size=c_end-c_beg;
    if(size%2==0){ //even
      //cout<<"even"<<endl;
      Iterator res=c_beg+size/2-1;
      
      std::nth_element (c_beg, res, c_end, comp);

      median=get(res);
      
      std::nth_element (c_beg, ++res, c_end, comp);

      median=(median+get(res)) / 2.0;
      
    }else{//odd
      //cout<<"odd"<<endl;
      Iterator res=c_beg+(size+1)/2-1;
      std::nth_element (c_beg, res, c_end, comp);
      median=get(res);
     
    }
    return median;
 }

};



///This functor calculates the median value of a set of one-dimensional values assuming they are sorted
///It uses ValueAccessor to access relevant value of items pointer by Iterator 
template <class Kernel, class Iterator, class ValueAccessor>//, class Less>
class T_median_ordered{
  
public:
  typedef typename Kernel::FT                 FT;

  FT operator()(Iterator c_beg, Iterator c_end){
    CGAL_precondition(c_beg != c_end);

    FT median;
    size_t size=c_end-c_beg;

    ValueAccessor va_f;

    if(size%2==0){ //even
      //cout<<"even"<<endl;
      Iterator res=c_beg+size/2-1;
      
      median=va_f(*res);
      
      res++;

      median=(median+va_f(*res)) / 2.0;
      
    }else{//odd
      //cout<<"odd"<<endl;
      Iterator res=c_beg+(size+1)/2-1;
      
      median=va_f(*res);
     
    }
    return median;
 }

};


///This functor calculates the mean estimator of the given data set
template <class Kernel, class Iterator>
class T_mean_estimator{
  
public:
  typedef typename Kernel::FT                 FT;

  FT operator()(Iterator c_beg, Iterator c_end){
    CGAL_precondition(c_beg != c_end);
    size_t size=c_end-c_beg;
    FT mean=0;
    for(Iterator it=c_beg;it!=c_end;it++)
      mean+=*it;
    mean/=(FT)size;
    return mean;
  }
};


///This functor calculates the variance estimator of the given data set
template <class Kernel, class Iterator>
class T_variance_estimator{
  
public:
  typedef typename Kernel::FT                 FT;

  FT operator()(Iterator c_beg, Iterator c_end){
    CGAL_precondition(c_beg != c_end);
    size_t size=c_end-c_beg;
    T_mean_estimator<Kernel,Iterator> mean_est;
    FT mean=mean_est(c_beg,c_end);
    FT s=0;
    for(Iterator it=c_beg;it!=c_end;it++){
      //cerr<<*it<<" ";
      FT diff=*it-mean;
      s+=diff*diff;
    }
    //cerr<<endl<<"var: "<<s/((FT)size-1)<<endl;
    return s/((FT)size-1);//unbiased estimator of variance
  }
};



#include <boost/tuple/tuple.hpp>

///This function finds the weigthed median and partitions the vector around it
///It takes the beg and end rand iterators pointing to boost tuples
///the index of the sample value in the tuple is given by the template parameter V
///the index of the weight in the tuple is given by the template parameter W
/// algorithm from page 6 c) of http://courses.csail.mit.edu/6.046/spring04/handouts/ps2-sol.pdf
///there is a mistake at line 4, we replaced < by <=
///the special case of two elements needs a special consideration : one must choose the with highest weight 
template <typename _RandomAccessIterator,std::size_t V, std::size_t W >
  inline _RandomAccessIterator  weighted_median_rec(_RandomAccessIterator beg, _RandomAccessIterator end){
  typedef typename _RandomAccessIterator::value_type Tuple;
//  typedef typename _RandomAccessIterator::difference_type _DiffType;

  typedef typename boost::tuples::element<W, Tuple>::type WeightType;

#ifndef NDEBUG 
  /*  cout<<"INPUT"<<endl;
  for(_RandomAccessIterator it=beg;it!=end;it++)
    cout<<"("<<it->template get<V>()<<","<<it->template get<W>()<<")";
    cout<<endl;*/
#endif


  //find plain median and partition: the function nth_element  is O(n) *on average*, not in worst case  
  //when the number of elements is even, we can just take as pivot the element located at n/2=floor((n+1)/2)
  //when the number of elements is odd, we can just take as pivot the element located at (n+1)/2=floor((n+1)/2)
  _RandomAccessIterator pivot_pos=beg + (end - beg +1)/2-1;
  std::nth_element<_RandomAccessIterator>(beg,pivot_pos, end, lessTuple<Tuple,V>) ;

#ifndef NDEBUG 
  /*  cout<<"After nth"<<endl;
  for(_RandomAccessIterator it=beg;it!=end;it++)
    cout<<"("<<it->template get<V>()<<","<<it->template get<W>()<<")";
    cout<<endl;*/
#endif

  //two elements, after sorting it with nth-element, return the heaviest one
  if(end-beg==2){
    if(beg->template get<W>()>=(beg+1)->template get<W>())
      return beg;
    else
      return beg+1;
  }

#ifndef NDEBUG 
  //  cout<<"PIVOT: "<<"("<<pivot_pos->template get<V>()<<","<<pivot_pos->template get<W>()<<")"<<endl;
#endif

  //cumulate weights
  WeightType C=0;
  for(_RandomAccessIterator it=beg;it!=end;it++){
#ifndef NDEBUG 
    //    std::cout<<"w : "<<it->template get<W>()<<" ";
#endif
    C+=it->template get<W>();
  }
  
  CGAL_precondition(C>0);

#ifndef NDEBUG 
  //  std::cout<<"Total weight: "<<C<<endl;
#endif

  WeightType HL=0;
  for(_RandomAccessIterator it=beg;it!=pivot_pos;it++){
#ifndef NDEBUG 
    //    std::cout<<"w : "<<it->template get<W>()<<" ";
#endif
    HL+=it->template get<W>();
  }

#ifndef NDEBUG 
  //  std::cout<<"HL: "<<HL<<endl;
#endif
  
  WeightType HG=0;
  for(_RandomAccessIterator it=pivot_pos +1 ;it!=end ;it++){
#ifndef NDEBUG 
    //    std::cout<<"w : "<<it->template get<W>()<<" ";
#endif
    HG+=it->template get<W>();
  }

#ifndef NDEBUG 
  //  std::cout<<"HG: "<<HG<<endl;
#endif 

  WeightType C_2=C/2.0;

  //there is an error in the original document : we replace < by <=
  if(((HL<=C_2)&&(HG<=C_2)) || (end-beg==2))
    return pivot_pos;
  
  if(HL>C_2){
    pivot_pos->template get<W>()+=HG;
#ifndef NDEBUG 
    //    cout<<"RECURSE"<<endl;
#endif
    assert(pivot_pos+1-beg<end-beg);
    return weighted_median_rec<_RandomAccessIterator,V,W>(beg,pivot_pos+1);
  }else{
    pivot_pos->template get<W>()+=HL;
#ifndef NDEBUG 
    //    cout<<"RECURSE"<<endl;
#endif
    assert(end-pivot_pos<end-beg);
    return weighted_median_rec<_RandomAccessIterator,V,W>(pivot_pos,end);
  }


}

///W_RO is for read-only weights, W is for calculations
template <typename _RandomAccessIterator,std::size_t V, std::size_t W_RO, std::size_t W >
  inline _RandomAccessIterator  weighted_median(_RandomAccessIterator beg, _RandomAccessIterator end){

  //initialize weights
  for(_RandomAccessIterator it=beg;it!=end;it++)
    it->template get<W>()=it->template get<W_RO>();

  return weighted_median_rec<_RandomAccessIterator,V,W>(beg, end);

}


///empirical entropy from counters
template <class Kernel,class Iterator>
class T_emp_entropy{
  
public:
  typedef typename Kernel::FT                 FT;

  FT operator()(Iterator c_beg, Iterator c_end){
    CGAL_precondition(c_beg != c_end);
    
    size_t acc=0;
    FT entropy =0.0;
    for(Iterator it=c_beg;it!=c_end;it++){
      FT c=(FT)(*it);
      if(c>0.0)
	entropy+=-c*log2(c);
      acc+=*it;
    }
    FT c=(FT)acc;
    entropy+=(c)*log2(c);
    entropy/=c;
    return entropy;
    
  }
};

///empirical entropy from distribution
template <class Kernel,class Iterator>
class T_entropy{
  
public:
  typedef typename Kernel::FT                 FT;

  FT operator()(Iterator c_beg, Iterator c_end){
    CGAL_precondition(c_beg != c_end);

    FT entropy =0.0;
    for(Iterator it=c_beg;it!=c_end;it++){
      FT p=(FT)(*it);
      entropy+=-p*log2(p);
     }

     return entropy;
 
  }
};


#define M_PI       3.14159265358979323846
#define M_LNPI log(M_PI)
#define _M_LN2  log(2.0)

template <class VectorType, class FT>
FT KTEstimator(const VectorType &v, int alpha)
{
	FT alpha_2 = (FT)alpha / 2.0;
	FT value = 0;
	FT total = 0;
	int occuring = 0;

	//Sum Log[ Gamma ( n_sa(x) + 1/2) ]
	for(int symbolIter=0; symbolIter<alpha; symbolIter++)
	{
		total += v[symbolIter];
		if (v[symbolIter] > 0)
		{
			occuring++;
			value -= lgamma(v[symbolIter] + 0.5);
                        //value -= lgaml(v[symbolIter] + 0.5);
                        //value -= qlgam(v[symbolIter] + 0.5);
		}
		


	}
	//Add Log[ Gamma(1/2)] for non occuring symbols
	value -= (alpha-occuring) * 0.5 * M_LNPI;

	value -=  lgamma(alpha_2);
//        value -=  lgaml(alpha_2);
//        value -=  qlgam(alpha_2);

	value += lgamma(total + alpha_2) + alpha_2 * M_LNPI;
//        value += lgaml(total + alpha_2) + alpha_2 * M_LNPI;
//        value += qlgam(total + alpha_2) + alpha_2 * M_LNPI;

	return value / _M_LN2;
}


template <class FT, class CountVectorType, class SymType>
  FT seqKTEstimator(const CountVectorType &v, SymType s){
  typename CountVectorType::size_type alpha=v.size();
  FT virt = 0.5; // number of virtual initial observations for each symbol

  typename CountVectorType::value_type total=0;

  for(unsigned int i=0;i<alpha;i++)
    total+=v[i];

  return ((FT)v[s]+virt)/((FT)total + virt*(FT)alpha);
}

template <class FT, class CountVectorType, class SymType>
  FT MLEstimator(const CountVectorType &v, SymType s){
  typename CountVectorType::size_type alpha=v.size();

  typename CountVectorType::value_type total=0;

  for(unsigned int i=0;i<alpha;i++)
    total+=v[i];

  return ((FT)v[s])/((FT)total);
}



// template <class CountVec, class FT>
//   FT MLCodelength(const CountVec &counts){
//   typename CountVec::value_type acc=0;
//   FT uncond_cost =0.0;
//   for(typename CountVec::const_iterator it=counts.begin();it!=counts.end();it++){
//     FT c=(FT)(*it);
//     if(c>0){
//       uncond_cost+=-c*log2(c);
//       acc+=*it;
//     } 
//   }
//   FT c=(FT)acc;
//   uncond_cost+=(c)*log2(c);
//   return uncond_cost;
//   
// }


template <class CountVec, class FT, class WP>
FT uncondCodelength(const CountVec &counts,const std::vector<WP> & P0Dist){

  FT uncond_cost =0.0;

  typename CountVec::size_type pop=0;
  for(typename CountVec::const_iterator it=counts.begin();it!=counts.end();it++){
    FT npop=(FT)(*it);
    if(npop>0){
      uncond_cost+=-npop*P0Dist[pop].getLog2();
    } 
    pop++;
  }

  return uncond_cost;
  
}

// template <class CountVec, class FT, class WP>
// FT uncondProb(const CountVec &counts,const std::vector<WP> & P0Dist){
// 
//   return lwp_exp2(-uncondCodelength<CountVec, FT, WP>(counts,P0Dist));
//   
// }



#endif

