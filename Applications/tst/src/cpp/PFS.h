#ifndef _PFS_H_
#define _PFS_H_

#include <vector>
#include <numeric>
#include <iostream>
#include <cstdlib>
#include <boost/concept_check.hpp>
#include <boost/serialization/nvp.hpp>

//see : http://stackoverflow.com/questions/12760828/how-to-use-boost-auto-cpu-timer-and-progress-display-at-the-same-time
#define timer   timer_class
#include <boost/progress.hpp>
#undef timer

///class for manipulating log weights and log probs transparently
/* template <class NT> class WT{ */
/*   NT log_val; */
/*   bool is_zero; */
/*  public: */
/* }; */


//typedef double WP;


/// core
/// Manages a bunch of weights.
///
/// Warning: problems may arise if any of the weights becomes so small that
/// it cannot be properly represented by a machine precision floating point
/// number, which is not necessarily an unrealistic scenario.
/// The solution is to store all the weights to logarithmic precision:
/// Given two numbers x=log(a) and y=log(b) with a>b, we can calculate
/// log(a+b) = log(a*(1+b/a)) = x + log(1+exp(y-x))), which is numerically safe.
/// If the weights are stored this way, there is no longer any need for
/// normalisation.
/// For simplicity, this code does not deal with such issues.
///
template <class WP>
class Core{
 public:
  typedef std::vector<WP> Vect;
  typedef typename Vect::size_type size_type;
  typedef typename Vect::iterator VectIter;
  typedef Core Self;
 protected:
  Vect weights;

 public:

  /// construct a core with initial capacity for weights
 Core(size_type n_weights): weights(n_weights){}

 Core(){}

 void init(size_type n_weights){
    weights.resize(n_weights);
  }

 
  /// construct a core with initial weights
  template <class Iterator>
    Core(Iterator weights_beg, Iterator weights_end): weights(std::distance(weights_beg, weights_end)){
    size_type i=0;
    for(Iterator it=weights_beg;it!=weights_end;it++,i++)
      weights[i]=*it;
  }

  // Ensures to invoke actual object destructor
  virtual ~Core() { }


  virtual Self * clone(){
    return new Self(*this);
  }

  /// Updates the weights for all prediction strategies based on the
  /// probabilities they assigned to the observed outcome.
  virtual void update(std::vector<WP> & probs){
    typedef typename std::vector<WP>::iterator Iterator;
    Iterator probs_beg=probs.begin();
    Iterator probs_end=probs.end();

    size_type probs_size=std::distance(probs_beg, probs_end);
    //extend weight vector if necessary
    if(probs_size>weights.size())
      weights.resize(probs_size,0.0);
    
    // update weights 
    Iterator itp=probs_beg;
    WP sum=0.0;
    for(VectIter itw=weights.begin();itw!=weights.end();itw++,itp++){
      *itw *= *itp;
      sum += *itw;
    }
    //and renormalize
    // this step is not necessary if weights are represented as log weights
    for(VectIter itw=weights.begin();itw!=weights.end();itw++){
      *itw /= sum;
    }

  }

  void print(){ 
    for(VectIter itw=weights.begin();itw!=weights.end();itw++){
      std::cout<<*itw<<" ";
    }
    std::cout<<std::endl;
  }


  size_type size(){
    return weights.size();
  }

  WP operator[](size_type i){
    return weights[i];
  }

    
  
};

/// switch_core
/// Implements the redistribution of weights under sequential updates in the
/// switch distribution.
template <class WP>
class SwitchCore: public Core<WP>{
public:
  typedef typename Core<WP>::size_type size_type;
  typedef typename Core<WP>::Vect Vect;
  typedef typename  Core<WP>::VectIter VectIter;
  typedef SwitchCore Self;
  typedef Core<WP> Parent;

protected:
  size_type N; //number of processed outcomes
  size_type Kst; //number of strategies that no longer switch
  
  //specification of the prior
  
  //mu() returns the conditional probability mu(M=m | M >= m), which
  // has to be constant because m is unknown by the algorithm.
  //dummy n : but function can be redefined by subclasses
  virtual WP mu(size_type n){ 
    return WP(0.5);
  }
  
  //lambda(l, lmax, n) returns the probability lambda_n(L=l), domain 1,...,lmax
  WP lambda(size_type l, size_type lmax, size_type n){
    return WP(1.0)/WP(lmax);
  }  

  //kappa(k, kmax, n) returns the probability kappa_n(K=k), domain 1,...,kmax
  WP kappa(size_type k, size_type kmax, size_type n){
    return WP(1.0)/WP(kmax);
  }  

  //tau(n) returns the conditional probability tau(T=n | T>=n)
  virtual WP tau(size_type n){
    return WP(1.0)/WP(n+1);
  }

  VectIter w_st_beg(){
    return this->weights.begin();
  }

  VectIter w_st_end(){
    return this->weights.begin()+Kst;
  }

  VectIter w_sw_beg(){
    return this->weights.begin()+Kst;
  }

  VectIter w_sw_end(){
    return this->weights.end();
  }
  
 public:
  /// switch_core(K_stable, K_switching)
  /// Constructs a switch core 
  SwitchCore(){
    Kst=0;
    N=0;
  }

   
   //init needs to be outside constructor otherwise virtual calls do not work
  virtual void init(size_type K_switching, size_type K_stable){
    Parent::init(K_switching+K_stable);
    N=0; 
    Kst = K_stable;
    WP p_stabilize = mu(N);
    VectIter st_it=w_st_beg();
    for(size_type l=1;l<=K_stable;l++,st_it++)
      *st_it = p_stabilize * lambda(l, K_stable, 0);
    
    VectIter sw_it=w_sw_beg();
    for(size_type k=1;k<=K_switching;k++,sw_it++)
      *sw_it = (WP(1)-p_stabilize) * kappa(k, K_switching, 0);
    
    
  }
  
  
  

  Self * clone(){
    return new Self(*this);
  }


  size_type getKst(){
    return Kst;
  }

  size_type stableOffset(){
    return 0;
  }

  size_type switchingOffset(){
    return Kst;
  }

  
  /// Updates the weights for all prediction strategies based on the
  /// probabilities they assigned to the observed outcome.
  virtual void update(Vect & probs){
    //typedef std::vector<WP>::iterator Iterator;
    //Iterator probs_beg=probs.begin();
    //Iterator probs_end=probs.end();

    //std::cerr<<"switch_weights update"<<std::endl;
    Core<WP>::update(probs);
    
    //redistribute weight
    N++;
    WP p_switch = tau(N);
    WP p_stabilize = mu(N);
    size_type kst = Kst;
    size_type ksw = w_sw_end()-w_sw_beg();

    // recalculate weights for switching PFSs
    WP sum=0.0;
    WP pool =  p_switch *  std::accumulate(w_sw_beg(),w_sw_end(),sum);
    VectIter sw_it=w_sw_beg();
    for(size_type k=1;k<=ksw;k++,sw_it++)
      *sw_it = (WP(1)-p_switch) * *sw_it + pool * (WP(1)-p_stabilize) * kappa(k,ksw,N); 

    // recalculate weights for stable PFSs
    VectIter st_it=w_st_beg();
    for(size_type l=1;l<=kst;l++,st_it++)
      *st_it = *st_it + pool * p_stabilize * lambda(l,kst,N); 
    
	

  }


};

/// switch distribution.
template <class WP>
class StdCore: public SwitchCore<WP>{
public:
  typedef SwitchCore<WP> Parent;
  typedef typename Parent::size_type size_type;
  
  StdCore():Parent(){}
  
//   stdCore(size_type K_switching, size_type K_stable):Parent(K_switching,K_stable){
//     std::cout<<"BUILDING a stdCore"<<std::endl;
//   }


  //mu() returns the conditional probability mu(M=m | M >= m)
  //mu(1) means final switch occurs after observing symbol 1
  //mu(0) means final switch occurs before starting
  WP mu(size_type n){ 
    //std::cout<<"overriden mu"<<std::endl;
    return WP(1.0)/WP(n+2);
  }
  
  //tau(n) returns the conditional probability tau(T=n | T>=n)
  WP tau(size_type n){
    //std::cout<<"overriden tau"<<std::endl;
    return WP(1.0);
  }

  

};


/// switch distribution.
template <class WP>
class UnifCore: public SwitchCore<WP>{
public:
  typedef SwitchCore<WP> Parent;
  typedef typename Parent::size_type size_type;
  
protected:
  size_type horizon;
public:
  
  
  UnifCore(size_type h):Parent(),horizon(h){}
  
//   stdCore(size_type K_switching, size_type K_stable):Parent(K_switching,K_stable){
//     std::cout<<"BUILDING a stdCore"<<std::endl;
//   }


  //mu() returns the conditional probability mu(M=m | M >= m)
  //mu(1) means final switch occurs after observing symbol 1
  //mu(0) means final switch occurs before starting
  WP mu(size_type n){ 
    //std::cout<<"overriden mu"<<std::endl;
    if(n==horizon)
      return WP(1.0);//this value shouldn't be used
    else
      return WP(1.0)/WP(horizon-n);
  }
  
  //tau(n) returns the conditional probability tau(T=n | T>=n)
  WP tau(size_type n){
    //std::cout<<"overriden tau"<<std::endl;
    return WP(1.0);
  }

  

};


/// PFS
/// An abstract class modelling a prequential forecasting system.
template <class Sym_type, class Ctxt, class WP,  class Sym_iterator, class Ctxt_iterator>
class PFS{
protected:
    typedef typename Core<WP>::size_type size_type;

    Sym_type alphaCard; //alphabet cardinality=last valid symbol+1 

 public:

   struct PFSResult{
      PFS* pfs;
      double cum_gain;
      double pvalue;
      WP total_prob;
      double alpha;
      size_type stoppingTime;
   };

   
   typedef typename WP::FT_Type FT;
   
   //default constructor is needed for boost serialization. BOOST_CLASS_EXPORT uses it
   PFS(){}
   
   PFS(Sym_type _alphaCard):alphaCard(_alphaCard){}
   
   ///predict(x)
  /// Returns the probability of observing x
  virtual WP predict (const Sym_type & x, const Ctxt & c)=0;  

  /// process(x)
  /// Updates the inner state of the PFS with the given observation
  virtual void process (const Sym_type & x, const Ctxt & c)=0;  

  //gives description and parameters of the PFS
  virtual std::string toString() = 0;

  //gives short description of the PFS
  virtual std::string toSString() = 0;

  
  // Ensures to invoke actual object destructor
  virtual ~PFS() { }

  //virtual "copy constructor"        
  /// clone()
  // Returns a clone of this PFS, which is used to implement
  /// "freezing" strategies for the slow and fast switch distributions.
  virtual PFS *clone() = 0;

  //this is used in knn_pfs to reset k(n) when using cache
  virtual void reset_n() = 0;
  
  WP predict_and_process(const Sym_type & x, const Ctxt & c){
    WP p = this->predict(x,c);
    this->process(x,c);
    return p;
  }

  
  virtual WP predict_and_process(Sym_iterator sym_begin, Sym_iterator sym_end, Ctxt_iterator ctxt_begin, Ctxt_iterator ctxt_end, 
                                 size_type & stoppingTime, double alpha=0.05, PFS * pfsRef=NULL, bool verbose=true){
    if(sym_end-sym_begin!=ctxt_end-ctxt_begin){
      std::cerr<<"PFS::predict_and_process : Lists of different size."<<std::endl;
      exit(1);
    }
    WP total_prob(1);
    
    boost::progress_display* show_progress=NULL;
    if(verbose)
      show_progress= new boost::progress_display(sym_end - sym_begin); 
    
    WP refTotal(1);
    Sym_iterator sym_it=sym_begin;
    Ctxt_iterator ctxt_it=ctxt_begin;
    stoppingTime = sym_end-sym_begin-1;
    for(;sym_it!=sym_end;sym_it++,ctxt_it++){
      total_prob *= predict_and_process(*sym_it,*ctxt_it);
      
      if(pfsRef!=NULL)
        refTotal *= pfsRef->predict_and_process(*sym_it,*ctxt_it);

      if(alpha>0)
        if(refTotal/total_prob<=alpha){
          stoppingTime = sym_it-sym_begin;
          std::cout<<"breaking at "<<stoppingTime<<std::endl;
          break;
        }
      //std::cout<< total_prob << std::endl;
      //std::cout.flush();
      if(show_progress!=NULL)
        ++(*show_progress);
    }
   if(show_progress!=NULL)
    delete(show_progress);
   
   return total_prob;
  }

  
  WP predict_and_process_skip(unsigned long skip, Sym_iterator sym_begin, Sym_iterator sym_end, Ctxt_iterator ctxt_begin, Ctxt_iterator ctxt_end, bool verbose=true){
    if(sym_end-sym_begin!=ctxt_end-ctxt_begin){
      std::cerr<<"PFS::predict_and_process : Lists of different size."<<std::endl;
      exit(1);
    }
    WP total_prob(1);
    
    boost::progress_display* show_progress=NULL;
    if(verbose)
      show_progress= new boost::progress_display(sym_end - sym_begin); 

    
    Sym_iterator sym_it=sym_begin;
    Ctxt_iterator ctxt_it=ctxt_begin;
    unsigned long processed=0;
    for(;sym_it!=sym_end;sym_it++,ctxt_it++){
      WP prob = predict_and_process(*sym_it,*ctxt_it);
      if(processed>=skip)
        total_prob *= prob;
      processed++;
      //std::cout<< total_prob << std::endl;
      //std::cout.flush();
      if(show_progress!=NULL)
        ++(*show_progress);
    }
    if(show_progress!=NULL)
      delete(show_progress);
    
    return total_prob;
  }

  
  template < class T_unsigned>
  WP process_then_predict_and_process(T_unsigned startAt, Sym_iterator sym_begin, Sym_iterator sym_end, Ctxt_iterator ctxt_begin, Ctxt_iterator ctxt_end, PFS & ref_pfs){
    if(sym_end-sym_begin!=ctxt_end-ctxt_begin){
      std::cerr<<"PFS::predict_and_process : Lists of different size."<<std::endl;
      exit(1);
    }
    WP total_prob(1);
    
    boost::progress_display show_progress(sym_end - sym_begin); 
    
    Sym_iterator sym_it=sym_begin;
    Ctxt_iterator ctxt_it=ctxt_begin;
    T_unsigned i=0;
    for(;sym_it!=sym_end;sym_it++,ctxt_it++){
      if(i<startAt){
        predict_and_process(*sym_it,*ctxt_it);
        total_prob *= ref_pfs.predict(*sym_it,*ctxt_it); 
        i++;
      }else
        total_prob *= predict_and_process(*sym_it,*ctxt_it);
         
        
      //std::cout<< total_prob << std::endl;
      //std::cout.flush();
      ++show_progress;
    }
    return total_prob;
  }

  
  

  void processAll(Sym_iterator sym_begin, Sym_iterator sym_end, Ctxt_iterator ctxt_begin, Ctxt_iterator ctxt_end){
    if(sym_end-sym_begin!=ctxt_end-ctxt_begin){
      std::cerr<<"PFS::process : Lists of different size."<<std::endl;
      exit(1);
    }
    
    boost::progress_display show_progress(sym_end - sym_begin); 
    
    Sym_iterator sym_it=sym_begin;
    Ctxt_iterator ctxt_it=ctxt_begin;
    for(;sym_it!=sym_end;sym_it++,ctxt_it++){
      process(*sym_it,*ctxt_it);
      //std::cout<< total_prob << std::endl;
      //std::cout.flush();
      ++show_progress;
    }
  }
  
    ///returns normalized sum of expected gains
    template < class Out_gain_iterator, class Out_pcond_iterator>
    FT compute_expectedGain(PFS & ref_pfs,Ctxt_iterator ctxt_begin, Ctxt_iterator ctxt_end,
                            Out_gain_iterator out_beg,Out_gain_iterator out_end, 
                            Out_pcond_iterator pcond_out_beg,Out_pcond_iterator pcond_out_end,bool display_progress=false ) {
        
        bool output=!(out_beg==out_end);
        bool output_pcond=!(pcond_out_beg==pcond_out_end);

        boost::progress_display * show_progress;
        if(display_progress)
          show_progress = new boost::progress_display(ctxt_end - ctxt_begin); 
        
        FT expec_expec_gain = 0; 
        
        Out_gain_iterator out_it = out_beg;
        Out_pcond_iterator pcond_out_it = pcond_out_beg;
        for(Ctxt_iterator ctxt_it=ctxt_begin;ctxt_it!=ctxt_end;ctxt_it++){

            FT expec_gain=0;
            //conditional prob of symbol 0
            WP pcond0;

            //compute prob for each symbol in each context given by given point clouds
            for(Sym_type sym=0; sym<alphaCard; sym++) {

                WP this_sym_prob = predict(sym,*ctxt_it);
                if(sym==0)
                   pcond0 = this_sym_prob;
                
                WP ref_sym_prob = ref_pfs.predict(sym,*ctxt_it);

                //contribution to expected gain
                if(!this_sym_prob.isZero()) // 0 log 0 = 0 (wont happen with KT )
                  expec_gain+=  this_sym_prob.getWeightProb() * log2(this_sym_prob/ref_sym_prob) ;

            }
            if(output){
              *out_it=expec_gain;//just the expected gain=KL divergence
              out_it++;
            }
            if(output_pcond){
              *pcond_out_it=pcond0.getWeightProb();
              pcond_out_it++;
            }
            expec_expec_gain += expec_gain;
            if(display_progress)
              ++*show_progress;
        }

        if(display_progress)
          delete show_progress;
        return expec_expec_gain/FT(ctxt_end - ctxt_begin);
    }

  static double no_hypercompression_pvalue(Point_cloud::WP p0_prob,Point_cloud::WP cond_prob ){
    return std::min((p0_prob/cond_prob).getWeightProb(),1.0);
  }

    
  template < class PFSRes_iterator, class PFS_iterator>
  static void predict_all_and_process_base(PFSRes_iterator all_begin, PFSRes_iterator all_end,
                                    PFS_iterator base_begin, PFS_iterator base_end,
                                    Sym_iterator sym_begin, Sym_iterator sym_end, 
                                    Ctxt_iterator ctxt_begin, Ctxt_iterator ctxt_end){
    if(sym_end-sym_begin!=ctxt_end-ctxt_begin){
      std::cerr<<"PFS::predict_all_and_process_base : Lists of different size."<<std::endl;
      exit(1);
    }

    //init
    for(PFSRes_iterator pfsres_it=all_begin;pfsres_it!=all_end;pfsres_it++)
        pfsres_it->total_prob = 1;


    boost::progress_display show_progress(sym_end - sym_begin); 
    
    Sym_iterator sym_it=sym_begin;
    Ctxt_iterator ctxt_it=ctxt_begin;
    for(;sym_it!=sym_end;sym_it++,ctxt_it++){
      
      for(PFSRes_iterator pfsres_it=all_begin;pfsres_it!=all_end;pfsres_it++)
        pfsres_it->total_prob *= pfsres_it->pfs->predict(*sym_it,*ctxt_it);

      //process only for base pfs
      
      ///////////// i  put all just for testing!!!
      
      for(PFSRes_iterator pfsres_it=all_begin;pfsres_it!=all_end;pfsres_it++)
        pfsres_it->pfs->process(*sym_it,*ctxt_it);

      
      ++show_progress;
    }
    //the first pfs is the one taken as reference
    for(PFSRes_iterator pfsres_it=all_begin;pfsres_it!=all_end;pfsres_it++){
      pfsres_it->cum_gain =  log2(pfsres_it->total_prob)-log2(all_begin->total_prob);
      pfsres_it->pvalue = no_hypercompression_pvalue(all_begin->total_prob,pfsres_it->total_prob);
    }

  }

    
    
    
  template<class Archive>
  void serialize(Archive & ar, const unsigned int version)
  { }

  
};



/// PFS_mixture
/// Interface for mixtures of PFSs, itself a PFS. It manages the set of
/// prediction strategies that are mixed over.
template <class Sym_type, class Ctxt, class WP,class Sym_iterator, class Ctxt_iterator>
  class PFS_mixture : public PFS<Sym_type, Ctxt, WP,Sym_iterator, Ctxt_iterator>{
    ///the core maintains all the weights
    /// i want it private in order to check integrity with number of PFSs
  Core<WP> * core_ptr;

  
 protected:
  typedef PFS<Sym_type, Ctxt, WP,Sym_iterator, Ctxt_iterator> Parent;
  typedef PFS_mixture<Sym_type, Ctxt, WP,Sym_iterator, Ctxt_iterator> Self;

  typedef std::vector<Parent*> Vect;
  typedef typename Vect::size_type size_type;
  typedef typename Vect::iterator VectIter;
  typedef typename Vect::const_iterator VectConstIter;
  
  //says whether experts were cloned or not
  bool cloned_experts;
  
  ///the set of PFSs to mix over
  Vect PFSs; 
  ///the number of PFSs that have not been frozen
  size_type Nactive;

  void setCore(Core<WP> * _core_ptr){
    if(core_ptr)
      delete core_ptr;
    core_ptr=_core_ptr;
    if(core_ptr->size()!=PFSs.size()){
      std::cerr<<"core inconsistency"<<std::endl;
      exit(1);
    }
  }
  
  typename Core<WP>::size_type get_weights_size(){
    return core_ptr->size();
  }
  
  WP get_weight(typename Core<WP>::size_type i){
    return (*core_ptr)[i];
  }

  Core<WP>& getCore(){
    return *core_ptr;
  }

  Core<WP>* getCorePtr(){
    return core_ptr;
  }

  
  void delete_core_ptr(){
    delete core_ptr;
    core_ptr=NULL;
  }

 public:

  //nothing to do here
  void reset_n(){}
  
  PFS_mixture(){}
  
  PFS_mixture(Sym_type alphaCard):Parent(alphaCard){
    core_ptr=NULL;
  }

  // PFS_mixture(PFSs, core)
  // Constructs a PFS_mixture with the specified PFSs and core
  template <class Iterator>
    PFS_mixture(Iterator PFS_ptr_beg, Iterator PFS_ptr_end,  size_type nact,Sym_type alphaCard, bool clone_experts):Parent(alphaCard){
    cloned_experts=clone_experts;
    for(Iterator it=PFS_ptr_beg;it!=PFS_ptr_end;it++)
      if(cloned_experts)
        PFSs.push_back((*it)->clone());
      else
        PFSs.push_back(*it);
      
    core_ptr=NULL;
    Nactive=nact;
  }


 PFS_mixture(const PFS_mixture & other):Parent(other){
    cloned_experts=true;
    this->core_ptr = other.core_ptr->clone();
    this->Nactive = other.Nactive;
    for(VectConstIter it=other.PFSs.begin();it!=other.PFSs.end();it++)
      this->PFSs.push_back((*it)->clone());
  }
  

  PFS_mixture& operator=( const PFS_mixture& rhs ) {
    cloned_experts=true;
    if(this->core_ptr)
      delete this->core_ptr;
    this->core_ptr= rhs.core_ptr->clone();
    this->Nactive = rhs.Nactive;
    for(VectConstIter it=this->PFSs.begin();it!=this->PFSs.end();it++){
      if(*it!=NULL)//it shouldn' t be null, but... just in case
	delete *it;
    }
    this->PFSs.clear();
    for(VectConstIter it=rhs.PFSs.begin();it!=rhs.PFSs.end();it++)
      this->PFSs.push_back((*it)->clone());
    return *this;
  }

  // Ensures to invoke actual object destructor
  virtual ~PFS_mixture() {
    if(core_ptr)
      delete core_ptr;
    if(cloned_experts)//experts must be deleted by this class only if they were created by this class via clone()
      for(VectIter it=PFSs.begin();it!=PFSs.end();it++)
        if(*it)
          delete *it;
  }


  // clone() [required by PFS]
  // this class is virtual so it can' t be cloned
  //PFS<Sym_type, Ctxt> * clone(){
  //  return new PFS_mixture(*this);
  //}

  // predict(x) [required by PFS]
  WP predict(const Sym_type & x, const Ctxt & c){
    if(core_ptr->size()!=PFSs.size()){
      std::cerr<<"core-PFSs size mismatch "<<core_ptr->size()<<" "<<PFSs.size()<<std::endl;
      exit(1);
    }
    
    WP p=0.0;

    for(size_type i=0;i!=PFSs.size();i++){
      WP prediction= PFSs[i]->predict(x,c);
      WP weight = (*core_ptr)[i];
      //std::cerr<<prediction<<" * "<< weight<<std::endl;
      p+= prediction * weight; 
    }
    return p;
  }      

  // process(x) [required by PFS]
  void process(const Sym_type & x, const Ctxt & c){
    std::vector<WP> probs(PFSs.size());
    for(size_type i=0;i!=PFSs.size();i++){
      probs[i]= PFSs[i]->predict(x,c); 
    }    

    core_ptr->update(probs);

    for(size_type i=0;i<Nactive;i++)
      PFSs[i]->process(x,c);

  }

  // model_weights()
  // Implementing classes should be able to return model weights
  // appropriate for consistent model selection.
  virtual void model_weights(std::vector<WP> & out)=0;

    template<class Archive>
  void serialize(Archive & ar, const unsigned int version){
    ar & BOOST_SERIALIZATION_BASE_OBJECT_NVP(Parent);
  }
  
};  
  


/// BMA
/// Implementation of Bayesian Model Averaging
template <class Sym_type, class Ctxt, class WP,class Sym_iterator, class Ctxt_iterator>
  class BMA : public PFS_mixture<Sym_type, Ctxt, WP,Sym_iterator, Ctxt_iterator>{

 public:
   typedef BMA<Sym_type, Ctxt, WP,Sym_iterator, Ctxt_iterator> Self;
  typedef PFS_mixture<Sym_type,Ctxt, WP,Sym_iterator, Ctxt_iterator> Parent;
  typedef typename Parent::size_type size_type;
  
  BMA(){}
  
  /// BMA(PFSs)
  /// Constructs a BMA PFS over the given set of PFSs.
  template <class Iterator>
    BMA(Iterator PFS_ptr_beg, Iterator PFS_ptr_end, Sym_type alphaCard,bool clone_experts=true): Parent(PFS_ptr_beg,PFS_ptr_end,std::distance(PFS_ptr_beg,PFS_ptr_end),alphaCard,clone_experts){
    
    std::vector<WP> prior;
    prior.reserve(this->Nactive);
    for(size_type l=1;l<=this->Nactive;l++)
      prior.push_back(lambda(l,this->Nactive,0));
    
    this->setCore(new Core<WP>(prior.begin(),prior.end()));
  }
       
  Self * clone(){
    return new Self(*this);
  }

 
	
    //~BMA(){ 
    //we created the core (because PFS_mixture doesn't know which core to use
    //then we need to delete it
    //this->delete_core_ptr();
    //}


  /// model_weights(x) [required by PFS_mixture]
  /// Returns posterior weights of the original PFSs.
  void  model_weights(std::vector<WP> & out){
    if(out.size()!=0){
      std::cerr<<"Bad size for out "<<out.size();
      exit(1);
    }
        
    for(size_type l=0;l<this->get_weights_size();l++)
      out.push_back(this->get_weight(l));
  }
        

  /// specification of the prior
  /// lambda(l, lmax, n) returns the probability lambda_n(L=l), domain 1,...,lmax
  //lambda(l, lmax, n) returns the probability lambda_n(L=l), domain 1,...,lmax
  WP lambda(size_type l, size_type lmax, size_type n){
    return WP(1.0)/WP(lmax);
  }  

  
  std::string toString(){
    std::stringstream ss;
    ss<<"BMA PFS" ;
    return ss.str(); 
  }

    std::string toSString(){
      return "BMA";
    }
  
  template<class Archive>
void serialize(Archive & ar, const unsigned int version)
{
    //boost::serialization::void_cast_register<Self, Parent>();
    ar & BOOST_SERIALIZATION_BASE_OBJECT_NVP(Parent);
    std::string aux(toString());
    ar & boost::serialization::make_nvp("BMA_PFS",aux);
}

    
};

/// switch_default
/// The default switch distribution.
/// Perhaps the most intuitive implementation of switching, and although we
/// cannot prove optimal risk convergence for this version, it works fine in practice.
/// The switching experts and the stable experts are the same set.
template <class Sym_type, class Ctxt, class WP,class Sym_iterator, class Ctxt_iterator>
  class SwitchDefault : public PFS_mixture<Sym_type, Ctxt, WP,Sym_iterator, Ctxt_iterator>{
    
    //pointer the core as switchCore (parent class has a pointer to Core)
    //SwitchCore * sw_core;

 public:
    typedef SwitchDefault<Sym_type, Ctxt, WP,Sym_iterator, Ctxt_iterator> Self;

    typedef PFS_mixture<Sym_type, Ctxt, WP,Sym_iterator, Ctxt_iterator> Parent;
    typedef typename Parent::size_type size_type;

    SwitchDefault(){}

    /// switch_default(PFSs)
    /// Constructs a switch_default PFS over the given set of PFSs.
    template <class Iterator>
      SwitchDefault(Iterator PFS_ptr_beg, Iterator PFS_ptr_end, Sym_type alphaCard):Parent(alphaCard){

      size_type Kst=std::distance(PFS_ptr_beg,PFS_ptr_end);
    
      //let' s insert them twice
      for(Iterator it=PFS_ptr_beg;it!=PFS_ptr_end;it++)
	this->PFSs.push_back((*it)->clone());
      for(Iterator it=PFS_ptr_beg;it!=PFS_ptr_end;it++)
	this->PFSs.push_back((*it)->clone());
    
    
      SwitchCore<WP> *sw_core=new SwitchCore<WP>(Kst,Kst);
      this->setCore(sw_core);
      this->Nactive=2*Kst;
      
    }

    template <class Iterator, class SWCore> //templates in constructor must be deduced from parameters , hence dummy is used
      SwitchDefault(Iterator PFS_nonfinal_ptr_beg, Iterator PFS_nonfinal_ptr_end,
                    Iterator PFS_final_ptr_beg, Iterator PFS_final_ptr_end,
                    Sym_type alphaCard, SWCore *sw_core):Parent(alphaCard){

      size_type Kst=std::distance(PFS_final_ptr_beg,PFS_final_ptr_end); //stable 
      size_type Ksw=std::distance(PFS_nonfinal_ptr_beg,PFS_nonfinal_ptr_end);
      //SWCore *sw_core=new SWCore();
      sw_core->init(Ksw,Kst);

      
      this->PFSs.resize(Kst+Ksw);
      //let' s insert them at right place 
      size_t at=sw_core->stableOffset();
      for(Iterator it=PFS_final_ptr_beg;it!=PFS_final_ptr_end;it++,at++)
        this->PFSs[at]=(*it)->clone();
      
      at=sw_core->switchingOffset();
      for(Iterator it=PFS_nonfinal_ptr_beg;it!=PFS_nonfinal_ptr_end;it++,at++)
        this->PFSs[at]=(*it)->clone();
    
      this->setCore(sw_core);
      this->Nactive=Ksw+Kst;
      
    }

    

    Self * clone(){
      return new Self(*this);
    }

    
    //SwitchDefault(const SwitchDefault & other):PFS_mixture<Sym_type, Ctxt>(other){
    //sw_core=core_ptr
    //}



    /// model_weights(x) [required by PFS_mixture]
    /// Returns weights of the original PFSs for model selection.
    /// In contrast to switch_fast and switch_slow, here we include the
    /// weights of the set of switching experts.
    void  model_weights(std::vector<WP> & out){
      if(out.size()!=0){
	std::cerr<<"Bad size for out "<<out.size();
	exit(1);
      }
      
      SwitchCore<WP> & sw_core= dynamic_cast<SwitchCore<WP>&>(this->getCore());
      size_type kst=sw_core.getKst();
      
      for(size_type l=0;l<kst;l++)
	out.push_back(this->get_weight(l) + this->get_weight(l+kst) );
    }
        
  std::string toString(){
    std::stringstream ss;
    ss<<"SwitchDefault PFS" ;
    return ss.str(); 
  }
  
  std::string toSString(){
    return "SwitchDefault";
  }

template<class Archive>
void serialize(Archive & ar, const unsigned int version)
{
    //boost::serialization::void_cast_register<Self, Parent>();
    ar & BOOST_SERIALIZATION_BASE_OBJECT_NVP(Parent);
    std::string aux(toString());
    ar & boost::serialization::make_nvp("SwitchDefault_PFS",aux);
}



};


/// switch_slow
/// Implementation of the slow switch distribution
/// BE CAREFUL: the idea of freezing experts is to stop gathering statistics 
/// and to FREEZE THE CONTEXT: YES for markov, NOT for regression, think of regression example see p.382
/// not sure about this ...
template <class Sym_type, class Ctxt, class WP, class Sym_iterator, class Ctxt_iterator>
  class SwitchSlow : public PFS_mixture<Sym_type, Ctxt, WP,Sym_iterator, Ctxt_iterator>{
    
    //pointer the core as switchCore (parent class has a pointer to Core)
    //SwitchCore * sw_core;

 public:

    typedef SwitchSlow Self;
    typedef PFS_mixture<Sym_type, Ctxt, WP,Sym_iterator, Ctxt_iterator> Parent;
    typedef typename Parent::size_type size_type;

    SwitchSlow(){}
    
  /// switch_slow(PFSs)
  /// Constructs a switch_slow over the given set of PFSs.
  /// The switching set grows linearly in the sample size.
  template <class Iterator>
  SwitchSlow(Iterator PFS_ptr_beg, Iterator PFS_ptr_end, Sym_type alphaCard):Parent(alphaCard){
    std::cerr<<"creating switchslow"<<std::endl;
    size_type Kst=std::distance(PFS_ptr_beg,PFS_ptr_end);
    
    //let' s insert them twice
    for(Iterator it=PFS_ptr_beg;it!=PFS_ptr_end;it++)
      this->PFSs.push_back((*it)->clone());
    for(Iterator it=PFS_ptr_beg;it!=PFS_ptr_end;it++)
      this->PFSs.push_back((*it)->clone());
    
    
    SwitchCore<WP> * sw_core=new SwitchCore<WP>(Kst,Kst);
    this->setCore(sw_core);
    this->Nactive=2*Kst;


  }
        
    Self * clone(){
      return new Self(*this);
    }



  /// process(x)
  /// Adds frozen clones of the current unfrozen PFSs to the set of
  /// switching experts.
  void process(const Sym_type & x, const Ctxt & c){

    //std::cout<<"weights: ";
    //sw_core->print();

    
    SwitchCore<WP> & sw_core= dynamic_cast<SwitchCore<WP>&>(this->getCore());
    size_type kst=sw_core.getKst();


    //unfrozen= stable => they are the first Kst experts
    for(size_type i=0;i<kst;i++)
      this->PFSs.push_back(this->PFSs[i]->clone());

    //parent's process
    PFS_mixture<Sym_type, Ctxt, WP,Sym_iterator, Ctxt_iterator>::process(x,c);

  }



  /// model_weights(x) [required by PFS_mixture]
  /// Conditions the weights on only the set of stable PFSs. This
  /// is the model selection criterion defined in the paper.
  void  model_weights(std::vector<WP> & out){
    if(out.size()!=0){
      std::cerr<<"Bad size for out "<<out.size();
      exit(1);
    }

    SwitchCore<WP> *sw_core= dynamic_cast<SwitchCore<WP>*>(this->getCorePtr());
    size_type kst=sw_core->getKst();
        
    WP sum=0.0;
    for(size_type l=0;l<kst;l++)
      sum+=this->get_weight(l);

    for(size_type l=0;l<kst;l++)
      out.push_back(this->get_weight(l)/sum);
  }
        

};



template< class Sym > 
class UnsignedAlphabetValidity{
 public:
  bool operator()(const Sym & x, unsigned alpha ){
    if ((x>=0)&&(x<alpha))
      return true;
    else{
      return false;
    }
  }

};




/// Constant prequential forecasting system.
template <class Sym_type, class Point_d, class WP, class P0Dist_T,class Sym_iterator, class Ctxt_iterator>
class Constant_PFS: public PFS<Sym_type, Point_d, WP, Sym_iterator, Ctxt_iterator>{
  P0Dist_T P0Dist;
  typedef Constant_PFS<Sym_type,Point_d,WP,P0Dist_T,Sym_iterator, Ctxt_iterator> Self;
  typedef PFS<Sym_type,Point_d, WP,Sym_iterator, Ctxt_iterator> Parent;
public:
  void reset_n(){}
  
  Constant_PFS(){}
  Constant_PFS(const P0Dist_T & p0dist,Sym_type alphaCard):Parent(alphaCard),P0Dist(p0dist){}
  
    bool isValid(const Sym_type & x){
    return (x<P0Dist.size()) && (x>=0);
  }
  
  WP predict (const Sym_type & x, const Point_d & c){
    assert(isValid(x));
    
    return P0Dist[x];
    
  }

  void process (const Sym_type & x, const Point_d & c){
    NULL;
  }

  
  std::string toString(){
    std::stringstream ss;
    ss<<"Constant PFS - theta0="<< P0Dist[0];
    return ss.str(); 
  }

  
    std::string toSString(){
      return "Constant";
    }
  
  Self * clone(){
    return new Self(*this); 
  }

template<class Archive>
void serialize(Archive & ar, const unsigned int version)
{
    //boost::serialization::void_cast_register<Self, Parent>();
    ar & BOOST_SERIALIZATION_BASE_OBJECT_NVP(Parent);
    std::string aux(toString());
    ar & boost::serialization::make_nvp("Constant_PFS",aux);
}

  
};


#include <map>


///CountsCtxt must use Sym_type and Ctxt
///alpha must be consistent with symbols that are actually processed
///BE CAREFUL: this class doesn't keep the state, the state(context) comes from outside
///clone() doesn't freeze the context!!! (as in Peter's Markov.m )
template<size_t alpha, class Sym_type, class Ctxt, class ValidSym, class ContextFilter, class Comp,
class WP,class Sym_iterator, class Ctxt_iterator>
  class Ctxt_KT : public PFS<Sym_type, Ctxt, WP,Sym_iterator, Ctxt_iterator>{
 public:  
   typedef Ctxt_KT<alpha,Sym_type,Ctxt,ValidSym,ContextFilter,Comp,WP,Sym_iterator,Ctxt_iterator> Self; 
   
    typedef unsigned long long int Ct_type;
    //Filtered context type
    typedef typename ContextFilter::FilteredCtxt FCtxt;
    //typedef typename CountsCtxt::Ctxt Ctxt;
 protected:
  ///structure that stores counts
  //this map stores pairs of <total_counts, map_of_detailed_counts>
  typedef typename std::map<Sym_type,Ct_type> MapDetailed;
  typedef typename MapDetailed::iterator map_iter2;
  //pair <total, map of detailed counts>
  typedef std::pair<Ct_type,MapDetailed > Total_Detailed;
  //main map
  typedef typename std::map<FCtxt,Total_Detailed,Comp> Map; 
  typedef typename Map::iterator map_iter;

  Map counts_per_ctxt; 
  
  ContextFilter& filter;

  ValidSym validSym;

  ///MODEL INDEX
  unsigned index; 

 public:

 Ctxt_KT(unsigned _index, ContextFilter & _filter):index(_index),filter(_filter){}


  void getCounts(const Ctxt & rawc, const Sym_type & s, Ct_type & sym_ct, Ct_type & total_ct){
    FCtxt c;
    filter(index,rawc,c);
    map_iter it=counts_per_ctxt.find(c);
    if (it==counts_per_ctxt.end()){
      sym_ct=0;
      total_ct=0;
    }else{
      total_ct=it->second.first;

      map_iter2 it2=it->second.second.find(s);
      if(it2==it->second.second.end())
	sym_ct=0;
      else
	sym_ct=it2->second;
      
    }
      
  }

  void updateCounts(const Ctxt & rawc, const Sym_type & s){
    FCtxt c;
    filter(index,rawc,c);
    //if keys exist, it increases value
    //otherwise it inserts the corresponding value ([c]: empty map, 0 total, [s]: Ct_type with default constructor=> 0 value)
    Total_Detailed& pair=counts_per_ctxt[c];
    pair.first++; //total counts
    pair.second[s]++;//counts for s
  }




  WP predict (const Sym_type & x, const Ctxt & c){
    if(!validSym(x,alpha)){
      std::cerr<<"Invalid symbol "<<x<<std::endl;
      exit(1);
    }
    Ct_type sym_ct, total_ct;
    //counts_per_ctxt.getCounts(c,x , sym_ct, total_ct);
    getCounts(c,x , sym_ct, total_ct);

    return KTSeqEst(sym_ct, total_ct);
  }


  void process (const Sym_type & x, const Ctxt & c){
    if(!validSym(x,alpha)){
      std::cerr<<"Invalid symbol "<<x<<std::endl;
      exit(1);
    }
    //counts_per_ctxt.updateCounts(c,x);
    updateCounts(c,x);
  }


  Self * clone(){
    return new Self(*this);
  }

  WP KTSeqEst(Ct_type sym_ct, Ct_type total_ct){
    return (WP(sym_ct) + 0.5)/(WP(total_ct) + WP(alpha)/WP(2.0));
  }
};



//#include <array>


/* template< class Ctxt , int K>  */
/* class FixedLengthValidity{ */
/*  public: */
/*   bool operator()(const Ctxt & c){ */
/*     if (c.size()==K) */
/*       return true; */
/*     else{ */
/*       std::cerr<<"Invalid context: "; */
/*       for(typename Ctxt::const_iterator it=c.begin();it!=c.end();it++) */
/* 	std::cerr<<*it<<" "; */
/*       return false; */
/*     } */
/*   } */

/* }; */

/*     if(!validCtxt(c)){ */
/*       std::cerr<<"Invalid context "<<std::endl; */
/*       exit(1); */
/*     } */


//assume context is stored from i-1 to i-K' 
//we cut it at K
//it creates new elements in out
template <class Ctxt>
class KOrderContextFilter{
 public:
  typedef Ctxt FilteredCtxt;
  
  void operator()(unsigned K,const Ctxt & c, Ctxt & out){
    if(out.size()!=0){
      std::cerr<<"Bad size for out "<<out.size();
      exit(1);
    }
      
    if(c.size()<K){ 
      std::cerr<<"Invalid context: ";
      for(typename Ctxt::const_iterator it=c.begin();it!=c.end();it++) 
	std::cerr<<*it<<" "; 
      exit(1);
    }else{
      typename Ctxt::size_type i=0;
      for(typename Ctxt::const_iterator it=c.begin();i<K;it++,i++) 
	out.push_back(*it);
      //std::copy(c.begin(),c.begin()+K,out.begin());

    }
      
  }

};


template <class Ctxt>
  struct VectComp {
    bool operator()(const Ctxt& v1, const Ctxt& v2){
      return std::lexicographical_compare(v1.begin(),v1.end(),v2.begin(),v2.end());
    } 
  };

/*
///this class represent a statistical model for vector contexts which can be filtered using ContextFilter (e.g. K order markov)
///Comp compares Ctxt to provide an order for hash
template< class Sym_type, class Ctxt, template <class Ctxt> class ContextFilter, class Comp  >
class CtxtCounts{
 public:
  typedef unsigned long long int Ct_type;
 protected:

  //this maps stores pairs of <total_counts, map_of_detailed_counts>
  typedef typename std::map<Sym_type,Ct_type> MapDetailed;
  typedef typename MapDetailed::iterator map_iter2;
  typedef std::pair<Ct_type,MapDetailed > Total_detailed;
  typedef typename std::map<Ctxt,Total_detailed,Comp> Map; 

  typedef typename Map::iterator map_iter;

  Map counts_per_ctxt; 
  
  ContextFilter<Ctxt> filter;

 public:

  void getCounts(const Ctxt & rawc, const Sym_type & s, Ct_type & sym_ct, Ct_type & total_ct){
    Ctxt c;
    filter(rawc,c);
    map_iter it=counts_per_ctxt.find(c);
    if (it==counts_per_ctxt.end()){
      sym_ct=0;
      total_ct=0;
    }else{
      total_ct=it->second.first;

      map_iter2 it2=it->second.second.find(s);
      if(it2==it->second.second.end())
	sym_ct=0;
      else
	sym_ct=it2->second;
      
    }
      
  }

  void updateCounts(const Ctxt & rawc, const Sym_type & s){
    Ctxt c;
    filter(rawc,c);
    //if keys exist, it increases value
    //otherwise it inserts the corresponding value ([c]: empty map, 0 total, [s]: Ct_type with default constructor=> 0 value)
    Total_detailed& pair=counts_per_ctxt[c];
    pair.first++; //total counts
    pair.second[s]++;//counts for s
  }

};
*/




template <class Sym_type, class Ctxt, class WP,class Sym_iterator, class Ctxt_iterator>
class SimpleSwitch : public PFS<Sym_type, Ctxt, WP,Sym_iterator, Ctxt_iterator>{
  
  typedef SimpleSwitch<Sym_type, Ctxt, WP,Sym_iterator, Ctxt_iterator> Self;
  typedef PFS<Sym_type,Ctxt, WP,Sym_iterator, Ctxt_iterator> Parent;
  typedef typename Parent::size_type size_type;
  
  Parent* pfs0;
  Parent* pfs1;
  bool uniform_prior;

public:  
  
   //default constructor is needed for boost serialization. BOOST_CLASS_EXPORT uses it
  SimpleSwitch():pfs0(NULL),pfs1(NULL),uniform_prior(false){}

  
  SimpleSwitch(Parent* _pfs0,Parent* _pfs1,bool unifPrior):pfs0(_pfs0->clone()),pfs1(_pfs1->clone()),uniform_prior(unifPrior){}
  
  void reset_n(){}
  
  WP predict (const Sym_type & x, const Ctxt & c){
    std::cerr<<"cant use SimpleSwitch sequentially"<<std::endl;
    exit(1);
  }

  void process (const Sym_type & x, const Ctxt & c){
    std::cerr<<"cant use SimpleSwitch sequentially"<<std::endl;
    exit(1);
  }

  std::string toString(){
    std::stringstream ss;
    ss<<"SimpleSwitch pfs0:"<<pfs0->toString()<<" pfs1:"<<pfs1->toString()<<(uniform_prior?" unifPrior":" stdPrior");
    return  ss.str();
  }

  std::string toSString(){
    std::stringstream ss;
    ss<<"SimpleSwitch_"<<pfs0->toSString()<<"_"<<pfs1->toSString()<<(uniform_prior?" unifPrior":" stdPrior");
    return  ss.str();
  }

  
//   template <class Sym_iterator, class Ctxt_iterator>
//   WP inefficient_predict_and_process(Sym_iterator sym_begin, Sym_iterator sym_end, Ctxt_iterator ctxt_begin, Ctxt_iterator ctxt_end){
// 
//     if(sym_end-sym_begin!=ctxt_end-ctxt_begin){
//       std::cerr<<"PFS::predict_and_process : Lists of different size."<<std::endl;
//       exit(1);
//     }
//     
//     boost::progress_display show_progress(sym_end - sym_begin); 
//     
//     //std::cout<<"SIMPLE SWITCH"<<std::endl;
// 
//     Point_cloud::sym_type_iterator sym_it=sym_begin;
//     Point_cloud::point_d_iterator ctxt_it=ctxt_begin;
//     unsigned long s=1;
//     WP total_prob_ssw(0);
//     //note that this necessarily switches
//     for(; sym_it!=sym_end; sym_it++,ctxt_it++) {
//         WP total_prob_one_ssw(1);
//         pfs0->reset_n(); //but n has to be reset, for a proper calculation of k
//         pfs1->reset_n(); //but n has to be reset, for a proper calculation of k
//         total_prob_one_ssw *= pfs0->predict_and_process(sym_begin,sym_it+1,ctxt_begin, ctxt_it+1,false );
//         total_prob_one_ssw *= pfs1->predict_and_process_skip(s,sym_begin,sym_end,ctxt_begin, ctxt_end, false);
// 
//         //std::cout<< -log2(total_prob_one_ssw) << std::endl;
//         WP pi_s;
//         if(!uniform_prior)
//           pi_s = 1./(s*(s+1));
//         else
//           pi_s = 1./(sym_end-sym_begin);
//         
//         //std::cout<< "pi(s)="<<pi_s<<std::endl;
//         total_prob_one_ssw *= pi_s;
//         total_prob_ssw+=total_prob_one_ssw;
//         //std::cout.flush();
//         s++;
//         ++show_progress;
// 
//     }
// 
//     
//     
//     return total_prob_ssw;
//   }

    WP predict_and_process(Sym_iterator sym_begin, Sym_iterator sym_end, Ctxt_iterator ctxt_begin, Ctxt_iterator ctxt_end,
                           size_type & stoppingTime,double alpha=0.05, Parent * pfsRef=NULL,bool verbose=true) {

        if(sym_end-sym_begin!=ctxt_end-ctxt_begin) {
            std::cerr<<"PFS::predict_and_process : Lists of different size."<<std::endl;
            exit(1);
        }

        boost::progress_display show_progress(sym_end - sym_begin);

        //std::cout<<"SIMPLE SWITCH"<<std::endl;

        Point_cloud::sym_type_iterator sym_it=sym_begin;
        Point_cloud::point_d_iterator ctxt_it=ctxt_begin;


        typename std::vector< WP>::size_type n=ctxt_end-ctxt_begin;

        //each element represent the total probability for a switch
        //element i: switch after element i
        //element n-1: never switches
        std::vector< WP> total_prob_ssw(n);

        for(typename std::vector< WP>::iterator it=total_prob_ssw.begin(); it!=total_prob_ssw.end(); it++ )
            *it=1;

        pfs0->reset_n(); //but n has to be reset, for a proper calculation of k
        pfs1->reset_n(); //but n has to be reset, for a proper calculation of k

        //index in the sequence
        Point_cloud::size_type i=0;

        WP refTotal(1);
        WP total_prob(0);
        stoppingTime = sym_end-sym_begin-1;
        //note that this necessarily switches
        for(; sym_it!=sym_end; sym_it++,ctxt_it++,i++) {
            //predict with each experts and multiply the prob depending on the index

            WP p0=pfs0->predict_and_process(*sym_it,*ctxt_it);
            WP p1=pfs1->predict_and_process(*sym_it,*ctxt_it);
            
            if(pfsRef!=NULL)
              refTotal *= pfsRef->predict_and_process(*sym_it,*ctxt_it);
            
            total_prob=0;
            for(typename std::vector< WP>::size_type s=0; s<total_prob_ssw.size(); s++){
                // s means to switch just before s
                total_prob_ssw[s]*=(i>=s?p1:p0);
                total_prob+=total_prob_ssw[s]*(uniform_prior?1./n : 1./((s+1)*(s+2)));
            }

            if(alpha>0)
              if(refTotal/total_prob<=alpha){
                stoppingTime = sym_it-sym_begin;
                std::cout<<"breaking at "<<stoppingTime<<std::endl;
                break;
              }
              
            ++show_progress;

        }

//         //add up
//         WP total(0);
//         for(typename std::vector< WP>::size_type s=0; s<total_prob_ssw.size(); s++)
//             total+=total_prob_ssw[s]*(uniform_prior?1./n : 1./((s+1)*(s+2)));


        return total_prob;
    }

  
   Self * clone(){
      return new Self(*this);
   }

   template<class Archive>
    void serialize(Archive & ar, const unsigned int version)
    {
        //boost::serialization::void_cast_register<Self, Parent>();
        ar & BOOST_SERIALIZATION_BASE_OBJECT_NVP(Parent);
        std::string aux(toString());
        ar & boost::serialization::make_nvp("SIMPLESWITCH_PFS",aux);
    }

  
  
};



#endif
