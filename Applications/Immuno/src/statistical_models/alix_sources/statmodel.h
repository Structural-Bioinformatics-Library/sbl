// #pragma warning(disable : 4996)
#ifndef __STATMODEL
#define __STATMODEL

#include <iostream>
#include <iomanip>
#include <vector>

#include <stdlib.h>
using namespace std;
#include "misc.h"
#include "sizebounds.h"
//#include "bitstring.h"
#include "cxtbitstring.h"
#include "countset.h"
#include "kt.h"
#include "cxtstring.h"


#define STAT_VERBOSE 1
#define STAT_NONVERBOSE 0


//#define _USE_STL_HASH_ //define this symbol if you want to use the STL hash table, otherwise it uses the hash_table class in hash.h
#define _USE_STL_VECTOR_ //define this symbol if you want to use the STL vector, otherwise it uses standard arrays

//WARNING: DON'T DEFINE THIS, IT IS NOT WORKING FOR SOME REASON
//WELL, IT SEEMS TO WORK NOW
//#define VECTOR_COUNTSET //define this if you want to use vectors to store the countsets in linear statmodel


class statmodel {
  // base class for a context model. in the base class, statistics are stored in the form
  // of a linear list indexed by the state number. for larger context models, derived classes
  // will support hashed and tree structures
  friend class treemodel;
  friend class statmodel_hashed;
  friend class statmodel_linear;
  unsigned alpha;
  unsigned order;
  unsigned nstates;
  unsigned totcount;
  double rel_threshold;


public:

  statmodel() { alpha = 0; nstates = 0;
    totcount=0;
    rel_threshold = 0.0;
  }
  statmodel(int alp) {init(alp);}
  ~statmodel() {}
  void init(int alp) { 
    if(alp!=alphabet::getCard()){
      cerr<<"Wrong cardinality (statmodel)"<<endl;
      exit(10);
    }
    alpha=alp;
  }

  void set_threshold(double t) { rel_threshold = t; }
  double get_threshold() const { return rel_threshold; }
  unsigned get_nstates() const { return nstates; }
  unsigned get_totcount() const { return totcount; }
};

class statmodel_linear:public statmodel {

  //BE CAREFUL, THE cts VECTOR IS USED UP TO nstates, the vector can be bigger than nstates
#ifdef VECTOR_COUNTSET
#pragma warning("VECTOR COUNTSET")
  vector<countset> cts;
#else
  countset *cts;
#endif
  labeledcountset *lcts;//not used
public:
  statmodel_linear() { alpha = 0; nstates = 0;
    lcts = 0;
#ifndef VECTOR_COUNTSET
    cts = (countset *)0;
#endif
    totcount=0;
    rel_threshold = 0.0;
  }
  void init(int alp, int nst, double t=0.0) {
    alpha = alp;
    nstates = nst;
    rel_threshold = t;
    if ( nst > 0 ) {
#ifndef VECTOR_COUNTSET
      cts = new countset[nst];
      for ( unsigned s=0; s<(unsigned)nst; s++ ) {
	cts[s].init(alpha);
      }
#else
      cts.reserve(nst);
      for ( unsigned s=0; s<(unsigned)nst; s++ ) {
	//std::cout<<s<<std::endl;
	countset c;
	c.init(alpha);
	//cts[s]=c;
	cts.push_back(c);
      }

#endif

    }
    totcount = 0;
  }
  ~statmodel_linear() {
#ifndef VECTOR_COUNTSET
    if ( cts ) delete[] cts;
#endif
    if ( lcts ) delete [] lcts;
  }

  FLOAT_TYPE KTcodelength(bool doprint=false, int verb=0);

  void incr(unsigned s, unsigned a,unsigned amount=1) {
    cts[s].ct[a]+=amount;
    totcount+=amount;
  }

  countset * getCountset(unsigned s){
    return &cts[s];
  }

  void getAllStats(vector<countset> & v){
    for(unsigned i=0;i<get_nstates() ; i++)
      v.push_back(cts[i]);
  }

#ifdef VECTOR_COUNTSET
  vector<countset>& getAllCountSets(){//BE CAREFUL, cts can be bigger than the actual statistics it contains
    return cts;//this shouldn't copy anything
  }
#endif
  unsigned get( unsigned s, unsigned a) {
    return cts[s][a];
  }

  void print(double thr=0.0) {
    unsigned ntot = 0;
    for ( unsigned i=0; i<nstates; i++ ) {
      if ( (double)lcts[i].getct() < (double)totcount*thr )
	break;
      if ( int sct=lcts[i].getct() ) {
	cout << setw(4) << i << ") " << hex << setw(4) << lcts[i].getlabel() << dec << " : " ;
	unsigned pm = sct;
	for ( unsigned a=0; a<alpha; a++ ) {
	  cout << setw(6) << lcts[i][a] << " ";
	  pm = min(pm, lcts[i][a]);
	}
	ntot += sct;
	cout << " : " << sct
	     << " " << setw(10) << (double)sct/totcount
	     << " " << (double)ntot/totcount
	     << " pm=" << (double)pm/sct << endl;
      }
    }

    cout << "total: " << totcount << " symbols" << endl;
  }
  unsigned get_nstates() { return nstates; }
  void set_nstates(unsigned nst) {nstates=nst;}
  void analyze();

  void clear(){
    for(unsigned i=0;i<nstates;i++)
      cts[i].clear();
  }
};



#ifdef _USE_STL_HASH_
#include <hash_map>
#else

#include "hash4.h"
#endif

#ifdef _USE_STL_HASH_
typedef std::hash_map<cxtstring, bincountset *,std::hash_compare<cxtstring,std::less<cxtstring> > > cxthash;
#else
typedef hash_table<countset> cxthash;
#endif


#ifdef _USE_STL_HASH_
typedef cxthash::iterator ITERATOR;
#else
typedef aliterator<countset> ITERATOR;
#endif

#ifdef _USE_STL_HASH_
typedef cxthash::value_type PAIR;
#else
typedef alpair<countset> PAIR;
#endif

#define FACTOR 2 //we want load factor 0.5 max
//#define FACTOR 1.11 //we want load factor 0.9 max


class statmodel_hashed:public statmodel {
  // context model implemented as a hash table
  cxthash hashtab;		// hash table for main stats

public:

  statmodel_hashed(unsigned long tableSize=0){
#ifndef _USE_STL_HASH_
    if(tableSize)
      hashtab.init(tableSize,FACTOR);//2 because we want 0.5 load factor
#endif
    alpha = 0; nstates = 0; totcount=0;
    rel_threshold = 0.0;
  }

  statmodel_hashed(int alp, int ord, unsigned long hs, unsigned long tableSize=0){

    order=ord; statmodel::init(alp); statmodel_hashed::init(ord, hs);

#ifndef _USE_STL_HASH_
    hashtab.init(tableSize,FACTOR);//0.5 load factor
#endif
  }

  void init(int ord, unsigned long hs, unsigned long tableSize=0){//,int save_mem=1) {
#ifndef _USE_STL_HASH_
    hashtab.init(tableSize,FACTOR);//,save_mem);
#endif

  }

#ifdef _USE_STL_HASH_
  ~statmodel_hashed()
  {
    ITERATOR iter=hashtab.begin();
    for ( ; iter != hashtab.end(); iter++ ) {

      if ( iter->second ) {
	delete [] iter->second;
      }
    }
  }
#endif

  //the hash_table class destructs itself, so it's not necessary to iterate over it.

  unsigned long size(){
#ifndef _USE_STL_HASH_
    return hashtab.size();//get the actual number of stored elements
#else
    return hashtab.size(); //doesn't matter
#endif
  }

  unsigned long getArrSize(){
#ifndef _USE_STL_HASH_
    return hashtab.getArrSize();//get the actual number of stored elements
#else
    return 0; //doesn't matter
#endif
  }



  void clear() {
    hashtab.clear();
  }
  void incr(cxtstring& bs, int a);


  int getTotCounts(const cxtstring & bs) {
#ifndef _USE_STL_HASH_		
    return hashtab.find(bs).second()->totct();
#else
    return hashtab.find(bs)->second->totct();
#endif
  }

  double compare(statmodel_hashed & sh){
    unsigned acc=0;
    for(ITERATOR a=hashtab.begin();a!=hashtab.end();++a){
#ifndef _USE_STL_HASH_
      unsigned tot1=getTotCounts(a.first());
      unsigned tot2=sh.getTotCounts(a.first());
      if(tot1!=tot2){
	cerr<<a.first().to_string()<<endl;
#else
	unsigned tot1=getTotCounts(a->first);
	unsigned tot2=sh.getTotCounts(a->first);
	if(tot1!=tot2){
	  cerr<<a->first.to_string()<<endl;
#endif

	  cerr<<"this  "<<tot1<<endl;
	  cerr<<"other "<<tot2<<endl;
	  if(tot1>tot2)
	    acc+=tot1-tot2;
	  else
	    acc+=tot2-tot1;
	}	
      }
      if(hashtab.size())
	return (double)acc/(double)hashtab.size();
      else
	return -1;
    }

    void getCountSet(countset & cs ,cxtstring & bs){
      ITERATOR it=hashtab.find(bs);
      if(it!=hashtab.end())
#ifndef _USE_STL_HASH_
	cs=*(it.second());
#else
      cs=*(it->second);
#endif
      else
	//cs.init(ALPHABET_CARD,0);
	cs.init(ALPHABET_CARD);
    }

    FLOAT_TYPE KTcodelength(bool doprint=false, int verb=0);
    FLOAT_TYPE KTcodelengthNormal(bool doprint=false, int verb=0);
    FLOAT_TYPE marginalKTcodelength(const cxtbitstring& marg);
    FLOAT_TYPE marginalKTcodelengthNormal(const cxtbitstring& marg);
    void print(int verb=STAT_NONVERBOSE);
    void marginal(const cxtbitstring& marg, statmodel_hashed& marg_stats);
    void marginal(const cxtbitstring& marg, statmodel_linear& marg_stats, int * map = 0 );

    /*
      void getAllStats(vector<countset> & v){
      ITERATOR iter=hashtab.begin();
      for ( ; iter != hashtab.end(); iter++ ) {
      iter->
      }
      }
    */

    cxthash& getAllCountSets(){//BE CAREFUL, cts can be bigger than the actual statistics it contains
      return hashtab;
    }

  };


#endif
