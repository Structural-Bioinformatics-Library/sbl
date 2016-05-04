#ifndef _COUNTSET_
#define _COUNTSET_


//#include "__leaks.h"

#include <string.h>
#include <stdio.h>
#include <iostream>
#include <stdlib.h>
#include "Alphabet.h"
#include <sstream>

using namespace std;

class countset {
  // a class for one set of alpha counts (one of these goes into each 
  // "state" in a context model)
  friend class statmodel;
  friend class statmodel_linear;
  unsigned *ct;
	
protected:
  static int alpha; //size of the alphabet
public:

  //static unsigned long instances;

  countset(int alpha) { 
    init(alpha);
    //	instances++;
  }

  countset() {
    init(alphabet::getCard()); 
    //ct = (unsigned *)0; 
    //instances++;
  }

	

  countset(const countset& cc) {
    //cerr<<"AAAAAAAAAAAAAAAAAAAAAAAh"<<endl;
    init(cc.alpha);
    for (int i=0; i<alpha; i++) ct[i] = cc.ct[i];
    //	instances++;
  }

  ~countset() { 
    if(ct!=0){
      delete[] ct;
      //		instances--;
    }
  }
  //void init(int alph, unsigned s=0) { 
  void init(int alph) { 
    /*  if(alph!=alphabet::getCard()){
	cerr<<"countset: wrong cardinality."<<endl;
	exit(10);
	}*/

    this->alpha = alph;
    ct = new unsigned[alph]; 
    memset(ct, 0, alph*sizeof(*ct));
  }	
  void init(const countset& cts) {
    if ( ct == 0 ) {
      init(cts.alpha);
    }
    for (int i=0; i<alpha; i++ ) ct[i] = cts.ct[i];
  }

  void clear(){
    memset(ct, 0, alpha*sizeof(*ct));
  }
			
  unsigned totct() const{
    unsigned t=ct[0];
    for ( int i=1; i<alpha; i++ ) t+= ct[i];
    return t;
  }
  void merge(const countset& cst2) {
    for ( int i=0; i<alpha; i++ )
      ct[i] += cst2.ct[i];
  }
  unsigned operator[](int i) const { return ct[i]; }
  void incr(int i){ ct[i]++; }
  countset& operator=(const countset& cc)
  {
    if((ct==NULL)||(alpha!=cc.alpha) ){
      if(ct!=NULL)//has some counters but not the same quantity as cc
	delete [] ct;
      init(cc.alpha);
    }
    for ( int i=0; i<alpha; i++ )
      this->ct[i] = cc.ct[i];
    return *this;
  }
  void set(int i,unsigned count){
    ct[i]=count;
  }
  std::string to_string(){
    ostringstream ss;
    for (unsigned int i = 0; i < alpha; i++)
      ss << ct[i];
    return ss.str();
  }

};




class labeledcountset: public countset {
  friend class statmodel;
  friend class bincountset;
  friend class statmodel_hashed;
  friend class statmodel_linear;
  unsigned label;
  unsigned totct;
public:
  labeledcountset() { }
  labeledcountset(int alpha, unsigned s=0) { label = s; countset::init(alpha);} 
  void addcts() { totct = 0; for ( int i=0; i<alpha; i++ ) totct += (*this)[i]; }
  void init(const countset& cts) { countset::init(cts); addcts(); }  // init from countset and
  // compute total count
  int getct() { return totct; }
  unsigned getlabel() { return label; }
};

class bincountset:public  countset {
public:
  bincountset() { countset::init(2);}
  void print() { 
    cout << "0: " << dec << (*this)[0] << " 1: " << dec << (*this)[1] ; 
  }
};

#endif
