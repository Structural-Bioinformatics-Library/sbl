#ifndef __CXTBITSTSRING__
#define __CXTBITSTSRING__
//#include <bitset>
#include "gbitset.h"
#include <set>
#include <iostream>
#include <iomanip>
#include <string>
using namespace std;

#include "sizebounds.h"

typedef set<int> intset;
#ifdef __GSBITSET__
typedef gs::bitset<MAX_CXT> cxtset;
#else
typedef bitset<MAX_CXT> cxtset;
#endif

#if 1
class cxtbitstring : public cxtset {
  static cxtset lmask;
public:
  cxtbitstring() {}
  cxtbitstring(cxtset bs):cxtset(bs){}
  cxtbitstring(string s):cxtset(s){}
  cxtbitstring(unsigned long u):cxtset(u){}
  cxtbitstring(intset S) {
    intset::iterator it = S.end();
    for ( it=S.begin(); it != S.end(); it++ ) {
      (*this).set(*it);
    }
  }
  void print(ostream& os=cout, int len=MAX_CXT) {
#ifdef __GSBITSET__
    os << (*this).cxtset::to_string(len);
#else
    os << (*this);
#endif	
	
  }
  void printlocs(ostream& os=cout) {
    int i, j;
    for ( i=0,j=0; i<size(); i++ ) {
      if ( !get(i) ) continue;
      os << setw(3) << " " << i ;
      if ( ((j+1)%16)==0 ) os << endl;
      j++;
    }
    os << endl;
  }
#ifndef __GSBITSET__
  operator unsigned long() const {
    //unsigned long r = 0;
    int ll = 8*sizeof(unsigned long);
    int bl = (int)cxtset::size();
    cxtset r = *this, t = *this;
    for ( ; bl > ll; bl -= ll ) {
      t >>= (size_t)ll;
      r ^= t;
    }
    r &= lmask;
    return r.to_ulong();	
  }


  bool operator<(const cxtbitstring& bs) const {
    int l = min((int)this->size(), (int)bs.size());
    for ( int i=0; i<l; i++ ) {
      if ( (*this)[i] < bs[i] ) return true;
      if ( (*this)[i] > bs[i] ) return false;
    }
    if ( size() < bs.size() ) return 1;
    return 0;
  }
#endif
  void setbit(int i, int b=1) {
    (*this).set(i, b);
  }

  // added by simon
  // max distance between the leftmost bit set and 
  // the current position.
  unsigned int get_effective_width(){
    int f = firstBitSet();
    if (f < 0) // no bits set
      return 0;
    return MAX_CXT - f + 1;
  }
};


#else
typedef bitstring cxtbitstring;
#endif  // #if 1

#endif // __CXTBITSTSRING__
