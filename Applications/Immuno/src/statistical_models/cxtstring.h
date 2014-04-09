#ifndef __CXTSTR
#define __CXTSTR

#include "Alphabet.h"
#include "cxtbitstring.h"
#include "sizebounds.h"



//this class represents context in an alphabet of arbitrary cardinality  

class cxtstring {
  //we use ceil(log2(card)) cxtbitstrings
  //i-th p-ary symbol is formed by i-th bits in each cxtbitstring
  //0-th cxtbitstring is the least significant one

  int arrsize;

public:
  //kludge
#ifdef ALPHABET_BITS
  cxtbitstring arr[ALPHABET_BITS];
#else
  cxtbitstring * arr;
#endif

  cxtbitstring * getArr(){
    return arr;
  }
  int getArrSize(){
    return arrsize;
  }


  cxtstring(){
    arrsize=alphabet::getNBits();
#ifndef ALPHABET_BITS
    arr=new cxtbitstring[arrsize];
#endif
    reset();
  }

  cxtstring(char * ptr,int block_siz_in_chars,int block_siz_in_bytes ){
    arrsize=alphabet::getNBits();
#ifndef ALPHABET_BITS
    arr=new cxtbitstring[arrsize];
#endif
    for(int i=0;i<alphabet::getNBits();i++)
      memcpy(arr[i].bits,ptr+i*(block_siz_in_chars), block_siz_in_bytes);

  }


  cxtstring(const cxtstring& cs){
    arrsize=alphabet::getNBits();
#ifndef ALPHABET_BITS
    arr=new cxtbitstring[arrsize];
#endif
    for(int j=0;j<arrsize;j++)
      arr[j]=cs.arr[j];
  }

  ~cxtstring(){
#ifndef ALPHABET_BITS
    if(arr)
      delete arr;
#endif
  }

  //symbols are supposed to be represented as 0,1,2,3,...,9 
  cxtstring(const std::string& s){
    arrsize=alphabet::getNBits();
#ifndef ALPHABET_BITS
    arr=new cxtbitstring[arrsize];
#endif
    int l;
    reset();
    if ( (int)s.length() < size() ) l = (int)s.length(); else l=size();
    for ( int i=0; i<l; i++ ) {
      set(l-i-1,s[i]-48);//THIS WORKS ONLY FOR ALPHABET SIZE <= 10, ascii encoding of chars
    }
  }

  cxtstring& operator =(const cxtstring &cs){
    /*   if((arrsize!=cs.arrsize)&&arr){
	 delete arr;
	 card=cs.card;
	 arrsize=cs.arrsize;
	 arr=new cxtbitstring[arrsize];
	 }*/

    for(int j=0;j<arrsize;j++)
      arr[j]=cs.arr[j]; //operator= is not implemented in gbitset but it works because everything is static
    return *this;
  }

  bool operator==(const cxtstring& cs) const{
    for(int i=0;i<arrsize;i++)
      if ( !(arr[i]== cs.arr[i]) ) return false;

    return true;

  }



  void reset(){
    for(int j=0;j<arrsize;j++)
      arr[j].reset();
  }

  void set(int i, int s){//we use the least signficant bits of s
    if(s>=alphabet::getCard()){
      cout<<"Wrong symbol: "<<s<<endl<<"cardinality is "<<alphabet::getCard()<<endl;
      exit(2);
    }
    for(int j=0;j<arrsize;j++)
      arr[j].set(i,s&(1UL<<j));
  }

  // xsm modified in case the alphabet size is larger than 10
  // note: if it is larger than 23 + 10 we get the saem problem.
  std::string to_string() const{
    std::string s = "";
    for(int i=size()-1;i>=0;i--){//for each position of the context
      unsigned long val = get(i);
      if (val < 10)
	s.append(1,(char)(val+48));
      else
	s.append(1,(char)(val+55));
    }
    return s;
  }

  unsigned long get(int i) const{
    unsigned long aux=0UL;
    for(int j=0;j<arrsize;j++){//for each bit of the symbol
      if(arr[j].get(i))
	aux|=1UL<<j;
    }
    return aux;
  }

  unsigned long operator[](int i) const { return get(i); }

  operator unsigned long() const {
    unsigned long u = (unsigned long) arr[0];
    for ( int i=1; i<arrsize; i++ )
      u ^= arr[i];
    return u;
  }

  int size() const  { return arr[0].size(); }

  cxtstring operator &=(const cxtbitstring &cbs){
    for(int j=0;j<arrsize;j++)
      arr[j]&=cbs;
    return *this;
  }

  void opAnd(const cxtbitstring &cbs){
    for(int j=0;j<arrsize;j++)
      arr[j]&=cbs;
  }


  cxtstring operator &(const cxtbitstring &cbs){
    cxtstring ret;
    for(int j=0;j<arrsize;j++){
      ret.arr[j]=arr[j]&cbs;
    }
    return ret;
  }




  bool operator<(const cxtstring& cs) const{
    for(int i=arrsize-1;i>=0;i--){
      if(arr[i] < cs.arr[i]) return true;
      if(cs.arr[i] < arr[i]) return false;
    }
    return false;//they're equal
  }	

  unsigned long xorWords(){
    unsigned long acc=0;
    for(int j=0;j<arrsize;j++)
      acc^=arr[j].xorWords();
    return acc;
  }


  class maskB{
    mask<MAX_CXT> m;
  public:
    void init2(cxtbitstring pattern,int * map){
      m.init2(pattern,map);
    }

    int nextSymbol(cxtstring & cxt,int reset=0){//remembers last symbol returned in cxt according to the mask, and gives next symbol to consider in cxt
      int aux=0;
      if(reset){
	m.nextSymbol(cxt.arr[0],reset);
	return -1;
      }else{
	int stay=1;

	for(int i=0;i<cxt.getArrSize();i++){//for each bit of the next symbol
	  int s=m.nextSymbol(cxt.arr[i],reset,stay);
	  if(s==-1){
	    m.nextSymbol(cxt.arr[0],0,0);//advance for next time
	    return -1;//let's get out of here		
	  }else if(s==1)
	    aux|=1<<i;
	}
	m.nextSymbol(cxt.arr[0],0,0);//advance for next time
	return aux;
      }
    }




  };

};

struct ltstr{
  bool operator()(const cxtstring & s1, const cxtstring & s2) const{
    return s1<s2;
  }
};

#endif
