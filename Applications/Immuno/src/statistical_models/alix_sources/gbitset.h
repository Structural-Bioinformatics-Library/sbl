#ifndef __GSBITSET__
#define __GSBITSET__

#include <string>
//#include <iostream>

#define FOR_VERSION //define this if you want to use  the for version gor gbitset

#include <iostream>

namespace gs {

#define _ULBITS (8*sizeof(unsigned long)) // number of bits per block
#define _ULSIZE _ULBITS
#define _MSB (1UL<<(_ULBITS-1)) // block with maximum bit set
#define SZW ((SZ+_ULBITS-1)/_ULBITS) // number of blocks for a given SZ

  template <int SZ>
  class mask;

  template<int SZ> class bitset {
    friend class mask<SZ>;

  public:
    unsigned long bits[SZW];//kludge: this shouldn't be public, it is to allow mask to access bits

    static int getSZW(){return SZW;}

    bitset() { bitset<SZ>::reset(); }
    bitset(const bitset& bs);
    bitset(const std::string& s);
    bitset(unsigned long u) { reset(); bits[0]=u; }

    void reset();
    void reset(int i);

    void set();
    void set(int i);
    void set(int i, int b);

    void flip();
    void flip(int i);

    void shiftright(int n);
    void shiftleft(int n);
    void operator>>=(int n) { shiftright(n); }

    unsigned long *getarray() const { return (unsigned long *)bits; }
    std::string to_string(int len=0) const;
    operator unsigned long() const;
    // xsm: warning, works only for SZ <= 64
    unsigned long to_ulong() const { return bits[0]; }


    int get(int i) const;
    int operator[](int i) const { return get(i); }
    int count()const;
    int size() const  { return SZ; }


    bitset operator &=(const bitset &bs);
    bitset operator ^=(const bitset &bs);
    bitset operator |=(const bitset &bs);
    bitset operator &(const bitset &bs);
    bitset operator |(const bitset &bs);


    bool operator<(const bitset& bs) const;
    bool operator==(const bitset& bs) const;

    //Added by Alix
    unsigned long xorWords();

    unsigned long extract(const bitset& bs);


    void prnt(){
      for(int i=0;i<SZ;i++)
	std::cout<<get(SZ-i-1);
      std::cout<<std::endl;
    }
    /*
    int lastBitSet(){
      for(int i = SZ-1; i >= 0; i--)
	if(get(i))
	  return i;
      return -1;
    }
    */

    // Finds the first block which does not evaluate to 0.
    // then proceeds to find the last set bit inside this block
    // Worst case nb of iterations: SZW + _ULBITS
    // against SZ = SZW * _ULBITS for the previous method.
    // Could be faster with a (large) lookup table
    int lastBitSet(){
      for (int i = SZW - 1; i >= 0; i--){
	if (bits[i] != 0){
	  for (int j = _ULBITS - 1; j >= 0; j--){
	    // get() starts from the left end
	    int pos = (SZW - 1 - i) * _ULBITS  + _ULBITS - 1 -  j ;
	    if (get(pos))
	      return SZ - pos;
	  }
	}
      }
      return -1;
    }

    // similar
    int firstBitSet(){
      for (int i = 0; i < SZW; i++){
	if (bits[i] != 0){
	  for (int j = 0; j < _ULBITS; j++){
	    // get() starts from the left end
	    int pos = (SZW - 1 - i) * _ULBITS  + _ULBITS - 1 -  j;
	    if (get(pos))
	      return SZ - pos;
	  }
	}
      }
      return -1;
    }
  };



  //Added by Alix
  template<int SZ> unsigned long bitset<SZ>::xorWords(){
    unsigned long acc=0;
    for(int i=0;i<SZW;i++)
      acc^=bits[i];

    return acc;
  }

  /*template<int SZ> unsigned long bitset<SZ>::extract(const bitset& bs){
    unsigned long acc=0;
    int _pow=0;
    for(int i=SZ-1;i>=0;i--){//we take the zeroth bit as the most significant
    if(bs.get(i)){
    if(get(i))
    acc+=1<<_pow;
    _pow++;
    }
    }
    return acc;


    }
  */




  template<int SZ> bitset<SZ>::bitset(const std::string& s)
  {
    int l;
    reset();
    if ( (int)s.length() < SZ ) l = (int)s.length(); else l=SZ;
    for ( int i=0; i<l; i++ ) {
      if ( s[i]=='1' ) set(l-1-i);
    }
  }



  template<int SZ> void bitset<SZ>::set(int i) {
    int ix = i/_ULSIZE;
    int ib = i%_ULSIZE;
    bits[ix] |= (1UL << ib);
  }
  template<int SZ> void bitset<SZ>::reset(int i) {
    int ix = i/_ULSIZE;
    int ib = i%_ULSIZE;
    bits[ix] &= ~(1UL << ib);
  }
  template<int SZ> void bitset<SZ>::set(int i, int b) {
    reset(i);
    if ( b ) set(i);
  }
  template<int SZ> void bitset<SZ>::flip(int i) {
    int ix = i/_ULSIZE;
    int ib = i%_ULSIZE;
    bits[ix] ^= (1UL << ib);
  }
  template<int SZ> int bitset<SZ>::get(int i) const {
    int ix = i/_ULSIZE;
    int ib = i%_ULSIZE;

    unsigned long b = bits[ix]&(1UL << ib);
    return (b!=0);
  }

  template<int SZ> int bitset<SZ>::count() const {
    int c=0;
    for ( int i=0; i<SZW; i++ ) {
      unsigned long u = bits[i];
      for ( int j=0; j<_ULBITS; j++ ) {
	c += ((u & _MSB)!=0);
	u <<= 1;
      }
    }
    return c;
  }
  template<int SZ> void bitset<SZ>::flip()
  {
    for ( int i=0; i<SZW; i++ ) bits[i] = ~bits[i];
  }


  template<int SZ> std::string bitset<SZ>::to_string(int len) const
  {
    std::string s = "";
    if ( len == 0 ) len = SZ;
    for ( int i=SZW-1; i>=0; i-- ) {
      unsigned long u = bits[i];
      for ( int j=0; j<_ULBITS; j++ ) {
	if ( u & _MSB )
	  s += "1";
	else
	  s += "0";

	u <<= 1;
      }
    }
    s = s.substr(SZ-len,len);
    return s;
  }
  template<int SZ> bitset<SZ>::operator unsigned long() const {
    unsigned long u = bits[0];
    for ( int i=1; i<SZW; i++ )
      u ^= bits[i];
    return u;
  }

  template<int SZ> void bitset<SZ>::shiftright(int n)
  {
    int n0 = n/_ULBITS;
    int n1 = n%_ULBITS;
    if ( n0 ) {
      int i;
      for ( i=0; i<(int)SZW-n0; i++ )
	bits[i] = bits[i+n0];
      for ( ; i<SZW; i++ )
	bits[i]=0;

    }
    if ( n1 ) {
      unsigned long carry=0, mask = (1UL<<n1)-1;
      for ( int i=SZW-1; i>=0; i--) {
	unsigned long u = carry << (_ULBITS-n1);
	u |= (bits[i]>>n1);
	carry = bits[i] & mask;
	bits[i] = u;
      }
    }
  }
  template<int SZ> void bitset<SZ>::shiftleft(int n){
    bitset<SZ> aux;
    for(int i=0;i<SZ;i++)
      if(i-n>=0)
	aux.set(i,get(i-n));
      else
	aux.reset(i);
    *this=aux;

  }

  
    #ifdef FOR_VERSION
  /*
    #ifdef _GNUC_
    #warning "USING THE FOR VERSION FOR GBITSET use -funroll-loops in gcc?"
    #else
    #pragma message("USING THE FOR VERSION FOR GBITSET use -funroll-loops in gcc?")
    #endif
  */

  template<int SZ> void bitset<SZ>::reset() {
    for(int i=0;i<SZW;i++)
      bits[i]=0;
  }

  template<int SZ> void bitset<SZ>::set() {
    for(int i=0;i<SZW;i++)
      bits[i]= ~0UL;
  }

  template<int SZ> bitset<SZ>::bitset(const bitset& bs) {
    for(int i=0;i<SZW;i++)
      bits[i]= bs.bits[i];
  }

  template<int SZ> bitset<SZ> bitset<SZ>::operator&=(const bitset& bs) {
    for(int i=0;i<SZW;i++)
      bits[i] &= bs.bits[i];

    return *this;
  }

  template<int SZ> bitset<SZ> bitset<SZ>::operator|=(const bitset& bs) {
    for(int i=0;i<SZW;i++)
      bits[i] |= bs.bits[i];

    return *this;
  }

  template<int SZ> bitset<SZ> bitset<SZ>::operator&(const bitset& bs) {
    bitset<SZ> aux;
    for(int i=0;i<SZW;i++)
      aux.bits[i]=this->bits[i] & bs.bits[i];

    return aux;
  }

  template<int SZ> bitset<SZ> bitset<SZ>::operator|(const bitset& bs) {
    bitset<SZ> aux;
    for(int i=0;i<SZW;i++)
      aux.bits[i]=this->bits[i] | bs.bits[i];

    return aux;
  }



  template<int SZ> bitset<SZ> bitset<SZ>::operator^=(const bitset& bs) {
    for(int i=0;i<SZW;i++)
      bits[i] ^= bs.bits[i];

    return *this;
  }

  template<int SZ> bool bitset<SZ>::operator<(const bitset& bs) const{
    for(int i=0;i<SZW;i++){
      if(bits[i] < bs.bits[i]) return true;
      if(bits[i] > bs.bits[i]) return false;
    }
    return false;//they're equal
  }

  template<int SZ> bool bitset<SZ>::operator==(const bitset& bs) const{
    for(int i=0;i<SZW;i++)
      if ( bits[i]!= bs.bits[i] ) return false;

    return true;

  }

#else

  /*
    #ifdef _GNUC_
    #warning "STATIC VERSION OF gbitset.cpp, doesn't work for 64 bits processors OR with CXT>1024"
    #else
    #pragma message("STATIC VERSION OF gbitset.cpp, doesn't work for 64 bits processors OR with CXT>1024")
    #endif
  */
#endif

}


struct triplet{
  int wordindx;
  unsigned long bitmask; //mask to know where is located the bit inside the corresponding word
  unsigned long power; // corresponding power
};

template<int SZ> class mask{


  triplet arr[SZ];
  int size;

public:
  mask(){
    size=0;
  }

  int nextSymbol(const gs::bitset<SZ> & cxt,int reset=0,int stay=0){//remembers last symbol returned in cxt according to the mask, and gives next symbol to consider in cxt
    static int pos=size-1;
    if(reset){
      pos = size-1;
      return -1;
    }
    else{
      if(pos == -1){
	if(!stay)
	  pos = size - 1; //cyclic
	return -1;
      }else{
	int ret;
	//debug
	//int wi=arr[pos].wordindx;
	//unsigned long bm=arr[pos].bitmask;
	if(cxt.bits[arr[pos].wordindx] & arr[pos].bitmask)
	  ret = 1;
	else
	  ret = 0;
	if(!stay)
	  pos--;
	return ret;
      }
    }
  }

  void init2(const gs::bitset<SZ> & m, int * map){
    //map gives the order in which we consider the bits
    //if you want the closest bit to the considered one to represent the most significative
    //put map[0]=0 , etc ... map[K]=K
    size=0;

    //			for(int i=0;i<SZ;i++)
    for(int i=SZ-1;i>=0;i--)//closer positions more signficative
      if(m.get(map[i])){
	// std::cout<<"considering element "<<map[i]<<" , correspondingstd::endl;
	arr[size].wordindx=map[i]/_ULSIZE;
	arr[size].bitmask=1UL<<map[i]%_ULSIZE; //example for a 16 bit word 000000000000100 if i%ULSIZE=2
	//1UL means number 1 in unsigned long format
	arr[size].power =1<<size;
	size++;
      }
  }

  void init(const gs::bitset<SZ> & m){

    size=0;
    //for(int i=0;i<SZ;i++)
    for(int i=SZ-1;i>=0;i--)//closer positions more signficative
      if(m.get(i)){
	arr[size].wordindx=i/_ULSIZE;
	arr[size].bitmask=1UL<<i%_ULSIZE; //example for a 16 bit word 000000000000100 if i%ULSIZE=2
	//1UL means number 1 in unsigned long format
	arr[size].power =1<<size;
	size++;
      }
  }


  unsigned long extract(const gs::bitset<SZ> & cxt){
    unsigned long acc=0;
    for(int i=0;i<size;i++){
      if(cxt.bits[arr[i].wordindx] & arr[i].bitmask)
	acc+=arr[i].power;
    }
    return acc;
  }
};



#endif
