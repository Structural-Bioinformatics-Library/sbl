#ifndef __TreeAlphabet__
#define __TreeAlphabet__

#include <vector>
#include <iostream>
#include "sizebounds.h"


class TreeAlphabet
{	
public:
  typedef unsigned char SymbolType;
  typedef std::vector<unsigned char> StringType;
  typedef StringType *StringPtrType;
  typedef SymbolType *iterator;

private:
  static SymbolType m_theAlphabet[ALPHABET_CARD];
	
public:
  inline static int size(){return ALPHABET_CARD;}
  inline static int representationSize(){return ALPHABET_BITS;}//????
  inline static iterator begin(){return m_theAlphabet;}
  inline static iterator end(){return m_theAlphabet+ALPHABET_CARD;}
  inline static void printSymbol(std::ostream &out, const SymbolType &symbol) {out << symbol;};
  inline static int ordinal(SymbolType a) {return a;}
  inline static void init(){
    // xsm:changed int i to unsigned char i to avoid conversion issues
    for(unsigned char i=0;i<ALPHABET_CARD;i++)
      m_theAlphabet[i]=i;
  }
};

#endif
