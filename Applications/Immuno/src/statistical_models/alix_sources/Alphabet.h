#ifndef __ALPHABET
#define __ALPHABET
#include <math.h>
#include <iostream>
#include <stdlib.h>
#include "sizebounds.h"

using namespace std;

//class used to hold global variables that represent the alphabet used through the application
class alphabet{

  static int card;//cardinality of the alphabet
  static int nbits;//number of bits necessary to represent one symbol of the alphabet 

 public:
	void static init(){
		cerr<<"Initializing alphabet, size: "<<ALPHABET_CARD<<endl;
		cerr<<"Bits : "<<ALPHABET_BITS<<endl;
		if((ALPHABET_CARD<2)||(ALPHABET_CARD>256)){
			cerr<<"Wrong cardinality"<<endl;
			exit(10);
		}
		 if(ALPHABET_CARD>(1UL<<ALPHABET_BITS)){
			 cerr<<"ALPHABET_CARD>2^ALPHABET_BITS"<<endl;
			 cerr<<ALPHABET_CARD<<" "<<(1UL<<ALPHABET_BITS)<<endl;
			 exit(10);
		 }
		 alphabet::setCard(ALPHABET_CARD);
	 }
	 
	static void setCard(int _card){
    if(card!=-1){
      cerr<<"Cardinality already set. Can't be set twice."<<endl;
      exit(10);
    }
    card=_card;
    nbits=(int) (ceil(log((double)card)/log((double)2))+0.5);//+0.5 because we want to round
  }

  inline static int getCard(){
 /*   if(card==-1){
      cerr<<"Cardinality is not set."<<endl;
      exit(10);
    }*/
	  return card;
  }

  static int getNBits(){
    if(card==-1){
      cerr<<"Cardinality is not set."<<endl;
      exit(10);
    }

	  return nbits;
  }

  static int isSet(){
	  return (card!=-1);
  }

};



#endif
