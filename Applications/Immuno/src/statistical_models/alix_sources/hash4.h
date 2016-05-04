#ifndef _HASH4_
#define _HASH4_

#include "cxtstring.h"
//#include "countset.h"
//#include "pstdint.h"
//#include <crtdbg.h>
#include "fastHash.h"

extern "C" {
#include  "hashf.h"
#include "fnv.h"

}

template <class DATA_TYPE>
class alpair{
public:
  cxtstring key; 
  DATA_TYPE datum;

};


template <class DATA_TYPE>
class hash_table;

template <class DATA_TYPE>
class aliterator{
  unsigned long arr_pos; //position in the array
  hash_table<DATA_TYPE> * ht; //hash table being iterated

public:

  aliterator(){
    arr_pos=0;
    ht=NULL;
  }

  aliterator(unsigned long arr_Pos, hash_table<DATA_TYPE> * HT){
    arr_pos=arr_Pos;
    ht=HT;
  }

  void init(unsigned long arr_Pos, hash_table<DATA_TYPE> * HT){
    arr_pos=arr_Pos;
    ht=HT;
  }

  int operator==(aliterator<DATA_TYPE> it){
    return (arr_pos== it.arr_pos)&&(ht==it.ht);
  }

  int operator!=(aliterator<DATA_TYPE> it){
    return !(it==*this);
  }

  cxtstring& first();

  DATA_TYPE * second();

  void operator++();

};

template <class DATA_TYPE>
class hash_table {
  friend class aliterator<DATA_TYPE>;

  class alpair2{
  public:
    //	cxtstring key; 
    unsigned long index;
    bool erased;
  };

  alpair<DATA_TYPE> * table;//table where the counters are
  unsigned long tableSize;//actual size of the table
  unsigned long nextFreePosition;//number of elements in this table 

  unsigned long arr_size;//access size, should be equal to tableSize
  unsigned long log2size;
  alpair2 * arr; //access

  int block_siz_in_bytes;
  int block_siz_in_chars;
  int AUX_SIZ;
  char * AUX;

  unsigned long collisions;
  unsigned long max_trials;

  /*unsigned long hash(cxtstring key){
    return key.xorWords()&((1UL<<log2size) - 1);
    }*/

  /* same collision rate as superfastHash but SLOW
     unsigned long hash(cxtstring &_key){
     for(int i=0;i<alphabet::getNBits();i++){
     memcpy(AUX+i*(block_siz_in_chars), _key.arr[i].bits,block_siz_in_bytes);
     //_ASSERTE(_CrtCheckMemory());
     }

     Fnv32_t hash_val = fnv_32_buf(AUX, AUX_SIZ*sizeof(char), FNV1_32_INIT);

     return hash_val&((1UL<<log2size) - 1);

     }
  */


  unsigned long hash(const cxtstring &_key){
    for(int i=0;i<alphabet::getNBits();i++){
      memcpy(AUX+i*(block_siz_in_chars), _key.arr[i].bits,block_siz_in_bytes);
      //_ASSERTE(_CrtCheckMemory());
    }

#ifdef _DEBUG
    cxtstring c(AUX,block_siz_in_chars,block_siz_in_bytes);
    if(!(c==_key)){
      cerr<<"Wrong conversion "<<endl;
      exit(10);
    }

#endif

    return SuperFastHash(AUX, AUX_SIZ)&((1UL<<log2size) - 1);
  }

public:

  hash_table(){
    arr=0;
    table=0;
    AUX=0;
    collisions=0;
    max_trials=0;
  }

  void init(unsigned long expect_elems, double factor){//initializes table

    collisions=0;

    block_siz_in_bytes=cxtbitstring::getSZW()*sizeof(unsigned long);
    block_siz_in_chars=block_siz_in_bytes/sizeof(char);
    AUX_SIZ=block_siz_in_chars*alphabet::getNBits();
    if(!AUX)
      AUX=new char[AUX_SIZ];

    //power of 2 size should work with quadratic
    // http://comjnl.oxfordjournals.org/cgi/content/abstract/15/4/314
    // http://en.wikipedia.org/wiki/Quadratic_probing

    expect_elems*=factor;
    unsigned long i;
    for(i=0;(1<<i)<expect_elems;i++);
    expect_elems=1<<i;
    log2size=i;

    tableSize=arr_size=expect_elems;
    cout << "Hash table size: "<< tableSize << endl;
    if(tableSize>0){
      table=new alpair<DATA_TYPE>[tableSize];
    }
    if(arr_size>0)
      arr=new alpair2 [arr_size];
    // xsm removed shadowing "unsigned long" i
    for(i=0;i<arr_size;i++)
      arr[i].erased=true;

    nextFreePosition=0;
  }



  hash_table(unsigned long expect_elems, double factor){//constructs a table
    init(expect_elems, factor);
  }


  ~hash_table(){//destructs everything inside the table and the table itself
    if(table)
      delete [] table;
    if(arr)
      delete [] arr;
    if(AUX)
      delete [] AUX;

  }

  void clear(int complete=0){
    nextFreePosition=0;//no need to reset the counters, they will be overwritten
    collisions=0;
    max_trials=0;

    if(complete){
      if(table)
	delete [] table;
      if(arr)
	delete [] arr;
      if(AUX)
	delete [] AUX;
    }else
      for(unsigned long i=0 ; i<arr_size ; i++){
	arr[i].erased=true;			
      }
  }

  long size(){
    return nextFreePosition;
  }

  unsigned long getTableSize(){
    return tableSize ;
  }

  unsigned long getArrSize(){
    return arr_size;
  }

  double collisionRate(){
    return collisions/(double)nextFreePosition;
  }

  unsigned long getMaxTrials(){
    return max_trials;
  }

  double loadFactor(){
    return nextFreePosition/(double)arr_size;
  }


  //quadratic hashing
  void insert( alpair<DATA_TYPE> & element ){//tries to insert the element, returns 0 if successful, 1 if there was an element with the same key

    //procedure insert( key : typekey; var r : dataarray ); 
    unsigned long i, inc;
    i = hash( element.key );
    inc = 1;
#ifdef _DEBUG
    if(!arr[i].erased )
      collisions++;
#endif


    unsigned long trials=1;
    while ((inc<arr_size) && !arr[i].erased ){
      trials++;
#ifdef _DEBUG
      if(table[arr[i].index].key == element.key){
	cerr<<"Element already present"<<endl;
	exit(10);
      }
#endif
      //i = (i+inc+1) &((1UL<<log2size) - 1); //the same as % arrsize
      //inc = inc + 2;
      i = (i+inc) &((1UL<<log2size) - 1); //the same as % arrsize
      inc = inc + 1;
    }
    if(trials>max_trials)
      max_trials=trials;
    if (arr[i].erased){
      arr[i].erased=false;
      arr[i].index=nextFreePosition;
      table[nextFreePosition]=element;
      nextFreePosition++;


    }else{
      cerr<<"table full"<<endl;
      exit(10);
    }
  }




  aliterator<DATA_TYPE> find(const cxtstring & key){//returns an iterator pointing to the searched pair if present, otherwise returns an end iterator
    aliterator<DATA_TYPE> ret;

    unsigned long i,inc;
    i=hash( key);
#ifdef _DEBUG
    if(i>=arr_size)
      cerr<<"something's wrong"<<endl;
#endif

    inc = 1;

    while(!arr[i].erased && !(table[arr[i].index].key==key)){
      //i = (i+inc+1) &((1UL<<log2size) - 1); //the same as % arrsize
      //inc = inc + 2;
      i = (i+inc) &((1UL<<log2size) - 1); //the same as % arrsize
      inc = inc + 1;
    }

    if(!arr[i].erased)// element found
      ret.init(arr[i].index,this);
    else //end iterator
      ret.init(nextFreePosition,this);

    return ret;
  }


  aliterator<DATA_TYPE> begin(){ //returns an iterator pointing to the first element of the table
    aliterator<DATA_TYPE> ret(0,this);
    return ret;
  }

  aliterator<DATA_TYPE> end(){ //returns a iterator representing the end (NULL)
    aliterator<DATA_TYPE> ret(nextFreePosition,this);
    return ret;
  }
};

template <class DATA_TYPE>
cxtstring& aliterator<DATA_TYPE>::first(){
  return ht->table[arr_pos].key;
}

template <class DATA_TYPE>
DATA_TYPE * aliterator<DATA_TYPE>::second(){
  return &(ht->table[arr_pos].datum);
}

template <class DATA_TYPE>
void aliterator<DATA_TYPE>::operator ++(){
  if(arr_pos<ht->nextFreePosition)//not an end iterator
    arr_pos++;
}



#endif
