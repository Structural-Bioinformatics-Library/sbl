#ifndef __pruningTree__
#define __pruningTree__
#include "platform.h"
#include "codingTree.h"
#include "cxtstring.h"
#include "arithmetic_codec.h"
#include "gsl/gsl_randist.h"
#include "gsl/gsl_rng.h"
#include "TreeAlphabet.h"
//#include "hash.h"

template <class Alphabet, class statsType = std::vector<countset> >
class pruningTree: public codingTree<Alphabet, APlusTree<Alphabet, codingTreeNodeType(Alphabet, typename APlusTree<Alphabet>::NodesType,int) > >
{
public:

  double buildOptimalTree(statsType &stats,typename statsType::iterator endIter);
  double buildOptimalTree2(cxthash &stats,cxtbitstring c,int * map, unsigned long long & numberOfNodesBeforePruning);//kludge, not very clean  //c is the implicit pattern in the hash table, we can't get it from there
  void getCounters(cxtstring cxtstr,cxtbitstring pattern,int * cset,int * map, unsigned minTotalCounters=0, set<unsigned long> * auxSetPtr=0 );
  unsigned getTreeDesc(typename APlusTree<Alphabet, codingTreeNodeType(Alphabet, typename APlusTree<Alphabet>::NodesType,int)>::NodePtrType rootPtr,Arithmetic_Codec * ac);
  void buildTreeFromDesc(typename APlusTree<Alphabet, codingTreeNodeType(Alphabet, typename APlusTree<Alphabet>::NodesType,int)>::NodePtrType rootPtr,Arithmetic_Codec * ac);
  void buildTreeFromDesc(Arithmetic_Codec * ac);
  //sym is dummy when countSet!=0
  void incrCounter(cxtstring cxtstr,cxtbitstring pattern,TreeAlphabet::SymbolType sym,int * map, int * cset=0);
  unsigned countLeaves(typename APlusTree<Alphabet, codingTreeNodeType(Alphabet, typename APlusTree<Alphabet>::NodesType, int)>::NodePtrType rootPtr){
    if(rootPtr){
      if(!rootPtr->getChild(*(Alphabet::begin())))
	return 1;
      else{
	unsigned acc=0;
	for (__CLASS Alphabet::iterator symIter = Alphabet::begin(); symIter != Alphabet::end(); symIter++ )
	  acc+=countLeaves(static_cast<typename APlusTree<Alphabet, codingTreeNodeType(Alphabet, typename APlusTree<Alphabet>::NodesType,int)>::NodePtrType>(rootPtr->getChild(*symIter)));
	return acc;
      }
    }
    else
      return 0;
  }

  unsigned countLeaves(){
    return countLeaves(this->m_root);
  }

  void printStates(typename APlusTree<Alphabet, codingTreeNodeType(Alphabet, typename APlusTree<Alphabet>::NodesType,int)>::NodePtrType rootPtr){
    if(rootPtr){
      if(!rootPtr->getChild(*(Alphabet::begin()))){
	vector<int> vec;
	vec.clear();

	while(rootPtr->getParent()){
	  int j=0;
	  for (__CLASS Alphabet::iterator symIter = Alphabet::begin(); symIter != Alphabet::end(); symIter++ ,j++)
	    if(rootPtr->getParent()->getChild(*symIter)==rootPtr)
	      vec.push_back(j);
	  rootPtr=static_cast<typename APlusTree<Alphabet, codingTreeNodeType(Alphabet, typename APlusTree<Alphabet>::NodesType,int)>::NodePtrType>(rootPtr->getParent());
	}

	//cout<<"String Length "<<vec.size()<<endl;
	for(long int i=vec.size()-1;i>=0;i--)
	  cout<<vec[i];
	cout<<endl;

      }else
	for (__CLASS Alphabet::iterator symIter = Alphabet::begin(); symIter != Alphabet::end(); symIter++ )
	  printStates(static_cast<typename APlusTree<Alphabet, codingTreeNodeType(Alphabet, typename APlusTree<Alphabet>::NodesType,int)>::NodePtrType>(rootPtr->getChild(*symIter)));
    }
  }

  void setRandomBinaryCounters(typename APlusTree<Alphabet, codingTreeNodeType(Alphabet, typename APlusTree<Alphabet>::NodesType,int)>::NodePtrType rootPtr,gsl_rng * r, double alpha, double beta);

  void buildEmptyCompleteTree(unsigned long numberOfStates);

  void buildTreeNoPruning(cxthash &stats,cxtbitstring c,int * map);

  void loadFromStats(cxthash &stats, cxtbitstring pattern, int * map );

  void buildRandomBinary(int maxheight,gsl_rng * r,double leafProb, double alpha, double beta ){
    this->clear();
    this->initEdgesBuffer();
    this->buildRandomBinaryAux(maxheight, 0,this->addLeaf(NULL, NULL, 0, 0),r,leafProb,alpha,beta );
  }


  double KTcodelength(typename APlusTree<Alphabet, codingTreeNodeType(Alphabet, typename APlusTree<Alphabet>::NodesType,int)>::NodePtrType rootPtr);

	

protected:  
  void buildRandomBinaryAux(int maxheight, int height,typename APlusTree<Alphabet, codingTreeNodeType(Alphabet, typename APlusTree<Alphabet>::NodesType,int)>::NodePtrType rootPtr,gsl_rng * r,double leafProb, double alpha, double beta  );


  void buildTree(statsType &stats,  typename APlusTree<Alphabet, codingTreeNodeType(Alphabet, typename APlusTree<Alphabet>::NodesType,int)>::NodePtrType rootPtr, typename statsType::iterator startIter, typename statsType::iterator endIter );

  unsigned long long buildTree2(cxthash &stats, typename APlusTree<Alphabet, codingTreeNodeType(Alphabet, typename APlusTree<Alphabet>::NodesType,int)>::NodePtrType rootPtr, cxtbitstring pattern, int * map );
};

//includes tree representation cost (that's why we add 1 for each node)
template <class Alphabet, class statsType >
double pruningTree<Alphabet, statsType>::KTcodelength(typename APlusTree<Alphabet, codingTreeNodeType(Alphabet, typename APlusTree<Alphabet>::NodesType,int)>::NodePtrType rootPtr){
  typename APlusTree<Alphabet, codingTreeNodeType(Alphabet, typename APlusTree<Alphabet>::NodesType,int)>::NodePtrType child;
  double acc=0;
  child=static_cast<typename APlusTree<Alphabet, codingTreeNodeType(Alphabet, typename APlusTree<Alphabet>::NodesType,int)>::NodePtrType>(rootPtr->getChild(0));
  if(child){//not a leaf
    for (__CLASS Alphabet::iterator symIter = Alphabet::begin(); symIter != Alphabet::end(); symIter++){
      child=static_cast<typename APlusTree<Alphabet, codingTreeNodeType(Alphabet, typename APlusTree<Alphabet>::NodesType,int)>::NodePtrType>(rootPtr->getChild(*symIter));
      acc+=KTcodelength(child);
    }
    return acc+1;
  }else{
    vector<int> stats(alphabet::getCard());
    for (__CLASS Alphabet::iterator symIter = Alphabet::begin(); symIter != Alphabet::end(); symIter++)
      stats[*symIter]=getCount(rootPtr,*symIter);	
    return KTEstimator(stats,alphabet::getCard())+1;
  }
}




template <class Alphabet, class statsType >
void pruningTree<Alphabet, statsType>::buildEmptyCompleteTree(unsigned long numberOfStates){
  vector<countset> v( numberOfStates );
  this->clear();
  this->initEdgesBuffer();
  buildTree(v, this->addLeaf(NULL, NULL, 0, 0), v.begin(), v.end());
}

template <class Alphabet, class statsType >
void pruningTree<Alphabet, statsType>::loadFromStats(cxthash &stats, cxtbitstring pattern, int * map ){
  for(ITERATOR iter=stats.begin();iter!=stats.end();++iter){
    int cset[ALPHABET_CARD];
    for(int i=0;i<ALPHABET_CARD;i++)
#ifndef _USE_STL_HASH_
      cset[i]=(*iter.second())[i];
    this->incrCounter(iter.first(),pattern,0,map,cset);//0 is dummy parameter
#else
    cset[i]=(*(iter->second))[i];
    this->incrCounter(iter->first,pattern,0,map,cset);//0 is dummy parameter
#endif
  }
}

template <class Alphabet, class statsType >
double pruningTree<Alphabet, statsType>::buildOptimalTree(statsType &stats,typename statsType::iterator endIter)//endIter added by Alix, for more flexibility
{
  this->clear();
  this->initEdgesBuffer();
  //	this->buildTree(stats, this->addLeaf(NULL, NULL, 0, 0), stats.begin(), stats.end());
  this->buildTree(stats, this->addLeaf(NULL, NULL, 0, 0), stats.begin(), endIter);
  return this->prune();
}

template <class Alphabet, class statsType >
double pruningTree<Alphabet, statsType>::buildOptimalTree2(cxthash &stats,cxtbitstring c,int * map,unsigned long long & numberOfNodesBeforePruning)//endIter added by Alix, for more flexibility
{
  this->clear();
  this->initEdgesBuffer();//this doesn't work if you want edges labeled with strings longer than 1

  //#define VERBOSETREE 
#ifdef VERBOSETREE
  cout<<"WEIGHT "<<c.count()<<' ';
  cout<<"NSTATES "<<stats.size()<<' ';
  timer tmr;
  tmr.reset();
#endif

  numberOfNodesBeforePruning=this->buildTree2(stats, this->addLeaf(NULL, NULL, 0, 0),c,map);

#ifdef VERBOSETREE
  cout<<"BUILDTIME "<<tmr.elapsed()<<' ';
	
  cout<<"Treedesclength "<<this->getTreeDesc(this->m_root,0)<<' ';
  cout<<"COUNTLEAVES "<<this->countLeaves(this->m_root)<<' ';
#endif
  ////DEBUG
  //	cout<<"SAVING TREE BEFORE PRUNING"<<endl;
  //this->saveGraph("beforepruning");
	
#ifdef VERBOSETREE
  tmr.reset();
#endif

  double aux=this->prune();

#ifdef VERBOSETREE
  cout<<"PRUNETIME "<<tmr.elapsed()<<' ';
#endif

  return aux;
}

template <class Alphabet, class statsType >
void pruningTree<Alphabet, statsType>::buildTreeNoPruning(cxthash &stats,cxtbitstring c,int * map)//endIter added by Alix, for more flexibility
{
  this->clear();
  this->initEdgesBuffer();//this doesn't work if you want edges labeled with strings longer than 1
  this->buildTree2(stats, this->addLeaf(NULL, NULL, 0, 0),c,map);

}

template <class Alphabet, class statsType >
void pruningTree<Alphabet, statsType>::buildRandomBinaryAux(int maxheight, int height,typename APlusTree<Alphabet, codingTreeNodeType(Alphabet, typename APlusTree<Alphabet>::NodesType,int)>::NodePtrType rootPtr,gsl_rng * r,double leafProb, double alpha, double beta ){
  //randomly decide if it is a leaf or internal
  double rndnum = gsl_rng_uniform(r);
  if((rndnum <=leafProb)||(height==maxheight)){//leaf
    int count0,count1;
    count0=gsl_ran_beta (r, alpha, beta)*INT_MAX;
    count1=INT_MAX-count0;

    //BINARY ONLY
    setCount(rootPtr,*(Alphabet::begin()),count0);
    setCount(rootPtr,*(Alphabet::begin()+1),count1);
  }else{
    //Recursively add subtrees
    for (int i=0; i < 2;  i++)
      buildRandomBinaryAux(maxheight,height+1,addLeaf(rootPtr,this->m_edgesBuffer, i, i), r, leafProb,alpha,beta );

  }

}


template <class Alphabet, class statsType >
void pruningTree<Alphabet, statsType>::buildTree(statsType &stats, typename APlusTree<Alphabet, codingTreeNodeType(Alphabet, typename APlusTree<Alphabet>::NodesType,int)>::NodePtrType rootPtr, typename statsType::iterator startIter, typename statsType::iterator endIter )
{
  int branchSize = (endIter - startIter) / Alphabet::size();
  if (branchSize == 0)
    {
      //If it is a leaf, init counters
      __CLASS Alphabet::iterator symIter;
      int i = 0;
      for (symIter = Alphabet::begin(); symIter != Alphabet::end(); symIter++, i++)
	setCount(rootPtr, *symIter, (*startIter)[i]);
    }
  else
    {
      //Recursively add subtrees
      __CLASS statsType::iterator iter1, iter2;
      int i = 0;
      for (iter1 = startIter; iter1 < endIter; iter1 = iter2, i++)
	buildTree(stats, addLeaf(rootPtr,this->m_edgesBuffer, i, i), iter1, iter2 = iter1 + branchSize );
    }

}

//version solo para estadisticas en mi tabla de hash
//aristas con un solo label: no importa lo que tenga el edgesBuffer uso solo el 0 y el 1 que aparentemente estan al principio del buffer

template <class Alphabet, class statsType >
unsigned long long pruningTree<Alphabet, statsType>::buildTree2(cxthash &stats, typename APlusTree<Alphabet, codingTreeNodeType(Alphabet, typename APlusTree<Alphabet>::NodesType,int)>::NodePtrType rootPtr, cxtbitstring pattern, int * map ){
  unsigned long numberOfNodes=0;
  cxtstring::maskB m;
  m.init2(pattern,map);//note that init2 according to the map
  cxtstring dummy;
  m.nextSymbol(dummy,1);//reset
  for(ITERATOR iter=stats.begin();iter!=stats.end();++iter){
    // int last_i=-1;
#ifndef _USE_STL_HASH_
    cxtstring c=iter.first();
#else
    cxtstring c=iter->first;
#endif
    int i=m.nextSymbol(c);//nextSymbol returns the next symbol to be considered
    typename APlusTree<Alphabet, codingTreeNodeType(Alphabet, typename APlusTree<Alphabet>::NodesType,int)>::NodePtrType presentNode=rootPtr;
    typename APlusTree<Alphabet, codingTreeNodeType(Alphabet, typename APlusTree<Alphabet>::NodesType,int)>::NodePtrType child;

    while (i!=-1){

      //we have to add a node only if it is not already present otherwise simply go there

      //DANGEROUS but should work, no checks are done in order to ensure that the type is correct
      child=static_cast<typename APlusTree<Alphabet, codingTreeNodeType(Alphabet, typename APlusTree<Alphabet>::NodesType,int)>::NodePtrType>(presentNode->getChild(i));
      if(child)
	presentNode=child;
      else{
	//tree must be full: every node has zero or ALPHABET_CARD children
	for (__CLASS Alphabet::iterator symIter = Alphabet::begin(); symIter != Alphabet::end(); symIter++)
	  if(*symIter!=i){
	    this->addLeaf(presentNode ,this->m_edgesBuffer, *symIter,*symIter);    
	    numberOfNodes++;
	  }

	presentNode=this->addLeaf(presentNode ,this->m_edgesBuffer, i,i); 

	//cerr<<"SIZEOF *presentNode "<<sizeof(*presentNode)<<endl;

	numberOfNodes++;
      }
      i=m.nextSymbol(c);//get next position to be considered

    }

    //now put the statistics in the leaf
    __CLASS Alphabet::iterator symIter;
    int j = 0;
    for (symIter = Alphabet::begin(); symIter != Alphabet::end(); symIter++, j++){
#ifndef _USE_STL_HASH_
      this->setCount(presentNode, *symIter, this->getCount(presentNode,*symIter)+(*(iter.second()))[j]); //if this leave already exists, then its counters should be zero, then we overwrite
#else
      this->setCount(presentNode, *symIter, this->getCount(presentNode,*symIter)+(*(iter->second))[j]); //if this leave already exists, then its counters should be zero, then we overwrite
#endif
    }
    /*
    //the tree must be full, so we need to add another leave if it is not already present 
    //if the context corresponding to this leave ocurred and is later processed, then the counters will be overwritten
    typename APlusTree<Alphabet, codingTreeNodeType(Alphabet, typename APlusTree<Alphabet>::NodesType,int)>::NodePtrType parentNode=getParent(presentNode);

    if(parentNode){//if we are considering the all-zero pattern this should be false
    j = 0;
    for (symIter = Alphabet::begin(); symIter != Alphabet::end(); symIter++, j++)
    if(j!=last_i){
    child=static_cast<typename APlusTree<Alphabet, codingTreeNodeType(Alphabet, typename APlusTree<Alphabet>::NodesType,int)>::NodePtrType>(parentNode->getChild(j));
    if(!child){//otherwise nothing to do, the leave already exists
    presentNode=addLeaf(parentNode ,this->m_edgesBuffer, j, j);     
    for (__CLASS Alphabet::iterator symIter2 = Alphabet::begin(); symIter2 != Alphabet::end(); symIter2++)
    setCount(presentNode, *symIter2,0 );//we set all the counts to 0 
    }
    }
    }
    //std::cout<<(*this);
    //cout.flush();


    */


  }
  return numberOfNodes;
}

template <class Alphabet, class statsType >
unsigned pruningTree<Alphabet, statsType>::getTreeDesc(typename APlusTree<Alphabet, codingTreeNodeType(Alphabet, typename APlusTree<Alphabet>::NodesType,int)>::NodePtrType rootPtr,Arithmetic_Codec * ac){
  if(rootPtr){
    if(!rootPtr->getChild(*(Alphabet::begin()))){
      if(ac)	
	ac->put_bit(0);
      return 1;
    }else{
      if(ac)
	ac->put_bit(1);
      unsigned acc=1;
      for (__CLASS Alphabet::iterator symIter = Alphabet::begin(); symIter != Alphabet::end(); symIter++ )
	acc+=getTreeDesc(static_cast<typename APlusTree<Alphabet, codingTreeNodeType(Alphabet, typename APlusTree<Alphabet>::NodesType,int)>::NodePtrType>(rootPtr->getChild(*symIter)),ac);
      return acc;		
    }
  }
}


template <class Alphabet, class statsType >
void pruningTree<Alphabet, statsType>::buildTreeFromDesc(Arithmetic_Codec * ac){
  this->clear();
  this->initEdgesBuffer();//this doesn't work if you want edges labeled with strings longer than 1
  this->buildTreeFromDesc(this->addLeaf(NULL, NULL, 0, 0),ac);
}

template <class Alphabet, class statsType >
void pruningTree<Alphabet, statsType>::buildTreeFromDesc(typename APlusTree<Alphabet, codingTreeNodeType(Alphabet, typename APlusTree<Alphabet>::NodesType,int)>::NodePtrType rootPtr,Arithmetic_Codec * ac){
  unsigned bit=ac->get_bit();
  /*if(!m_root){//empty tree, add a root
    addLeaf(rootPtr ,this->m_edgesBuffer, 0,0);
    rootPtr=this->getRoot();
    }*/if(bit)
    for (__CLASS Alphabet::iterator symIter = Alphabet::begin(); symIter != Alphabet::end(); symIter++)
      buildTreeFromDesc(	addLeaf(rootPtr ,this->m_edgesBuffer, *symIter,*symIter),ac);      
}	



template <class Alphabet, class statsType >
void pruningTree<Alphabet, statsType>::getCounters(cxtstring cxtstr,cxtbitstring pattern,int * cset,int * map, unsigned minTotalCounters, set<unsigned long> * auxSetPtr){
  cxtstring::maskB m;
  m.init2(pattern,map);//note that init2 takes into account to the map
  cxtstring dummy;
  m.nextSymbol(dummy,1);//reset

  typename APlusTree<Alphabet, codingTreeNodeType(Alphabet, typename APlusTree<Alphabet>::NodesType,int)>::NodePtrType presentNode=this->m_root;
  typename APlusTree<Alphabet, codingTreeNodeType(Alphabet, typename APlusTree<Alphabet>::NodesType,int)>::NodePtrType child;

  int i=m.nextSymbol(cxtstr);
  int leafReached=0;
  while ((i!=-1)&&!leafReached){
    child=static_cast<typename APlusTree<Alphabet, codingTreeNodeType(Alphabet, typename APlusTree<Alphabet>::NodesType,int)>::NodePtrType>(presentNode->getChild(i));
    if(child){
      presentNode=child;
      i=m.nextSymbol(cxtstr);//get next position to be considered
    }else
      leafReached=1;
  }
  if(leafReached||(i==-1)){
		
    int j=0;
    unsigned total=0;
    for (__CLASS Alphabet::iterator symIter = Alphabet::begin(); symIter != Alphabet::end(); symIter++, j++){
      cset[j]= getCount(presentNode,*symIter);
      total+=cset[j];
			
      //cout<<getCount(presentNode,*symIter)<<endl;
    }

    while((total<minTotalCounters)&&(presentNode!=this->m_root)){
      presentNode=static_cast<typename APlusTree<Alphabet, codingTreeNodeType(Alphabet, typename APlusTree<Alphabet>::NodesType,int)>::NodePtrType>(presentNode->getParent());
      total=0;
      // xsm changed j to k to aovid shadowing 
      int k=0;
      for (__CLASS Alphabet::iterator symIter = Alphabet::begin(); symIter != Alphabet::end(); symIter++, k++){
	cset[k]= getCount(presentNode,*symIter);
	total+=cset[k];
      }

    }
    if(auxSetPtr){
      //cerr<<"inserting "<<(unsigned long) presentNode<<endl;		
      auxSetPtr->insert((unsigned long) presentNode);
    }
  }    




}


template <class Alphabet, class statsType >
void pruningTree<Alphabet, statsType>::setRandomBinaryCounters(typename APlusTree<Alphabet, codingTreeNodeType(Alphabet, typename APlusTree<Alphabet>::NodesType,int)>::NodePtrType rootPtr,gsl_rng * r, double alpha, double beta){
  if(rootPtr){
    if(!rootPtr->getChild(*(Alphabet::begin()))){
      //leaf
      int count0,count1;
      count0=gsl_ran_beta (r, alpha, beta)*INT_MAX;
      count1=INT_MAX-count0;

      //BINARY ONLY
      //cerr<<"Set count0 to "<<count0<<endl;
      //cerr<<"Set count1 to "<<count1<<endl;

      setCount(rootPtr,*(Alphabet::begin()),count0);
      setCount(rootPtr,*(Alphabet::begin()+1),count1);

    }else{
      for (__CLASS Alphabet::iterator symIter = Alphabet::begin(); symIter != Alphabet::end(); symIter++ )
	setRandomBinaryCounters(static_cast<typename APlusTree<Alphabet, codingTreeNodeType(Alphabet, typename APlusTree<Alphabet>::NodesType,int)>::NodePtrType>(rootPtr->getChild(*symIter)),r,alpha,beta);
    }
  }
}


template <class Alphabet, class statsType >
void pruningTree<Alphabet, statsType>::incrCounter(cxtstring cxtstr,cxtbitstring pattern,TreeAlphabet::SymbolType sym,int * map, int * cset ){
  cxtstring::maskB m;
  m.init2(pattern,map);//note that init2 takes into account to the map
  cxtstring dummy;
  m.nextSymbol(dummy,1);//reset

  typename APlusTree<Alphabet, codingTreeNodeType(Alphabet, typename APlusTree<Alphabet>::NodesType,int)>::NodePtrType presentNode=this->m_root;
  typename APlusTree<Alphabet, codingTreeNodeType(Alphabet, typename APlusTree<Alphabet>::NodesType,int)>::NodePtrType child;

  //memoryless, increase root
  if(!cset)//se puede usar cset para incrementar varios contadores a la vez y en ese caso sym es dummy, sino se suma 1 al contador correspondiente a sym
    setCount(presentNode,sym,getCount(presentNode,sym)+1);
  else{
    __CLASS Alphabet::iterator symIter;
    int j=0;
    for (symIter = Alphabet::begin(); symIter != Alphabet::end(); symIter++, j++)
      setCount(presentNode, *symIter, getCount(presentNode,*symIter)+cset[j]); 
  }

  int i=m.nextSymbol(cxtstr);
  int leafReached=0;
  while ((i!=-1)&&!leafReached){
    child=static_cast<typename APlusTree<Alphabet, codingTreeNodeType(Alphabet, typename APlusTree<Alphabet>::NodesType,int)>::NodePtrType>(presentNode->getChild(i));
    if(child){
      presentNode=child;
      i=m.nextSymbol(cxtstr);//get next position to be considered
    }else
      leafReached=1;


    if(!leafReached){//if it is a leaf, we have already increased counters
      if(!cset)
	setCount(presentNode,sym,getCount(presentNode,sym)+1);
      else{
	__CLASS Alphabet::iterator symIter;
	int j=0;
	for (symIter = Alphabet::begin(); symIter != Alphabet::end(); symIter++, j++)
	  setCount(presentNode, *symIter, getCount(presentNode,*symIter)+cset[j]); 
      }
    }
  }

}

#endif
