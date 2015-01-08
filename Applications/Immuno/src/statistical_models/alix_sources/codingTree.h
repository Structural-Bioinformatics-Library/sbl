#ifndef __codingTree__
#define __codingTree__

#include "gsl/gsl_sf_gamma.h"
#include "gsl/gsl_math.h"
#include "APlusTree.h"
#include <math.h>
#include "alphabetVector.h"
#include "platform.h"

#include "cxtbitstring.h"

#include <sstream>

#include <fstream>


#ifdef SAVE_MEMORY
#define codingTreeNodeType(Alphabet, TBase) TBase
#else
#define codingTreeNodeType(Alphabet, TBase, countType) codingTreeNode<Alphabet, TBase, countType >

#define SAVE_TREE

template <class Alphabet, class TBase = class APlusTree<Alphabet>::NodesType, class countType=int>//= sfxTree<Alphabet>::NodesType>
class codingTreeNode: public TBase
{
public:
  typedef codingTreeNode *Pointer;

  //	typedef int countType;
  typedef alphabetVector<Alphabet,countType> SymbolCounterLookUpType;
  typedef Alphabet AlphabetType;

private:
  SymbolCounterLookUpType m_symbolCounts, m_TransientCounts;
public:
  codingTreeNode(Pointer parent): TBase(parent){}
  SymbolCounterLookUpType & getPermanentCounts() {return m_symbolCounts;}
  SymbolCounterLookUpType & getTransientCounts() {return m_TransientCounts;}
};

#endif

template <class Alphabet, class TBase = class APlusTree<Alphabet>, class countType=int, class NodeType = codingTreeNodeType(Alphabet, typename TBase::NodesType, countType) >//sfxTree<Alphabet, codingTreeNodeType(Alphabet, sfxTree<Alphabet>::NodesType) >, class NodeType = codingTreeNodeType(Alphabet, typename TBase::NodesType) >
class codingTree: public TBase
{
public:
  typedef countType counterType;

  typedef typename TBase::NodeSymbolPair NodeSymbolPair;
  typedef typename TBase::SymbolType SymbolType;
  typedef typename TBase::NodePtrType NodePtrType;
  typedef typename TBase::StringPtrType StringPtrType;
protected:

  typedef alphabetVector<Alphabet,countType> SymbolCounterLookUpType;
  typedef HashMapType(NodeSymbolPair, countType) CounterLookUpType;
	
#ifdef SAVE_MEMORY
  CounterLookUpType m_symbolCounts, m_TransientCounts;
#endif

  void saveGraph(FILE *nodesfp, FILE *edgesfp, NodePtrType node);

  //Auxiliary method used by prune.
  double pruneAux(NodePtrType node, SymbolCounterLookUpType &counters);

  //Auxiliary methods used by counter managers.
  inline countType getCountAux(CounterLookUpType &counters, NodePtrType node, SymbolType symbol);
  inline void setCountAux(CounterLookUpType &counters, NodePtrType node, SymbolType symbol, countType count);
  inline countType addCountAux(CounterLookUpType &counters, NodePtrType node, SymbolType symbol, countType count);

  inline countType totalSum(SymbolCounterLookUpType &counters);

public:

  /* These methods manage symbol countings per state*/
  /* Each node u has |A| associated counters, one per symbol*/
  /* Each conter counts how many times a symbol was seen in permanent state u */
  inline countType getCount(NodePtrType node, SymbolType symbol);
  inline void setCount(NodePtrType node, SymbolType symbol, countType count);
  //returns the value after increment.
  inline countType addCount(NodePtrType node, SymbolType symbol, countType count);

  /* These methods manage symbol countings per transient state */
  /* Each node u has |A| associated counters, one per symbol*/
  /* Each conter counts how many times a symbol was seen in */
  /* a transient state of the form uv, where v /in A* and uvw is a child of u*/
  inline countType getTransientCount(NodePtrType node, SymbolType symbol);
  inline void setTransientCount(NodePtrType node, SymbolType symbol, countType count);
  //returns the value after increment.
  inline countType addTransientCount(NodePtrType node, SymbolType symbol, countType count);

  void resetCounters();
  void resetCounters(NodePtrType subtreeRoot);

  //This method assumes that counters for every node were intialized 
  //counting how many times a symbol occurred with the node as the current state
  //Notice that this also aplies to transient states.
  //returns the coding cost of the given subtree.
  double prune();

  void saveGraph(const char *fileName);

  //added by alix
  //saves the context template, the tree structure and the counters, i.e. the full WLSTM
  void saveTree(char *fileName,const cxtbitstring & cxb);
  void saveTree(ofstream & ofs,NodePtrType node);
  //loads the model saved by saveTree
  void loadTree(char *fileName, cxtbitstring & cxb);
  void loadTree(ifstream & ifs,NodePtrType node);
	
	

protected:
#ifdef SAVE_TREE
  FILE *nodesfp, *edgesfp;
#endif
};


template <class Alphabet, class TBase, class countType, class NodeType  >
typename codingTree<Alphabet, TBase, countType, NodeType>::counterType codingTree<Alphabet, TBase, countType, NodeType>::getCountAux(CounterLookUpType &counters, NodePtrType node, SymbolType symbol)
{
  NodeSymbolPair keyPair(node, symbol);
  __CLASS CounterLookUpType::iterator iter = counters.find(keyPair);
  return (iter != counters.end())? iter->second : 0;
}

template <class Alphabet, class TBase, class countType, class NodeType  >
void codingTree<Alphabet, TBase, countType, NodeType>::setCountAux(CounterLookUpType &counters, NodePtrType node, SymbolType symbol, countType count)
{
  NodeSymbolPair keyPair(node, symbol);
  __CLASS CounterLookUpType::iterator iter = counters.find(keyPair);
  if (iter != counters.end())
    iter->second = count;
  else
    {
      __CLASS CounterLookUpType::value_type valuePair(keyPair, count);
      counters.insert(valuePair);
    }
}

template <class Alphabet, class TBase, class countType, class NodeType  >
typename codingTree<Alphabet, TBase, countType, NodeType>::counterType codingTree<Alphabet, TBase, countType, NodeType>::addCountAux(CounterLookUpType &counters, NodePtrType node, SymbolType symbol, countType count)
{
  NodeSymbolPair keyPair(node, symbol);
  __CLASS CounterLookUpType::iterator iter = counters.find(keyPair);
  if (iter != counters.end())
    return (iter->second) += count;
  else
    {
      __CLASS CounterLookUpType::value_type valuePair(keyPair, count);
      counters.insert(valuePair);
      return count;
    }
}

template <class Alphabet, class TBase, class countType, class NodeType  >
typename codingTree<Alphabet, TBase, countType, NodeType>::counterType codingTree<Alphabet, TBase, countType, NodeType>::totalSum(SymbolCounterLookUpType &counters)
{
  class SymbolCounterLookUpType::iterator iter = counters.begin();
  countType counter = 0;
  for (; iter != counters.end(); iter++)
    counter += iter->second;
  return counter;
}

template <class Alphabet, class TBase, class countType, class NodeType  >
typename codingTree<Alphabet, TBase, countType, NodeType>::counterType codingTree<Alphabet, TBase, countType, NodeType>::getCount(NodePtrType node, SymbolType symbol)
{
#ifdef SAVE_MEMORY
  return getCountAux(m_symbolCounts, node, symbol);
#else
  return node->getPermanentCounts()[symbol];
#endif
}

template <class Alphabet, class TBase, class countType, class NodeType  >
void codingTree<Alphabet, TBase, countType, NodeType>::setCount(NodePtrType node, SymbolType symbol, countType count)
{
#ifdef SAVE_MEMORY
  setCountAux(m_symbolCounts, node, symbol, count);
#else
  node->getPermanentCounts()[symbol] = count;
#endif
}

template <class Alphabet, class TBase, class countType, class NodeType  >
typename codingTree<Alphabet, TBase, countType, NodeType>::counterType codingTree<Alphabet, TBase, countType, NodeType>::addCount(NodePtrType node, SymbolType symbol, countType count)
{
#ifdef SAVE_MEMORY
  return addCountAux(m_symbolCounts, node, symbol, count);
#else
  return node->getPermanentCounts()[symbol] += count;
#endif
}

template <class Alphabet, class TBase, class countType, class NodeType  >
typename codingTree<Alphabet, TBase, countType, NodeType>::counterType codingTree<Alphabet, TBase, countType, NodeType>::getTransientCount(NodePtrType node, SymbolType symbol)
{
#ifdef SAVE_MEMORY
  return getCountAux(m_TransientCounts, node, symbol);
#else
  return node->getTransientCounts()[symbol];
#endif
}

template <class Alphabet, class TBase, class countType, class NodeType  >
void codingTree<Alphabet, TBase, countType, NodeType>::setTransientCount(NodePtrType node, SymbolType symbol, countType count)
{
#ifdef SAVE_MEMORY
  setCountAux(m_TransientCounts, node, symbol, count);
#else
  node->getTransientCounts()[symbol] = count;
#endif
}

template <class Alphabet, class TBase, class countType, class NodeType  >
typename codingTree<Alphabet, TBase, countType, NodeType>::counterType codingTree<Alphabet, TBase, countType, NodeType>::addTransientCount(NodePtrType node, SymbolType symbol, countType count)
{
#ifdef SAVE_MEMORY
  return addCountAux(m_TransientCounts, node, symbol, count);
#else
  return node->getTransientCounts()[symbol] += count;
#endif
}

template <class Alphabet, class TBase, class countType, class NodeType  >
void codingTree<Alphabet, TBase, countType, NodeType>::resetCounters()
{
#ifdef SAVE_MEMORY
  m_symbolCounts.clear();
  m_TransientCounts.clear();
#else
  resetCounters(this->getRoot());
#endif
}

template <class Alphabet, class TBase, class countType, class NodeType  >
void codingTree<Alphabet, TBase, countType, NodeType>::resetCounters(NodePtrType subtreeRoot)
{
  if (!subtreeRoot) 
    return;

  __CLASS Alphabet::iterator symbolIter = Alphabet::begin();
  for(; symbolIter != Alphabet::end(); symbolIter++)
    {
      setCount(subtreeRoot, *symbolIter, 0);
      setTransientCount(subtreeRoot, *symbolIter, 0);

      resetCounters(getChild(subtreeRoot, *symbolIter));
    }
}


template <class Alphabet, class VectorType>
double KTEstimator(VectorType v, int alpha)
{
  double alpha_2 = (double)alpha / 2.0;
  double value = 0;
  double total = 0;
  int occuring = 0;
	
  //Sum Log[ Gamma ( n_sa(x) + 1/2) ]
  __CLASS Alphabet::iterator symbolIter = Alphabet::begin();
  for(; symbolIter != Alphabet::end(); symbolIter++)
    {
      total += v[*symbolIter];
      if (v[*symbolIter] > 0)
	{
	  occuring++;
	  //value -= gsl_sf_lngamma(v[*symbolIter] + 0.5);
	  value -= lgamma(v[*symbolIter] + 0.5);
	}
    }
  //Add Log[ Gamma(1/2)] for non occuring symbols
  value -= (alpha-occuring) * 0.5 * M_LNPI;

  //value -=  gsl_sf_lngamma(alpha_2);
  value -=  lgamma(alpha_2);  
	
  //value += gsl_sf_lngamma(total + alpha_2) + alpha_2 * M_LNPI;
  value += lgamma(total + alpha_2) + alpha_2 * M_LNPI;
        
  return value / M_LN2;
}

static double logAlpha;

template <class Alphabet, class TBase, class countType, class NodeType  >
double codingTree<Alphabet, TBase, countType, NodeType>::pruneAux(NodePtrType node, SymbolCounterLookUpType &counters)
{
  SymbolCounterLookUpType localCounters;

  //Cost of keeping this node as internal
  double internalCost = (node->getEdgeLength() - 1) * Alphabet::size();
  __CLASS Alphabet::iterator symbolIter = Alphabet::begin();
  int NumberOfChildren = 0;
  for(; symbolIter != Alphabet::end(); symbolIter++)
    {
      countType countS = getCount(node, *symbolIter);
      countType countT = getTransientCount(node, *symbolIter);
      internalCost += countT * logAlpha;
      localCounters[*symbolIter] += countS + countT;
      NodePtrType child = this->getChild(node, *symbolIter);
      if (child)
	{
	  internalCost += pruneAux(child, localCounters);
	  NumberOfChildren++;
	}
    }
	
  if (NumberOfChildren > 0) internalCost += Alphabet::size() - NumberOfChildren;

  //Update callers counters
  countType leafCount = 0;
  for(symbolIter = Alphabet::begin(); symbolIter != Alphabet::end(); symbolIter++)
    {
      counters[*symbolIter] += localCounters[*symbolIter];
      leafCount += localCounters[*symbolIter];
    }
	
	
  double leafCost = leafCount > 1? KTEstimator<Alphabet, SymbolCounterLookUpType>(localCounters, Alphabet::size()) : (leafCount == 1? logAlpha :0);

#ifdef SAVE_TREE
  {
    typename Alphabet::StringType s;
    int from, to, i;
    NodePtrType nodeaux;


    /*
      for (nodeaux = node; nodeaux != getRoot(); nodeaux = getParent(nodeaux))
      {
      Alphabet::StringPtrType edge = nodeaux->getEdgeLabel(from, to);
      for (i = to; i >= from; i--)
      s.push_back((*edge)[i]);
      }
      if (s.size()==0)
      fprintf(nodesfp, "\nroot");
      else
      {
      fprintf(nodesfp, "\n");
      fprintf(edgesfp, "\n");
      for (i = s.size()-1; i >= 0; i--)
      {
      fprintf(nodesfp, "%0d", (int)(s[i]?1:0));
      fprintf(edgesfp, "%0d", (int)(s[i]?1:0));
      }
      if (nodeaux = getParent(node))
      {
      int dif = node->getRootDistance() - nodeaux->getRootDistance();
      fprintf(edgesfp, "-");
      for (i = s.size()-1 - dif; i >= 0; i--)
      fprintf(edgesfp, "%0d", (int)(s[i]?1:0));
      }
      else
      fprintf(edgesfp, "-root");
      }
    */


    if (node->getRootDistance() < 50)
      {
	fprintf(nodesfp, "\n%0lu,%0d", (uintptr_t)node, node->getRootDistance());
	// xsm: changed symbolIter to lsymbolIter to prevent shadowing.
	for(typename Alphabet::iterator lsymbolIter = Alphabet::begin(); lsymbolIter != Alphabet::end(); lsymbolIter++)
	  {
	    fprintf(nodesfp, ",%0d", (int)localCounters[*lsymbolIter] );
	  }
	fprintf(nodesfp, ",%0.2f,%0.2f", (float)leafCost, (float)internalCost );

	if ((nodeaux = this->getParent(node)))
	  {
	    fprintf(edgesfp, "\n%0lu,%0lu,", (uintptr_t)node, (uintptr_t)nodeaux);
	    typename Alphabet::StringPtrType edge = node->getEdgeLabel(from, to);
	    if (to-from+1 <= 256)
	      for (i = from; i <= to; i++)
		fprintf(edgesfp, "%0d", (int)((*edge)[i]?1:0));
	    else
	      fprintf(edgesfp, "INF");
	  }
      }
  }
#endif 

  if (leafCost < internalCost || NumberOfChildren == 0 || leafCount <= 1)
    {
		
      this->deleteChildrenSubTrees(node);

      //shorten edge
      int stringFrom, stringTo;
      StringPtrType s = node->getEdgeLabel(stringFrom, stringTo);
      node->setEdgeLabel(s, stringFrom, stringFrom);
      node->setRootDistance(node->getRootDistance() - (stringTo-stringFrom));
		
      return leafCost + 1;
    }
  else 
    return internalCost + 1;
}

template <class Alphabet, class TBase, class countType, class NodeType  >
double codingTree<Alphabet, TBase, countType, NodeType>::prune()
{
  SymbolCounterLookUpType counters;
  logAlpha = log((double)Alphabet::size()) / log(2.0);

#ifdef SAVE_TREE
  nodesfp = fopen("treeNodes.txt", "wt");
  edgesfp = fopen("treeEdges.txt", "wt");

  fprintf(nodesfp, "nodedef> name VARCHAR(32), depth INT, zeros INT, ones INT, leafCost DOUBLE, internalCost DOUBLE");
  fprintf(edgesfp, "\nedgedef> n1 VARCHAR(32), n2 VARCHAR(32), label VARCHAR(256)");
#endif

  double res = pruneAux(this->getRoot(), counters);

#ifdef SAVE_TREE
  fclose(nodesfp);
  fclose(edgesfp);
#endif

  return res;
}


template <class Alphabet, class TBase, class countType, class NodeType  >
void codingTree<Alphabet, TBase, countType, NodeType>::saveGraph(const char *fileName)
{
  cout<<"SAVING GRAPH"<<endl;
  char s[512];
  sprintf(s, "%s_nodes.txt", fileName);
  // xsm changed nodesfp to lnodesfp to prevent shadowing
  FILE *lnodesfp = fopen(s, "wt");
  sprintf(s, "%s_edges.txt", fileName);
  // xsm changed edgesfp to ledgesfp to prevent shadowing
  FILE *ledgesfp = fopen(s, "wt");

  fprintf(lnodesfp, "nodedef> name VARCHAR(32), depth INT, zeros INT, ones INT");
  fprintf(ledgesfp, "\nedgedef> n1 VARCHAR(32), n2 VARCHAR(32), label VARCHAR(256)");
  //#ifdef _DEBUG
  //	saveGraph(stderr, stderr, this->getRoot());
  //#else
  saveGraph(lnodesfp, ledgesfp, this->getRoot());
  //#endif

  fclose(lnodesfp);
  fclose(ledgesfp);
}

// xsm changed nodesfp to lnodesfp to prevent shadowing
// xsm changed edgesfp to ledgesfp to prevent shadowing
template <class Alphabet, class TBase, class countType, class NodeType  >
void codingTree<Alphabet, TBase, countType, NodeType>::saveGraph(FILE *lnodesfp, FILE *ledgesfp, NodePtrType node)
{
  fprintf(lnodesfp, "\n%0lu,%0lu", (uintptr_t)node, (uintptr_t)(node->getRootDistance()));
  for(__CLASS Alphabet::iterator symbolIter = Alphabet::begin(); symbolIter != Alphabet::end(); symbolIter++)
    {
      ostringstream outs;  // Declare an output string stream.
      outs<<getCount(node, *symbolIter);
      fprintf(lnodesfp, ",%s", outs.str().c_str());
      //fprintf(lnodesfp, ",%0d", (int)getCount(node, *symbolIter) );
    }
	
  NodePtrType nodeaux = this->getParent(node);
  if (nodeaux)
    {
      int from, to, i;
      fprintf(ledgesfp, "\n%0lu,%0lu,", (uintptr_t)node, (uintptr_t)nodeaux);
      __CLASS Alphabet::StringPtrType edge = node->getEdgeLabel(from, to);
      if (to-from+1 <= 256)
	for (i = from; i <= to; i++)
	  //modified by alix, in order to support larger alphabets
	  fprintf(ledgesfp, "%0d", (int)((*edge)[i]));
      //				fprintf(ledgesfp, "%0d", (int)((*edge)[i]?1:0));
      else
	fprintf(ledgesfp, "INF");
    }

  for(__CLASS Alphabet::iterator symbolIter = Alphabet::begin(); symbolIter != Alphabet::end(); symbolIter++)
    {
      nodeaux = this->getChild(node, *symbolIter);
      if (nodeaux)
	saveGraph(lnodesfp, ledgesfp, nodeaux);
    }
}

template <class Alphabet, class TBase, class countType, class NodeType  >
void codingTree<Alphabet, TBase, countType, NodeType>::saveTree(char *fileName,const cxtbitstring & cxb)
{
  cout<<"SAVING TREE"<<endl;
  __NMODETYPE nmode = (ios::out)|(ios::binary);
  ofstream ofs(fileName,nmode);

  for(int i=0;i<MAX_CXT;i++)
    if(cxb[i])
      ofs.put(1);
    else
      ofs.put(0);

  saveTree(ofs,  this->getRoot());
	
}

template <class Alphabet, class TBase, class countType, class NodeType  >
void codingTree<Alphabet, TBase, countType, NodeType>::saveTree(ofstream & ofs, NodePtrType node)
{
  for(__CLASS Alphabet::iterator symbolIter = Alphabet::begin(); symbolIter != Alphabet::end(); symbolIter++)
    {
      //int count=(int)getCount(node, *symbolIter);
      //ofs.write((char *)&count,sizeof(int));

      countType count=getCount(node,*symbolIter);
      //ofs.write((char *)&count,sizeof(countType));
      ofs.write(reinterpret_cast<char*>(&count),sizeof(countType));
      /*unsigned int m=1; 
	for(int i=0;i<sizeof(unsigned int)*8;i++){
	ob.put(count&m);
	m<<=1;
	}*/
    }
	
  for(__CLASS Alphabet::iterator symbolIter = Alphabet::begin(); symbolIter != Alphabet::end(); symbolIter++)
    {
      NodePtrType nodeaux = getChild(node, *symbolIter);
      if (nodeaux){
	ofs.put(1);
	saveTree(ofs, nodeaux);
      }else
	ofs.put(0);
			
    }
}

template <class Alphabet, class TBase, class countType, class NodeType  >
void codingTree<Alphabet, TBase, countType, NodeType>::loadTree(char *fileName, cxtbitstring & cxb)
{
  cout<<"LOADING TREE"<<endl;
  __NMODETYPE  nmode = (ios::in)|(ios::binary);
  ifstream ifs(fileName,nmode);

  cxb.reset();
  for(int i=0;i<MAX_CXT;i++)
    if(ifs.get())
      cxb.set(i);
	
  if (this->getRoot() == NULL){
    this->clear();
		
    //Create string buffer for edges.
    this->initEdgesBuffer();
    this->addLeaf(NULL, NULL, 0, 0);
  }else{
    cout<<"Root not null"<<endl;
    return;
  }
  loadTree(ifs,  this->getRoot());
	
}


template <class Alphabet, class TBase, class countType, class NodeType  >
void codingTree<Alphabet, TBase, countType, NodeType>::loadTree(ifstream & ifs, NodePtrType node)
{
  for(__CLASS Alphabet::iterator symbolIter = Alphabet::begin(); symbolIter != Alphabet::end(); symbolIter++)
    {
      countType count;
      //ifs.read((char *)&count,sizeof(int));
      ifs.read(reinterpret_cast<char*>(&count),sizeof(countType));
		
      /*for(int i=0;i<sizeof(unsigned int)*8;i++){
	if(ib.get())
	count=count|1UL<<i;
	}*/
      setCount(node,*symbolIter,count);
    }
	
  for(__CLASS Alphabet::iterator symbolIter = Alphabet::begin(); symbolIter != Alphabet::end(); symbolIter++){
    char b;
    ifs.get(b);
    if(b)//internal
      loadTree(ifs,addLeaf(node, this->m_edgesBuffer, *symbolIter, *symbolIter));
  }
	
}


#endif
