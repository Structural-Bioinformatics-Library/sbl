
#ifndef __APlusTree__
#define __APlusTree__

#include <assert.h>
#include <iostream>
#include <map>

#include "alphabetVector.h"
#include "platform.h"

//If SAVE_MEMORY is defined, hash tables are used to store symbol dependant information
//useful for big alphabets.
//#define SAVE_MEMORY

//Comment this if hash_map is not defined in std (like in Visual Studio 6.0)
//#define _USE_HASH_

#ifdef _USE_HASH_
#include <hash_map>
#define HashMapType(key, value) std::hash_map<key, value, composite_hash_compare<key> >
#else
#define HashMapType(key, value) std::map<key, value>
#endif

const int InifiniteLength = (~((int)0)) >> 1;


#ifdef _USE_HASH_

template<class _Kty, class _Pr = std::less<_Kty> >
class composite_hash_compare: public std::hash_compare<_Kty, _Pr>
{
public:
  // construct with default comparator
  composite_hash_compare()
    : std::hash_compare<_Kty, _Pr>()
  {}

  // construct with _Pred comparator
  composite_hash_compare(_Pr _Pred)
    : std::hash_compare<_Kty, _Pr>(_Pred)
  {}

  // hash _Keyval to size_t value by pseudorandomizing transform
  size_t operator()(const _Kty& _Keyval) const
  {	
    return (size_t)(_Keyval.first) ^ (size_t)(_Keyval.second << 8*(sizeof(_Keyval.second)-sizeof(size_t)));
  }

  // test if _Keyval1 ordered before _Keyval2
  bool operator()(const _Kty& _Keyval1, const _Kty& _Keyval2) const
  {
    return std::hash_compare<_Kty, _Pr>::operator ()(_Keyval1, _Keyval2);
  }
};

#endif

template <class Alphabet>
class APlusTreeNode
{
public:
  typedef APlusTreeNode<Alphabet> * Pointer;
  typedef typename Alphabet::SymbolType SymbolType;
  typedef typename Alphabet::StringPtrType StringPtrType;
private:
  //Pointer to parent node
  Pointer m_parent;

  //These three fields define the label of the edge to its parent.
  StringPtrType m_baseString;
  int m_stringFrom, m_stringTo;

  //Distance from root
  int m_rootDistance;

public:
  APlusTreeNode(Pointer parent);
  inline void setEdgeLabel(StringPtrType baseString, int stringFrom, int stringTo);
  inline void setParent(Pointer parent);
  inline void setRootDistance(int distance);

  inline StringPtrType getEdgeLabel(int &stringFrom, int &stringTo);
  inline Pointer getParent();
  inline int getRootDistance();

  void getNodeLabel(StringPtrType s);

  inline int getEdgeLength();

  void print(std::ostream &out) {};


#ifndef SAVE_MEMORY
private:
  alphabetVector<Alphabet,Pointer> m_children;
public:
  inline Pointer getChild(SymbolType a) {return m_children[a];}
  inline void setChild(SymbolType a, Pointer node){m_children[a] = node;}
  int height(){
    int max=0;
    __CLASS Alphabet::iterator symIter;
    //int i = 0;
    for (symIter = Alphabet::begin(); symIter != Alphabet::end(); symIter++){//, i++)
      Pointer p=getChild(*symIter);
      if(p){
	int h=p->height();
	if(h>max)
	  max=h;
      }
    }
    return max+1;

  }

  double averageLeaveDepth(int & numberOfLeaves){
    double acc=0;
    int count=0;
    __CLASS Alphabet::iterator symIter;
    for (symIter = Alphabet::begin(); symIter != Alphabet::end(); symIter++){//, i++)
      Pointer p=getChild(*symIter);
      int n;
      if(p){
	double d=p->averageLeaveDepth(n);
	acc+=d*n;
	count+=n;
      }
    }
    if(count){
      numberOfLeaves=count;
      return acc/count+1.0;
    }else{
      numberOfLeaves=1;
      return 1.0;
    }
  }	

#endif
};


template <class Alphabet, class NodeType = APlusTreeNode<Alphabet> >
class APlusTree
{

public:
  typedef NodeType NodesType;
  typedef typename NodeType::Pointer NodePtrType;
  typedef typename Alphabet::SymbolType SymbolType;
  typedef typename NodeType::StringPtrType StringPtrType;
	
	
protected:
  typedef std::pair<NodePtrType, SymbolType> NodeSymbolPair;
  typedef HashMapType(NodeSymbolPair, NodePtrType) NodePtrLookUpType;
	
#ifdef SAVE_MEMORY
  NodePtrLookUpType m_childrenLookUp;
#endif

  NodePtrType m_root;

  StringPtrType m_edgesBuffer;

public:
  APlusTree();
  ~APlusTree();
	
  inline NodePtrType getRoot();
  inline NodePtrType getChild(NodePtrType Node, SymbolType branch);
  inline NodePtrType getParent(NodePtrType Node);


  //Adds a new leaf to the tree or the root to an empty tree.
  //parameters specify the parent node and the label of the edge that connects to it.
  virtual NodePtrType addLeaf(NodePtrType parent, StringPtrType baseString, int stringFrom, int stringTo);

  //Splits an edge u---------->u.x0..xn into
  //u----->u.x0..xi-1--->u.xi..xn where i = splitIndex
  //returns a pointer to node u.x0..xi-1
  virtual NodePtrType splitEdge(NodePtrType parent, SymbolType branch, int splitIndex);

  //Finds string given by parameters baseString, indexFrom, indexTo in the tree.
  //This method is only guaranteed to work properly if the string belongs to the tree.
  //It returns node u such that u.x0..xi-1 = searched string where i = splitIndex
  //and x0..xi-1 is a prefix of an edge departing from u and starting with x0=branch.
  //splitIndex = 0 if the searched string is a node of the tree.
  NodePtrType fastFind(NodePtrType startNode, 
		       StringPtrType baseString, int indexFrom, int indexTo, 
		       SymbolType &branch, int &splitIndex);

  //Finds string given by parameters baseString, indexFrom, indexTo in the tree.
  //It returns node u such that u.x0..xi-1 = s where s is the longest prefix of the
  //searched string that belongs to the tree, i = splitIndex
  //and x0..xi-1 is a prefix of an edge departing from u and starting with x0=branch.
  //tailIndex indicates the start index in baseString of the suffix that does not
  //belong to the tree. That is, searched string = s.yj..yk where y = baseString
  //j = splitIndex and k = indexTo.
  //splitIndex = 0 if s is a node of the tree.
  //tailIndex = indexTo + 1 if the searched string belongs to the tree.
  NodePtrType slowFind(NodePtrType startNode, 
		       StringPtrType baseString, int indexFrom, int indexTo, 
		       SymbolType &branch, int &splitIndex, int &tailIndex);

  virtual void deleteNode(NodePtrType node);
  void deleteChildrenSubTrees(NodePtrType node);
  void deleteSubTree(NodePtrType node);

  void clear();
	

  void print( std::ostream &out,NodePtrType root);

  void getBinaryRepresentation(std::vector<bool> &representation, bool full = true, NodePtrType subtreeRoot = NULL, int edgeOffset = 0);

  //returns offset of last bit of representation + 1
  int loadFromBinaryRepresentation(std::vector<bool> &representation, bool full = true, int startIndex = 0, NodePtrType subtreeRoot = NULL, SymbolType branch = *(Alphabet::begin()));
    
  int height(){//calculates the height of the tree as the number of edges of the longest path from root to leaves, if the tree is empty it returns -1
    if(m_root)
      return m_root->height()-1;
    else
      return -1;
  }
    
  double averageLeaveDepth(){
    //depth is calculated as the number of edges to arrive to the leaf from the root
    int numberOfLeaves;
    if(m_root){
      return m_root->averageLeaveDepth(numberOfLeaves)-1;
    }else{ 
      return -1;
    }
  }

	

  /*
    unsigned countLeavesAux(NodePtrType rootPtr){
    if(rootPtr){
    if(!rootPtr->getChild(*(Alphabet::begin())))//leaf
    return 1;
    else{
    unsigned acc=0;
    for (__CLASS Alphabet::iterator symIter = Alphabet::begin(); symIter != Alphabet::end(); symIter++ )
    acc+=countLeavesAux(static_cast<typename APlusTree<Alphabet, codingTreeNodeType(Alphabet, typename APlusTree<Alphabet>::NodesType)>::NodePtrType>(rootPtr->getChild(*symIter)));
    return acc;
    }
    }else
    return 0;
    }
	
    unsigned countLeaves(){
    countLeavesAux(m_root);
    }
  */ 
protected:
  void initEdgesBuffer();
    
private:
  inline void insertChild(NodePtrType Node, SymbolType branch, NodePtrType child);
};

//Prints the tree
template <class Alphabet, class NodeType >
std::ostream & operator << (std::ostream &out, APlusTree<Alphabet, NodeType> &Tree);




/****************************************************************************
 *                           APlusTreeNode                                   
 ****************************************************************************/


template <class Alphabet>
APlusTreeNode<Alphabet>::APlusTreeNode(Pointer parent)
{
  setParent(parent);
  setEdgeLabel(NULL, 0, 0);
  setRootDistance(0);
}


template <class Alphabet>
void APlusTreeNode<Alphabet>::setEdgeLabel(typename APlusTreeNode<Alphabet>::StringPtrType baseString, int stringFrom, int stringTo)
{
  m_baseString = baseString;
  m_stringFrom = stringFrom;
  m_stringTo = stringTo;
}



template <class Alphabet>
void APlusTreeNode<Alphabet>::setParent(Pointer parent)
{
  m_parent = parent;
}


template <class Alphabet>
void APlusTreeNode<Alphabet>::setRootDistance(int distance)
{
  m_rootDistance = distance;
}

template <class Alphabet>
int APlusTreeNode<Alphabet>::getRootDistance()
{
  return m_rootDistance;
}

template <class Alphabet>
void APlusTreeNode<Alphabet>::getNodeLabel(StringPtrType s)
{
  int i = getRootDistance();
  s->resize(i);
  Pointer node = this;
  Pointer parent = node->getParent();
  for (i--; parent; parent = node->getParent())
    {
      int from, to;
      StringPtrType edge = node->getEdgeLabel(from, to);
      for (int j = to; j >= from; j--)
	(*s)[i--]=(*edge)[j];
      node = parent;
    }
}

template <class Alphabet>
typename APlusTreeNode<Alphabet>::StringPtrType APlusTreeNode<Alphabet>::getEdgeLabel(int &stringFrom, int &stringTo)
{
  stringFrom = m_stringFrom;
  stringTo = m_stringTo;
  return m_baseString;
}

template <class Alphabet>
int APlusTreeNode<Alphabet>::getEdgeLength()
{
  return m_stringTo - m_stringFrom + 1;
}

template <class Alphabet>
typename APlusTreeNode<Alphabet>::Pointer APlusTreeNode<Alphabet>::getParent()
{
  return m_parent;
}



/****************************************************************************
 *                           APlusTree                                       
 ****************************************************************************/

template <class Alphabet, class NodeType >
APlusTree<Alphabet, NodeType>::APlusTree()
{
  m_root = NULL;
  m_edgesBuffer = NULL;
}

template <class Alphabet, class NodeType >
APlusTree<Alphabet, NodeType>::~APlusTree()
{
  clear();
}

template <class Alphabet, class NodeType >
typename APlusTree<Alphabet, NodeType>::NodePtrType APlusTree<Alphabet, NodeType>::getRoot()
{
  return m_root;
}

template <class Alphabet, class NodeType >
typename APlusTree<Alphabet, NodeType>::NodePtrType APlusTree<Alphabet, NodeType>::getChild(NodePtrType Node, SymbolType branch)
{
#ifdef SAVE_MEMORY
  NodeSymbolPair keyPair(Node, branch);
  __CLASS NodePtrLookUpType::iterator iter = m_childrenLookUp.find(keyPair);
  return (iter != m_childrenLookUp.end())? iter->second : NULL;
#else
  return static_cast<NodePtrType>( Node->getChild(branch));
#endif
}

template <class Alphabet, class NodeType >
void APlusTree<Alphabet, NodeType>::insertChild(NodePtrType Node, SymbolType branch, NodePtrType child)
{
#ifdef SAVE_MEMORY
  NodeSymbolPair keyPair(Node, branch);
  __CLASS NodePtrLookUpType::value_type valuePair(keyPair, child);
  m_childrenLookUp.insert(valuePair);
#else
  Node->setChild(branch, child);
#endif
}

template <class Alphabet, class NodeType >
typename APlusTree<Alphabet, NodeType>::NodePtrType APlusTree<Alphabet, NodeType>::getParent(NodePtrType Node)
{
  //Null parameter
  assert(Node);

  return static_cast<NodePtrType>( Node->getParent());
}

template <class Alphabet, class NodeType >
typename APlusTree<Alphabet, NodeType>::NodePtrType APlusTree<Alphabet, NodeType>::addLeaf(NodePtrType parent, StringPtrType baseString, int stringFrom, int stringTo)
{ 
  //Cannot add root to a nonempty tree
  assert(parent || !m_root);

  NodePtrType newNode = new NodeType(parent);

  if (!parent)
    m_root = newNode;
  else {
    //Cannot add an internal node, use splitEdge instead
    assert (!getChild(parent, (*baseString)[stringFrom] ));

    //Insert new node as a child of parent
    insertChild(parent, (*baseString)[stringFrom], newNode);
		
    //Set label to edge
    newNode->setEdgeLabel(baseString, stringFrom, stringTo);

    //Set distance from root
    newNode->setRootDistance(parent->getRootDistance() + stringTo - stringFrom + 1);
  }
  return newNode;
}


template <class Alphabet, class NodeType >
typename APlusTree<Alphabet, NodeType>::NodePtrType APlusTree<Alphabet, NodeType>::splitEdge(NodePtrType parent, SymbolType branch, int splitIndex)
{
  //splitIndex must be greater than zero.
  assert(splitIndex > 0);

  //Null parameter
  assert(parent);

  //Creates new internal node
  NodePtrType newNode = new NodeType(parent);

  //Finds old child of parent
#ifdef SAVE_MEMORY
  NodeSymbolPair keyPair(parent, branch);
  __CLASS NodePtrLookUpType::iterator iter = m_childrenLookUp.find(keyPair);
  assert(iter != m_childrenLookUp.end());
  NodePtrType oldChild = iter->second;
#else
  NodePtrType oldChild = getChild(parent, branch);
#endif

  assert(oldChild != parent && oldChild != NULL);

  //Gets old label of edge
  int oldStringFrom, oldStringTo;
  StringPtrType baseString = oldChild->getEdgeLabel(oldStringFrom, oldStringTo);
  assert(splitIndex <= (oldStringTo - oldStringFrom));

  //Defines labels for the edges
  newNode->setEdgeLabel(baseString, oldStringFrom, oldStringFrom + splitIndex - 1);
  oldChild->setEdgeLabel(baseString, oldStringFrom + splitIndex, oldStringTo);

  //Set distance from root
  newNode->setRootDistance(parent->getRootDistance() + splitIndex);

#ifdef SAVE_MEMORY
  //Changes child for the parent.
  iter->second = newNode;

  //Define child for the new internal node.
  NodeSymbolPair keyPair2(newNode, (*baseString)[oldStringFrom + splitIndex]);
  __CLASS NodePtrLookUpType::value_type valuePair(keyPair2, oldChild);
  m_childrenLookUp.insert(valuePair);
#else
  parent->setChild(branch, newNode);
  newNode->setChild((*baseString)[oldStringFrom + splitIndex], oldChild);
#endif

  //changes parent of old child
  oldChild->setParent(newNode);
  return newNode;
}

template <class Alphabet, class NodeType >
typename APlusTree<Alphabet, NodeType>::NodePtrType APlusTree<Alphabet, NodeType>::fastFind
(NodePtrType startNode, 
 StringPtrType baseString, int indexFrom, int indexTo, 
 SymbolType &branch, int &splitIndex)
{

  //null parameter.
  assert(startNode);


  NodePtrType t, s = startNode;
  int edgeFrom, edgeTo, edgeLength;
  for (int i = indexFrom; i <= indexTo; i += edgeLength, s = t)
    {
      branch = (*baseString)[i];
      t = getChild(s, branch);
		
      //path not found
      assert(t);

      //get edge
      StringPtrType edgeBaseS = t->getEdgeLabel(edgeFrom, edgeTo);
      edgeLength = edgeTo - edgeFrom + 1;

      if ((i + edgeLength - 1) > indexTo)
	{
	  splitIndex = indexTo - i + 1;
	  return s;
	}
    }
  splitIndex = 0;
  return s;
}

template <class Alphabet, class NodeType >
typename APlusTree<Alphabet, NodeType>::NodePtrType APlusTree<Alphabet, NodeType>::slowFind
(NodePtrType startNode, 
 StringPtrType baseString, int indexFrom, int indexTo, 
 SymbolType &branch, int &splitIndex, int &tailIndex)
{
  //null parameter.
  assert(startNode);


  NodePtrType t, s = startNode;
  int edgeFrom, edgeTo;
  int i;
  for ( i = indexFrom; i <= indexTo; s = t)
    {
      branch = (*baseString)[i];
      t = getChild(s, branch);
		
      //If there is no child for this symbol, this is the split place.
      if (!t)
	{
	  splitIndex = 0;
	  tailIndex = i;
	  return s;
	}

      //get edge and compare symbol by symbol
      StringPtrType edgeBaseS = t->getEdgeLabel(edgeFrom, edgeTo);
		
      //Compares symbols skiping first because they must be the same.
      int j = edgeFrom + 1;
      for (i++; 
	   i <= indexTo && j <= edgeTo &&  (*baseString)[i] == (*edgeBaseS)[j]; 
	   i++, j++)
	;

      //If different symbols were found or the string was completely consumed, 
      //before reaching the end of the edge, this is the split
      if (j <= edgeTo)
	{
	  splitIndex = j - edgeFrom;
	  tailIndex = i;
	  return s;
	}
		
    }
  //This point can only be reached if the searched string was completely consumed 
  //and there exist a node at this place.
  splitIndex = 0;
  tailIndex = i;
  return s;
}

template <class Alphabet, class NodeType >
void APlusTree<Alphabet, NodeType>::clear()
{
  /*
    #ifdef SAVE_MEMORY
    NodePtrLookUpType::iterator iter = m_childrenLookUp.begin();
    for (; iter != m_childrenLookUp.end(); iter++)
    delete iter->second;
    m_childrenLookUp.clear();
    #else
    deleteChildrenSubTrees(m_root);
    #endif
	
    if (m_root) delete m_root;
    m_root = NULL;
  */

  if (m_root) deleteSubTree(m_root);

  if (m_edgesBuffer)
    {
      delete m_edgesBuffer;
      m_edgesBuffer = NULL;
    }
}


template <class Alphabet, class NodeType >
void APlusTree<Alphabet, NodeType>::deleteNode(NodePtrType node)
{
  NodePtrType parent = getParent(node);
  if (!parent)
    {
      delete node;
      m_root = NULL;
      return;
    }
  int stringFrom, stringTo;
  StringPtrType s = node->getEdgeLabel(stringFrom, stringTo);
  SymbolType a = (*s)[stringFrom];
#ifdef SAVE_MEMORY
  NodeSymbolPair keyPair(parent, a);
  __CLASS NodePtrLookUpType::iterator iter = m_childrenLookUp.find(keyPair);
  if (iter != m_childrenLookUp.end()) m_childrenLookUp.erase(iter);
#else
  parent->setChild(a, NULL);
#endif
  delete node;
}

template <class Alphabet, class NodeType >
void APlusTree<Alphabet, NodeType>::deleteChildrenSubTrees(NodePtrType node)
{
  __CLASS Alphabet::iterator symbolIter = Alphabet::begin();
  for(; symbolIter != Alphabet::end(); symbolIter++)
    {
      NodePtrType child = getChild(node, *symbolIter);
      if (child)
	{
	  deleteChildrenSubTrees(child);
	  deleteNode(child);
	}
    }
}

template <class Alphabet, class NodeType >
void APlusTree<Alphabet, NodeType>::deleteSubTree(NodePtrType node)
{
  deleteChildrenSubTrees(node);
  deleteNode(node);
}

template <class Alphabet, class NodeType >
void APlusTree<Alphabet, NodeType>::print(  std::ostream &out, NodePtrType root)
{
  int i, distance = root->getRootDistance();

  __CLASS Alphabet::iterator symbolIter = Alphabet::begin();
  for(; symbolIter != Alphabet::end(); symbolIter++)
    {
      NodePtrType node = getChild(root, *symbolIter);
      if (node)
	{
	  out << '\n';
	  for (i = 0; i < distance; i++)
	    out << ' ';
	  int indiceFrom, indiceTo;
	  StringPtrType baseString = node->getEdgeLabel(indiceFrom, indiceTo);
	  if (indiceTo >= baseString->size()) indiceTo = baseString->size() -1;
	  for(i = indiceFrom; i <= indiceTo; i++)
	    Alphabet::printSymbol(out, (*baseString)[i]);
	  node->print(out);
	  print(out, node);
	}
    }
}

#ifdef LOG_TREE
template <class Alphabet, class NodeType >
void logNodeRepresentation(bool get, int position, APlusTree<Alphabet, NodeType> *tree, APlusTree<Alphabet, NodeType>::NodePtrType node,
			   Alphabet::StringPtrType extra = NULL, int extraInit = 0, int extraTop = 0,
			   Alphabet::iterator extraSymbol = Alphabet::end() )
{
  FILE *fp;
  if (get)
    if (node == tree->getRoot())
      fp = fopen("C:\\Documents and Settings\\alvaro\\My Documents\\suffix trees\\Implementation\\testData\\logGETRepresentation.txt","wt");
    else
      fp = fopen("C:\\Documents and Settings\\alvaro\\My Documents\\suffix trees\\Implementation\\testData\\logGETRepresentation.txt","at");
  else
    if (node == tree->getRoot())
      fp = fopen("C:\\Documents and Settings\\alvaro\\My Documents\\suffix trees\\Implementation\\testData\\logLoadRepresentation.txt","wt");
    else
      fp = fopen("C:\\Documents and Settings\\alvaro\\My Documents\\suffix trees\\Implementation\\testData\\logLoadRepresentation.txt","at");

  int data[]={1,0,0,0,0,1,0,1,1,0};
  int dsize = sizeof(data)/sizeof(data[0]);
  int di=0;
		
  Alphabet::StringType s;
  node->getNodeLabel(&s);
  bool dfound = dsize == (s.size() + (extra? extraTop-extraInit+1:0) + (extraSymbol != Alphabet::end()?1:0));
  Alphabet::StringType::iterator iter = s.begin();
  for (;iter != s.end(); iter++)
    {
      fprintf(fp, "%0d", (int)(*iter));
      dfound = dfound && ((int)(*iter) == data[di++]);
    }
  int i = s.size();
  if (extra)
    {
      for (int j = extraInit; j <= extraTop; j++, i++)
	{
	  fprintf(fp, "%0d", (int)((*extra)[j]));
	  dfound = dfound && ((int)((*extra)[j]) == data[di++]);
	}
    }
  if (extraSymbol != Alphabet::end())
    {
      fprintf(fp, "%0d", (int)(*extraSymbol));
      i++;
      dfound = dfound && ((int)(*extraSymbol) == data[di++]);
    }
  for (; i < 20; i++)
    fprintf(fp, " ");
  fprintf(fp, "%4d", position);
  fprintf(fp, "\n");
  fclose(fp);
};
#endif


template <class Alphabet, class NodeType >
void APlusTree<Alphabet, NodeType>::getBinaryRepresentation(std::vector<bool> &representation, bool full, NodePtrType subtreeRoot, int edgeOffset)
{

  if (subtreeRoot == NULL)
    subtreeRoot = getRoot();

  if (subtreeRoot != getRoot())
    {
      int edgeFrom, edgeTo;
      StringPtrType edge = subtreeRoot->getEdgeLabel(edgeFrom, edgeTo);
      if ((edgeFrom + edgeOffset) < edgeTo)
	{
#ifdef LOG_TREE
	  logNodeRepresentation<Alphabet, NodeType >(true, representation.size(), this, getParent(subtreeRoot), edge, edgeFrom, edgeFrom + edgeOffset);
#endif

	  //The node is internal (it is in the middle of an edge)
	  representation.push_back(true);

	  SymbolType edgeSymbol = (*edge)[edgeFrom + edgeOffset + 1];
	  __CLASS Alphabet::iterator symbolIter = Alphabet::begin();
	  for(; symbolIter != Alphabet::end(); symbolIter++)
	    if ((*symbolIter) == edgeSymbol)
	      {
		getBinaryRepresentation(representation, full, subtreeRoot, edgeOffset+1);
	      }
	    else
	      {
#ifdef LOG_TREE
		logNodeRepresentation<Alphabet, NodeType >(true,representation.size(), this, getParent(subtreeRoot), edge, edgeFrom, edgeFrom + edgeOffset, symbolIter);
#endif

		representation.push_back(false);
		//If representation is not as full, one extra bit indicates 
		//that the node is artificial
		if (!full) representation.push_back(false); 
	      }
	  return;
	}
    }
		
  bool isInternal = false;
  __CLASS Alphabet::iterator symbolIter = Alphabet::begin();
  for(; symbolIter != Alphabet::end(); symbolIter++)
    {
      NodePtrType node = getChild(subtreeRoot, *symbolIter);
      if (node)
	{
	  if (!isInternal)
	    {
	      //If this is the first child found ....

	      //Indicate that this node is internal
#ifdef LOG_TREE
	      logNodeRepresentation<Alphabet, NodeType >(true, representation.size(), this, subtreeRoot);
#endif
	      representation.push_back(isInternal = true);
				
	      //Add non existing leaves for braches previous to *symbolIter
	      for (int i = Alphabet::ordinal(*symbolIter) - 1; i >= 0; i--)
		{
#ifdef LOG_TREE
		  logNodeRepresentation<Alphabet, NodeType >(true,representation.size(), this, subtreeRoot, NULL, 0, 0, Alphabet::begin() + Alphabet::ordinal(*symbolIter) - 1 - i);
#endif
		  representation.push_back(false);
		  if (!full) representation.push_back(false);
		}
	    }
	  getBinaryRepresentation(representation, full, node);
	}
      else if (isInternal)
	{
	  //Add non existing leaf
#ifdef LOG_TREE
	  logNodeRepresentation<Alphabet, NodeType >(true,representation.size(), this, subtreeRoot, NULL, 0, 0, symbolIter);
#endif
	  representation.push_back(false);
	  if (!full) representation.push_back(false);
	}
    }

  if (!isInternal)
    {
#ifdef LOG_TREE
      logNodeRepresentation<Alphabet, NodeType >(true,representation.size(), this, subtreeRoot);
#endif
      representation.push_back(isInternal);
      //If representation is not as full, one extra bit indicates 
      //that the node is not artificial
      if (!full) representation.push_back(true); 
    }

}


template <class Alphabet, class NodeType >
void APlusTree<Alphabet, NodeType>::initEdgesBuffer()
{
  m_edgesBuffer = new __CLASS Alphabet::StringType();
  __CLASS Alphabet::iterator symbolIter = Alphabet::begin();
  for(; symbolIter != Alphabet::end(); symbolIter++)
    m_edgesBuffer->push_back(*symbolIter);
}

template <class Alphabet, class NodeType >
int APlusTree<Alphabet, NodeType>::loadFromBinaryRepresentation(std::vector<bool> &representation, bool full, int startIndex, NodePtrType subtreeRoot, SymbolType branch)
{
  if (subtreeRoot == NULL)
    {
      clear();
		
      //Create string buffer for edges.
      initEdgesBuffer();
    }

  int nextIndex = startIndex + 1;
  bool exists = true;
  bool isInternal = representation[startIndex];
  if (!isInternal && !full)
    exists = representation[nextIndex++];
	
  if (exists) 
    {
      NodePtrType newNode =  addLeaf(subtreeRoot, m_edgesBuffer, Alphabet::ordinal(branch), Alphabet::ordinal(branch));
#ifdef LOG_TREE
      logNodeRepresentation<Alphabet, NodeType >(false,startIndex, this, newNode);
#endif
      if (isInternal)
	{
	  __CLASS Alphabet::iterator symbolIter = Alphabet::begin();
	  for(; symbolIter != Alphabet::end(); symbolIter++)
	    {
	      nextIndex = loadFromBinaryRepresentation(representation, full, nextIndex, newNode, *symbolIter);
	    }
	}
    }

  return nextIndex;

}


template <class Alphabet, class NodeType >
std::ostream & operator << (std::ostream &out, APlusTree<Alphabet, NodeType> &Tree)
{
  Tree.print(out, Tree.getRoot());
  return out;
}

#endif
