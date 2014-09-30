#ifndef _COMPLETE_WEIGHTED_GRAPH_H_
#define _COMPLETE_WEIGHTED_GRAPH_H_
#include <string.h>
#include <algorithm> // for sort
#include <boost/pending/disjoint_sets.hpp>
#include <boost/iterator/counting_iterator.hpp>
#include <boost/graph/graph_concepts.hpp>

template <class NodeIdType, class ProbType>
class Complete_weighted_graph {
public:
    typedef std::vector<ProbType> prob_vector; 
    typedef typename  prob_vector::iterator prob_vector_iterator;
  
protected:
//node1<node2
  
    struct Aposteriori_probs_for_pair {
        NodeIdType node1;
        NodeIdType node2;
        prob_vector tree_cond_prob;//one prob per tree
        ProbType total_prob;
        unsigned long total_vote;

        ProbType normalizer;
	NodeIdType connected_comp;//this field is for storing the result of union-find, max number=number of points
    };

    typedef std::vector<Aposteriori_probs_for_pair> tabletype;
    tabletype table;
//     //this flag indicates whether getIndex can be called or not (after sorting by total_prob it no longer works)
    bool indexingValid;
    //number of nodes in the graph
    NodeIdType n_nodes;
    unsigned int n_trees;

    //this flag indicates whether aposteriori are used
    //if aposteriori weights are not used, there is no need to store cond probs 
    bool aposteriori_weights;
    
    typedef typename tabletype::size_type size_type;
    typedef typename tabletype::iterator iterator;

    /*n1<n2 (1<=n1<=num_nodes ,1<=n2<=num_nodes ) 
    1,2 1 = n2-n1
    1,3 2 = n2-n1
    ...
    1,n n-1 = n2-n1
    2,3 n   = sum_{i=1}^{i=n1-1} n-i + n2-n1
    2,4
    ...
    2,n
    */
    //node1, node2 come numbered from 0
    size_type getIndex(NodeIdType  node1, NodeIdType  node2) {
        CGAL_assertion(indexingValid);

        NodeIdType n1=node1+1;
        NodeIdType n2=node2+1;
        CGAL_assertion((n1>=1)&&(n1<=n_nodes));
        CGAL_assertion((n2>=1)&&(n2<=n_nodes));
        CGAL_assertion(n1!=n2);

        if(n2<n1) {
            NodeIdType aux = n2;
            n2 = n1;
            n1 = aux;
        }
        NodeIdType acc = 0;
        NodeIdType i = 1;
        while (i <= n1-1) {
            acc = acc+ n_nodes - i;
            i = i+ 1;
        }

        return (acc + n2 - n1) -1 ;// -1 because index is C style (from 0)

    }

    

public:

    //if a posteriori weights are used, they are known after probs conditioned on each tree are computed
    //then conditional probs for each tree need to be stored (n^2 nodes=> large memory consumption!)
    //if apsoteriori weighting is not used, then conditional probs can be directly cumulated in the total_prob field
    Complete_weighted_graph(NodeIdType num_nodes, unsigned int num_trees, bool apost_weights):
      table(num_nodes*(num_nodes-1)/2),indexingValid(true),n_nodes(num_nodes),n_trees(num_trees),
      aposteriori_weights(apost_weights) {
        for(NodeIdType i=0; i<num_nodes; i++)
            for(NodeIdType j=i+1; j<num_nodes; j++) {
                size_type indx=getIndex(i,j);
                table[indx].node1 = i;
                table[indx].node2 = j;
		if(aposteriori_weights) //otherwise this is not necessary
		  table[indx].tree_cond_prob.resize(num_trees,0.0);
		table[indx].total_prob=0.0;
                table[indx].total_vote=0.0;
		table[indx].normalizer=0.0;
		table[indx].connected_comp=0;
            }
    }
    
    void print(std::ostream & os,bool vote=false, bool filter=false){
      for(iterator it=table.begin();(it!=table.end())&&(!filter || (it->connected_comp >0));it++){
        if(vote ){
          if(it->total_vote)
            os<< it->node1 <<" "
              << it->node2 <<" "
              << it->total_vote << std::endl;
        }else
            os<< it->node1 <<" "
              << it->node2 <<" "
                ////for(prob_vector_iterator itp=it->tree_cond_prob.begin();itp!=it->tree_cond_prob.end();itp++)
        ////  os<<*itp<<" ";
              << it->total_prob << std::endl;

        //<<  it->normalizer << " " 
	////<< it->connected_comp << std::endl;
        
          
      }
      
    }

    //tree: from 0 to num_trees-1
    //node1, node2 from 0 to num_nodes-1
    //precondition: node1!=node2 (can be < or >)
    //treeIndx is ignored if aposteriori_weights=false (condProbs are directly accumulated in total_prob)
    void addProb(unsigned int treeIndx, NodeIdType node1, NodeIdType node2, ProbType prob){
      size_type indx=getIndex(node1,node2);
      //SANITYCHECK
      if((table[indx].node1!=std::min(node1,node2))||(table[indx].node2!=std::max(node1,node2))){
	std::cerr<<"Something went wrong. Corrupted Table"<<std::endl;
	exit(1);
      }
      if(aposteriori_weights)
	table[indx].tree_cond_prob[treeIndx] += prob;
      else
	table[indx].total_prob += prob/ProbType(n_trees);// * ProbType(1)/ProbType(n_trees); //uniform weighting
        //table[indx].total_prob = std::max(prob,table[indx].total_prob); // this doesnt work
    }

    void addVote(NodeIdType node1, NodeIdType node2){
      size_type indx=getIndex(node1,node2);
      //SANITYCHECK
      if((table[indx].node1!=std::min(node1,node2))||(table[indx].node2!=std::max(node1,node2))){
        std::cerr<<"Something went wrong. Corrupted Table"<<std::endl;
        exit(1);
      }
      table[indx].total_vote ++;
    }

    
    void addNormalizer(NodeIdType node1, NodeIdType node2, ProbType increment){
      size_type indx=getIndex(node1,node2);
      //SANITYCHECK
      if((table[indx].node1!=std::min(node1,node2))||(table[indx].node2!=std::max(node1,node2))){
	std::cerr<<"Something went wrong. Corrupted Table"<<std::endl;
	exit(1);
      }
      table[indx].normalizer += increment;
    }
    
    void normalize(){
      for(iterator it=table.begin(); it!=table.end(); it++) 
	it->total_prob /= it->normalizer;
    }
    
    void computeTotalProb(prob_vector & tree_probs){
      if(tree_probs.size() != n_trees){
	std::cerr<<"bad probability vector, size should be equal to num_trees"<<std::endl;
	exit(1);
      }
      
        if(aposteriori_weights)
            for(iterator it=table.begin(); it!=table.end(); it++) {
                prob_vector_iterator itt = tree_probs.begin();
                for(prob_vector_iterator itp = it->tree_cond_prob.begin(); itp!=it->tree_cond_prob.end(); itp++,itt++)
                    it->total_prob += *itp * *itt; //a posteriori tree probability
            }
        //else : NOTHING TO BE DONE . total_prob is already computed
    }

    
    static bool greaterByTotalProb(const Aposteriori_probs_for_pair& left, const Aposteriori_probs_for_pair& right){
      return left.total_prob > right.total_prob; 
    }

    
    //print to file sorted table (decreasing order) with numbered of connected components for each new edge
    void computePersistence(){//ProbType probThreshold=ProbType(0)){
      indexingValid=false;
      
      //FIRST SORT THE TABLE
      std::sort(table.begin(), table.end(), greaterByTotalProb );//greater, for decreasing order
      //std::cout<<"SHUFFLING INSTEAD OF SORTING!"<<std::endl;
      //std::random_shuffle(table.begin(), table.end());


      
      std::vector<NodeIdType> rank(n_nodes);
      std::vector<NodeIdType> parent(n_nodes);

      boost::disjoint_sets<NodeIdType*,NodeIdType*> dsets(&rank[0], &parent[0]);
      
      for (NodeIdType i  = 0; i < n_nodes; i++)
	dsets.make_set(i);
      
      //std::cout<<"Initial number of connected components: "<<dsets.count_sets(boost::counting_iterator<NodeIdType>(0),
	//								      boost::counting_iterator<NodeIdType>(n_nodes-1)
	//								      )<<std::endl;
      
      for(iterator it=table.begin();(it!=table.end()) /*&& (it->total_prob>=probThreshold)*/ ;it++){
	dsets.union_set(it->node1,it->node2);
	it->connected_comp = dsets.count_sets(boost::counting_iterator<NodeIdType>(0),
						    boost::counting_iterator<NodeIdType>(n_nodes-1)
						);
	//std::cout<<"........number of connected components: "<<connected_comp<<std::endl;
      }
      
    }

};

#endif