#ifndef __EXHAUSTIVEEVAL
#define __EXHAUSTIVEEVAL
//#define MPREAL_DIGIT_PRECISION 500

#include <cmath>
#include <iostream>
#include <fstream>
#include <sstream> 

//#include <mpreal.h>
//#include <boost/math/bindings/mpreal.hpp> // xfc

#include <boost/progress.hpp>
#include <boost/make_shared.hpp>

#include "kt.h"
#include "pruningTree.h"
#include "LogWeightProb.h"

// for the moment, if you are using trees this should be -1 (because of the memory requirements)
//use -1 if you want to use hash tables always
#define MAX_LINEAR -1 // 2^MAX_LINEAR is the threshold for using statmodel_linear, if there are more possible states than this number we use a hash table to store statistics


// Compare two entries (context, code_length) based on their code lengths. Used for sorting
struct smaller_by_fitness {
  bool operator()(std::pair<cxtbitstring, FLOAT_TYPE> const &a, std::pair<cxtbitstring, FLOAT_TYPE> const  &b) {
    // two different patterns can have the same fitness
    if (a.second == b.second)
      return a.first < b.first;
    return a.second < b.second;
  }
};

// Compare two entries (context, code_length) based on their code lengths. Used for sorting
struct bigger_by_fitness {
  bool operator()(std::pair<cxtbitstring, FLOAT_TYPE> const &a, std::pair<cxtbitstring, FLOAT_TYPE> const  &b) { 
    // two different patterns can have the same fitness
    if (a.second == b.second)
      return a.first > b.first;
    return a.second > b.second;
  }
};

void createDefaultMap(int map[MAX_CXT]) {
  //map = new int [MAX_CXT];
  for(int i = 0; i < MAX_CXT; i++)
    map[i] = i;
}


template <class MODEL>
FLOAT_TYPE chromofitness(const cxtbitstring& cxb, MODEL& smodel, int with_trees, int printStatistics, 
			 char * filenameToSaveTree, int & height, int map[MAX_CXT],vector<bool> * desc=0){
  //height is used to return the height of the tree after pruning, only when trees are used obviously
  //__leakbefore("just before table creation",ss1,ss2,ss3);
  FLOAT_TYPE f, d;

  //        int weight=cxb.count();
  //         if(with_trees)
  //                 histoTree[weight]++;
  //         else
  //                 histoNoTree[weight]++;

  if(with_trees)
    cerr<<"WITH TREES"<<endl;
  //double s=log((double)smodel.size())/log(2.0);
  //if(cxb.count() + log((double)SIZE_FACTOR)/log(2.0) > s) 
  //make a table of the same size  
  //we are checking if 2^(pattern weight)*SIZE_FACTOR>smodel.size()
  //      if(cxb.count() > s){
  if(cxb.count() > MAX_LINEAR){
    //cerr<<"HASHED"<<endl;
#ifndef _USE_STL_HASH_
    static int firstTimeHashed=1;
    static MODEL mstat;//we make it static to avoid calling new and delete for each individual
    if(firstTimeHashed){
      cerr<<"chromo1:Requesting a table of size "<<smodel.size()<<endl;
      mstat.init(0,0,smodel.size());//the 0's are for the dummy parameters
      firstTimeHashed=0;
    }
#else
    MODEL mstat;
#endif

    //__leakbefore("just before table deletion",ss1,ss2,ss3);
    //cerr<<"Acá demora, peso: "<<cxb.count()<<endl;
    smodel.marginal(cxb,mstat);//it doesn't need the map

    //numberOfStatesWithStatsAfterMarginal+=mstat.size();



    if(!with_trees){
      /*                      ITERATOR iter = mstat.getAllCountSets().begin();
			      unsigned long nonocurring=0;
			      for (; iter != mstat.getAllCountSets().end(); ++iter) {
			      for(int j=0;j<alphabet::getCard();j++)
			      if((*(iter.second()))[j]==0)
			      nonocurring++;
			      }
			      cout<<"Total non-ocurring symbols "<<nonocurring<<endl;
      */
      // xsm too verbose
      d=mstat.KTcodelength(printStatistics, printStatistics);
      //d = mstat.KTcodelength(printStatistics, 0);
    }else{


      pruningTree<TreeAlphabet,vector<countset> > t;//in fact, we are not using a vector to put the statistics in, but this is a kludge
      unsigned long long numberOfNodesBeforePruning;
      d=t.buildOptimalTree2(mstat.getAllCountSets(),cxb,map,numberOfNodesBeforePruning);
      //t.countLeaves();//debug                       
      //t.saveGraph("justafterpruning");

      //this->numberOfNodesBeforePruning+=numberOfNodesBeforePruning;

      if(desc)
	t.getBinaryRepresentation(*desc);


      height=t.height();

      if(filenameToSaveTree){
	//DEBUG
	cout<<"SAVE AFTER"<<endl;
	//t.saveGraph(filenameToSaveTree);
	t.saveGraph("after");
	cout<<"Tree Height :"<<t.height()<<endl;


	cout<<"Average Leave Depth :"<<t.averageLeaveDepth()<<endl;


      }
    }


#ifndef _USE_STL_HASH_
    mstat.clear();//clean for the next person
#endif
    //__leakafter("just before table deletion",ss1,ss2,ss3);

  }

#if MAX_LINEAR > 0
  else{ //let's make a smaller one of linear kind
    //mstat.init(0,0,(unsigned long) pow(2,cxb.count())*SIZE_FACTOR ); //this was used for smaller hash tables
    cerr<<"LINEAR"<<endl;
    static int firstTimeLinear=1;
    static statmodel_linear mstat;//we make it static to avoid calling new and delete for each individual
    if(firstTimeLinear){
      mstat.init(ALPHABET_CARD,pow(ALPHABET_CARD,MAX_LINEAR));
      firstTimeLinear=0;
    }

    //__leakbefore("just before table deletion",s1,s2,s3);
    //              mstat.set_nstates(1<<cxb.count());//very important to use the big vector appropiately
    mstat.set_nstates(pow(ALPHABET_CARD,cxb.count()));//very important to use the big vector appropiately

    if(!with_trees)
      smodel.marginal(cxb,mstat);
    else{
      cerr<<"USING TREES"<<endl;
      smodel.marginal(cxb,mstat,map);
    }



    /*ONLY BINARY
      printStatistics=1;
      if(printStatistics)
      for(unsigned long i=0;i<mstat.get_nstates();i++)
      cout<<i<<"    "<<(((*mstat.getCountset(i))[0]+(*mstat.getCountset(i))[1])?((double)(*mstat.getCountset(i))[0])/((*mstat.getCountset(i))[0]+(*mstat.getCountset(i))[1]):-1)<<endl;//if there are no statistics ...?
    */

    if(!with_trees)
      d=mstat.KTcodelength();
    else{
#ifndef VECTOR_COUNTSET
      vector<countset> v;
      cerr<<"Allocating memory for stats vector ...";
      cerr<<ALPHABET_CARD<<"^"<<cxb.count()<<" countsets";
      v.reserve(smodel.get_totcount()); //reserve the exact amount of capacity necessary in order to prevent resizing
      cerr<<"done"<<endl;
      mstat.getAllStats(v);
#endif
      /* cout<<"VECTOR : "<<endl;
	 for(int i=0;i<v.size();i++){
	 countset c=v[i];
	 cout<<c[0]<<endl;
	 cout<<c[1]<<endl;
	 }*/

      pruningTree<TreeAlphabet,vector<countset> > t;
#ifndef VECTOR_COUNTSET
      d=t.buildOptimalTree(v,v.end());
#else

      d=t.buildOptimalTree(mstat.getAllCountSets(),mstat.getAllCountSets().begin()+mstat.get_nstates());//the end is one past the last element
#endif
      if(filenameToSaveTree){
	t.saveGraph(filenameToSaveTree);
	//          cout<<t;
      }
    }

    mstat.clear();//clean for the next person //here is ok because it MUST BE DONE BEFORE nstates changes for the next person
    //__leakafter("just after the table destruction",s1,s2,s3);

    //debug
    //MODEL mstat2(smodel.size());
    //smodel.marginal(cxb, mstat2);
    //double d2 = mstat2.KTcodelength();

  }
#endif


  //      mstat.clear();//just for finding leaks

  //__leakafter("just after the table creation",ss1,ss2,ss3);

#ifdef _CHECK_NUMERIC_
  cout<<"NOT NORMALIZED"<<endl;
  f=d;
#else
  //f= d/smodel.get_totcount();
  f=d;
#endif

  //      __leakbefore("just before table deletion",s1,s2,s3);
  //      __leakafter("just after the table destruction",s1,s2,s3);

  return f;
}


// Given a list of contexts and fitness (or code length), returns the <nb_best_of_each> context 
// (and associated scores) which have the lowest code length for each weight (or category).
// A context is in category m if the sum of its bits is m (i.e. m bits are set).
void get_n_best_contexts_by_weight(std::set<std::pair<cxtbitstring, FLOAT_TYPE>, bigger_by_fitness> &result_charts,
				   unsigned int nb_best_of_each,
				   std::vector<std::vector<std::set<std::pair<cxtbitstring, FLOAT_TYPE> >::reverse_iterator> > &best_of_each){
    
  boost::progress_display second_loop(result_charts.size());

  // note: reverse iterators
  for(std::set<std::pair<cxtbitstring, FLOAT_TYPE>, bigger_by_fitness>::reverse_iterator it = result_charts.rbegin();
      it != result_charts.rend(); ++it){    
    // how many bits are set
    int cnt = (*it).first.count();
    // get the <nb_best_of_each> best contexts for each category
    // where a categorie depends on the number of bits set.
    if (best_of_each[cnt].size() < nb_best_of_each)
      best_of_each[cnt].push_back(it);    
      
    ++second_loop;
  }
}

typedef LogWeightProb<FLOAT_TYPE> WP;
//typedef LogWeightProb<mpfr::mpreal> WP; 

// Given a list of context and code lengths, returns a "soft pattern", i.e. a context where each 
// position is given a probability instead of 0 or 1.
void get_soft_context(std::set<std::pair<cxtbitstring, FLOAT_TYPE>, bigger_by_fitness> &result_charts,
		      WP softPattern[MAX_CXT], int k){
  //  mpfr::mpreal::set_default_prec(mpfr::digits2bits(MPREAL_DIGIT_PRECISION));
  WP unnormalized_a_posteriori_prob; //a posteriori prob of each relative position
  // a posteriori prob of each relative position USING UNIFORM PRIOR
  WP totalProb; // contains all context with their respective codelength/fitness		   
  boost::progress_display second_loop(result_charts.size());

  for(std::set<std::pair<cxtbitstring, FLOAT_TYPE>, bigger_by_fitness>::iterator it = result_charts.begin();
      it != result_charts.end(); ++it){
    FLOAT_TYPE fitness = (*it).second;
    cxtbitstring pattern = (*it).first;
    unnormalized_a_posteriori_prob.setLog2(-fitness);
    totalProb += unnormalized_a_posteriori_prob;
    for(int i = 0; i < k; i++){
      softPattern[i] += unnormalized_a_posteriori_prob*WP(pattern[i]);
    }
    ++second_loop;
  }
  for(int i = 0; i < k; i++)
    softPattern[i] /= totalProb;
}


// Generates all contexts of order <order> for a maximum size of <max_order>.
// Contexts are generated in lexicographic order with a variation of  Gosper's hack 
// (http://en.wikipedia.org/wiki/Combinadic).
void get_contexts_of_order_k(unsigned int order, unsigned int max_order, 
			     std::vector<cxtbitstring> &models){
  unsigned long i = 0, m = 0, max_allowed = 0;
  bool end = false;

  if (order > max_order){
    std::cerr << "get_contexts_of_order_k(): order > max_order MAX_CXT"  << std::endl;
    exit(EXIT_FAILURE);
  }

  // empty context
  if (order == 0){
    models.push_back(cxtbitstring(0));
    return;
  }

  // A bit of fiddling is needed to avoid overflow when settings all bits of
  // an unsigned long to 1
  if (order == MAX_CXT)
    i =((1UL << (order - 1)) - 1) + (1UL << (order - 1));  // filled with "1"
  else if (order > MAX_CXT){
    std::cerr << "get_contexts_of_order_k(): order > MAX_CXT"  << std::endl;
    exit(EXIT_FAILURE);
  }    
  else
    i = (1UL << order) - 1; // last <order> bits tset to "1"

  // same here
  if (max_order == MAX_CXT)
    m = ((1UL << (max_order - 1)) - 1) + (1UL << (max_order - 1));  // filled with "1"
  else if (max_order > MAX_CXT){
    std::cerr << "get_contexts_of_order_k(): max_order > MAX_CXT"  << std::endl;
    exit(EXIT_FAILURE);
  }    
  else
    m = (1UL << max_order) - 1; // last <order> bits tset to "1"

  // Example:
  // order = 4, max_order = 6 ("0"s to the left not printed)
  // m = 111111, ((1 << (max_order - order)) - 1) = 000011
  // max_allowed = 111100: largest number with order bits set
  // and rightmost 1 to the <max_order>-th position.
  max_allowed = m ^ ((1UL << (max_order - order)) - 1);
  
  do{
    unsigned long r = i & -i; // rightmost bit set to 1
    unsigned long f = r + i;  // last non-trailing 0 set to 1, other to the right set to 0 
    if (f == 0 || f > max_allowed)  // overflow or greater than the allowed maximum
      end = true;
    cxtbitstring c(i); // build current context
    models.push_back(c); // record it
    i = f + (((f ^ i) / r) >> 2);  // next context  
  }while (!end);
  
}

unsigned int get_hamming_distance(cxtbitstring &p1, cxtbitstring &p2){
  cxtbitstring res (p1 ^ p2);
  return static_cast<unsigned int>(res.count());
  
}

void print_gains_to_higher_order_models(std::map<cxtbitstring, FLOAT_TYPE> &cxt_map, unsigned int order_difference, 
					unsigned int max_order){ 
  std::string data_prefix = "Gain_data_"; // file name prefix
  std::vector<boost::shared_ptr<std::ofstream> > data_ofss; // one filestream for each order 
  //std::string data_file_name = data_prefix + "total.txt"; // file_name for the histogramm accross all models
  //std::ofstream total_data_ofs(data_file_name.c_str()); // filestream for the histogramm accross all models
  std::vector<cxtbitstring> cxts; // 00...0 context (MAX_CXT "0")
  boost::progress_display loop(max_order);

  cxts.push_back(cxtbitstring(0));

  // create filenames and open filestreams containing the values
  //(no higher-order models for order <max_order> so no file)
  for (unsigned int i = 0; i < max_order; i++){
    ostringstream conv;
    conv << i;
    std::string data_file_name = data_prefix + conv.str() + ".txt" ;
    data_ofss.push_back(boost::make_shared<std::ofstream>(data_file_name.c_str()));
  }
   
  for (unsigned int order = 0; order < max_order; order++){
    // get all contexts with one more bits set than the current
    std::vector<cxtbitstring> higher_order_models;
    get_contexts_of_order_k(order + order_difference, max_order, higher_order_models);

    for (std::vector<cxtbitstring>::iterator it = cxts.begin(); it != cxts.end(); ++it){
      FLOAT_TYPE fitness = cxt_map[*it];
      cxtbitstring pattern = (*it);
      // compute code length  differences and print
      for (std::vector<cxtbitstring>::iterator itt = higher_order_models.begin(); 
	   itt != higher_order_models.end(); ++itt ){
	FLOAT_TYPE gain = fitness - cxt_map[*itt];
	// the patterns are neighbours in the Hasse diagram
	bool neigbours = get_hamming_distance(*it, *itt) == order_difference;
	//total_data_ofs << pattern.to_string(max_order)  << "->" << (*itt).to_string(max_order)
	//	       << " " << gain << " " << order << std::endl;
	*(data_ofss[order]) << pattern.to_string(max_order)  << "->" 
			    << (*itt).to_string(max_order) << " " 
			    << gain << " " << (neigbours ? 1 : 0) << " "
			    << pattern.count() << std::endl;
      }
    }
    // no need to recompute the models on the next "floor"
    cxts = higher_order_models;
    ++loop;
  }
  // close all filestreams
  for (unsigned int i = 0; i < max_order; i++)
    data_ofss[i]->close();
  //total_data_ofs.close();
}

//void print_sorted_pattern_split_by_order(std::set<std::pair<cxtbitstring, FLOAT_TYPE>, bigger_by_fitness> &pairs, 
//					 unsigned int max_order){
void print_sorted_pattern_split_by_order(std::vector<std::pair<cxtbitstring, FLOAT_TYPE> > &pairs, 
					 unsigned int max_order){
  std::string data_prefix = "Code_length_data_"; // file name prefix
  std::vector<boost::shared_ptr<std::ofstream> > data_ofss; // one filestream for each order 
  
  // create filenames and open filestreams containing the values
  for (unsigned int i = 0; i <= max_order; i++){
    ostringstream conv;
    conv << i;
    std::string data_file_name = data_prefix + conv.str() + ".txt" ;
    data_ofss.push_back(boost::make_shared<std::ofstream>(data_file_name.c_str()));
  }
  
  //  for (std::set<std::pair<cxtbitstring, FLOAT_TYPE>, bigger_by_fitness>::reverse_iterator it = pairs.rbegin();
  for (std::vector<std::pair<cxtbitstring, FLOAT_TYPE> >::iterator it = pairs.begin();
       it != pairs.end(); ++it){    
    FLOAT_TYPE fitness = (*it).second;
    cxtbitstring pattern = (*it).first;
    unsigned int order = pattern.count();
    *(data_ofss[order]) << pattern.to_string(max_order) << " " << fitness << " " 
			<< pattern.count() << " " << pattern.get_effective_width() << std::endl;
  }
  // close all filestreams
  for (unsigned int i = 0; i < max_order; i++)
    data_ofss[i]->close();
}

template <class MODEL>
void exhaustiveEvaluation(MODEL &sts, int order, std::ofstream &ofs){
  int map[MAX_CXT];
  // unsigned int nb_best_of_each = 5;
  //unsigned int order_leap = 1;
  //std::set<std::pair<cxtbitstring, FLOAT_TYPE>, bigger_by_fitness> result_charts;
  std::vector<std::pair<cxtbitstring, FLOAT_TYPE> > result_charts;
  // Vector of vectors of iterators on a set of pairs for the <nb_best_of_each> best models having {0..order} bits set.
  //std::vector<std::vector<std::set<std::pair<cxtbitstring, FLOAT_TYPE> >::reverse_iterator> > best_of_each(order+1, std::vector<std::set<std::pair<cxtbitstring, FLOAT_TYPE> >::reverse_iterator>());
  //std::map<cxtbitstring, FLOAT_TYPE> cxt_map;
  //WP softPattern[MAX_CXT];//initialized with zero probabilities
  int with_trees = 0;
  int printStatistics = 0;
  int height;// here it returns the height of the built tree I think
  char * filenameToSaveTree = NULL;

  createDefaultMap(map);

  std::cout << "    Generating and evaluating contexts..." << std::endl;
  boost::progress_display first_loop(1UL << order);
  // Generate all contexts and compute their fitness
  for(unsigned long i = 0; i < (1UL << order); i++){
    cxtbitstring pattern(i);
    FLOAT_TYPE fitness = chromofitness(pattern, sts, with_trees, printStatistics, filenameToSaveTree, height, map);
    // store by increasing code length (decreasing probability) necessary for soft context only
    //result_charts.insert(std::make_pair(pattern, fitness));
    result_charts.push_back(std::make_pair(pattern, fitness));
    // store in a map for quick neighbours search
    //cxt_map[pattern] = fitness;
    ++first_loop;
  }

  std::cout << "    Printing the list of patterns sorted by code length for each order..." << std::endl;
  print_sorted_pattern_split_by_order(result_charts, order);

  
  //std::cout << "    Computing and printing gains to higher order models..." << std::endl;
  //print_gains_to_higher_order_models(cxt_map, order_leap, order); 


  // NB: result_charts has been changed from set to vector
  /*
    std::cout << "    Extracting the " <<  nb_best_of_each << " best models for each order..." << std::endl;
    get_n_best_contexts_by_weight(result_charts, nb_best_of_each, best_of_each);
    // print best of each category (number of bits set)
    for (unsigned int i = 0; i < best_of_each.size(); i++){
    //ofs << "# " << i << " bits on:" << std::endl;
    for (unsigned int j = 0; j < best_of_each[i].size(); j++)
    ofs << (*best_of_each[i][j]).first.to_string(order) << " " 
    << (*best_of_each[i][j]).second << " "
    << i << std::endl;
    ofs << std::endl;
    }
  */
  
  /*
    std::cout << "    Computing the soft model..." << std::endl;
    get_soft_context(result_charts, softPattern, order);
    ofs.precision(MPREAL_DIGIT_PRECISION);
    cerr.precision(MPREAL_DIGIT_PRECISION);
    // print a posteriori prob of each relative position
    ofs << "Soft context:"  << std::endl;
    for(int i = 0; i < order; i++)
    ofs << softPattern[i] << " ";
    ofs << std::endl;
  */
  std::cout << "    Execution complete." << std::endl;
}
  
#endif
