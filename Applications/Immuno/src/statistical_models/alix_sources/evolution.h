#ifndef __FITNESS__
#define __FITNESS__
//#include "__leaks.h"
#include <iostream>
#include "math.h"
#include "statmodel.h"

#include "TreeAlphabet.h"
#include "pruningTree.h"

#include "individual.h"

#include "Timers.h"

#include "population.h"

//#include "../sgi/vector.h"

//#include <list>


using namespace std;

// by the moment, if you are using trees this should be -1 (because of the memory requirements)
#define MAX_LINEAR -1 // 2^MAX_LINEAR is the threshold for using statmodel_linear, if there are more possible states than this number we use a hash table to store statistics
//use -1 if you want to use hash tables always



#define DEF_POPSIZE 200
#define DEF_NGENERATIONS 10
#define DEF_GAMMA 0.7
#define DEF_NBINS 20
#define DEF_SURVIVORS 0
#define DEF_MUTRATE 1e-4
#define DEF_MUTMIX 0.5

typedef cxtbitstring chromosome;


class evolution {
  friend class population;
  int popsize;            // population size
  int ngenerations;       // number of generations
  double gamma;           // parameter of geometric distribution for prob of reproducing
  int nbins;                      // number of bins in scaled (piecewise uniform) geom distribution
  int survivors;  // fraction of best chromosomes that survive intact in one evolution step
  double mutrate;     // mutation rate for individual genes
  double mutmix;          // mix of mutations (fraction of flips vs. transpositions)
  //      double fliprate;        // flip rate (mutrate*mutmix)
  //      double transprate;  // transposition rate (mutrate*transprate)
  double fliprate;     
  double swaprate;     



public:
  evolution() {}
  evolution(int ps, int ng, double g, int nb, int surv, double mut, double mmix)
    :popsize(ps),
     ngenerations(ng),
     gamma(g),
     nbins(nb),
     survivors(surv),
     mutrate(mut),
     mutmix(mmix)
  {/*fliprate = mutrate*mutmix;
     transprate = mutrate*(1-mutmix);*/
  }


  void set_defaults(){
    popsize = DEF_POPSIZE;
    ngenerations = DEF_NGENERATIONS;
    gamma = DEF_GAMMA;
    nbins = DEF_NBINS;
    survivors = DEF_SURVIVORS;
    mutrate = DEF_MUTRATE;
    mutmix = DEF_MUTMIX;
  }

  int get_ngenerations() { return ngenerations; }
  void set_ngenerations(int n) {ngenerations=n; }
  int get_popsize() { return popsize; }
  void set_popsize(int p) { popsize = p;}
  void set_mutrate(double m) { mutrate = m; }
  void set_mutmix(double m) {mutmix=m;}
  void set_survivors(int s) {survivors = s; }
  double get_mutrate() { return mutrate; }
  void set_swaprate(double r) { swaprate = r; }
  void set_fliprate(double r) { fliprate = r; }


  void readparams(istream& is)
  {
    char line[256];
    char *title = "# Evolution parameters";
    is.getline(line, 256);
    if ( strncmp(line,title, strlen(title)) ) {
      cerr << "********* Bad evolution parameters file" << endl;
    }
    is >> popsize >> ngenerations >> gamma >> nbins >> survivors >> mutrate >> mutmix;
    if ( !is ) {
      cerr << "********* Bad evolution parameters file" << endl;
    }
  }
  void print(ostream& os)
  {
    os << "Pop size: " << popsize
       << " generations: " << ngenerations
      //<< " gamma: " << gamma
      //<< " nbins: " << nbins
       << " survivors: " << survivors
       << " swaprate: " << swaprate
       << " fliprate: " << fliprate << endl;
  }

};



template <class POPU, class MODEL> class fitness {
  POPU old_popul;
  int  has_old;
public:
  int * map;//kludge, shouldn't be public //order in which the positions in the context should be considered for the tree pruning

  //statistics of number and weight of the evaluated individuals
  unsigned long histoTree[MAX_CXT+1];
  unsigned long histoNoTree[MAX_CXT+1];
  unsigned long long numberOfNodesBeforePruning;
  unsigned long long numberOfStatesWithStatsAfterMarginal;
  fitness(){
    has_old = 0;
    numberOfNodesBeforePruning=0;
    numberOfStatesWithStatsAfterMarginal=0;
    for(int i=0;i<MAX_CXT+1;i++){
      histoTree[i]=0;
      histoNoTree[i]=0;
    }
  }
  int popfitness(POPU& popul,  MODEL& smodel, int with_trees=0,int threshold_trees=-1,int recalculateAll=0,int erase=0);
  FLOAT_TYPE chromofitness(const chromosome& cxb, MODEL& smodel,int with_trees ,int printStatistics,char * filenameToSaveTree,int & height,vector<bool> * desc=0);
  //FLOAT_TYPE chromofitness2(const chromosome& cxb, MODEL& smodel,int with_trees ,int printStatistics,char * filenameToSaveTree,int & height, MODEL & mstat);
  FLOAT_TYPE chromofitness3(const chromosome& cxb, MODEL& smodel,int with_trees,int printStatistics,char * filenameToSaveTree,int & height, MODEL & mstat );

  void createDefaultMap(){
    map = new int [MAX_CXT];
    for(int i=0;i<MAX_CXT;i++)
      map[i]=i;
  }

  void readmap(istream& is)//, int K) K shouldn't be used since, what matters is the size of the cxtbitstring
  {
    // be careful, the most significative positions should be first in the map file

    char line[256];
    char *title = "# Map file";
    is.getline(line, 256);
    if ( strncmp(line,title, strlen(title)) ) {
      cerr << "********* Bad mapfile" << endl;
    }
    map = new int [MAX_CXT];
    cout << "Reading map..." <<endl;
    for(int i=0;i<MAX_CXT;i++){
      is >> map[i];
      cout<< map[i]<<endl;
    }
    if ( !is ) {
      cerr << "********* Bad map file" << endl;
    }
  }
  int * getMap(){
    return map;
  }

  double genetic_optimize(cxtbitstring & c,int with_trees,statmodel_hashed & bigStats, int populsize, int survivors, double expectedFlips,	double expectedSwaps,	int scalingType,int crossoverType, int reproductionType,int hillClimbing, int weight_bound, char * pattern,bool stopWhenFit, int maxStallingGenerations,double stopWhenFitVal,unsigned long maxTimeAllowed, unsigned seed, timer tmr,ostream& os=cout);


  //this function makes alternately deletions and substitutions in the given subset of positions
  double greedy_optimize(cxtbitstring & c,int with_trees,statmodel_hashed & bigStats,int add,int subst,int del,int shortcut,int randPerm,int max_pers,timer tmr,double threshold=0,ostream& os=cout, chromosome *last=NULL);

  double greedy_add(cxtbitstring & c,int with_trees,statmodel_hashed & bigStats,timer tmr,ostream& os=cout,chromosome * last=NULL);

  void hill_climbing(cxtbitstring & c,double & c_fitness, int with_trees,statmodel_hashed & smodel,int N,ostream& os);


  //private:
  void randomPerm(int *arr,int size){//knuth shuffle
    for(int i=0;i<size;i++)
      arr[i]=i;
    for(int i=0;i<size;i++){
      int aux=arr[i];
      int r=individual::rng.uniform(size-i)+i;
      arr[i]=arr[r];
      arr[r]=aux;
    }
  }


  void histo(){
    //cout<<"Number of evaluated individuals with tree pruning"<<endl;
    unsigned long total=0;
    for(int i=0;i<MAX_CXT+1;i++){
      //	cout<<i<<'\t'<<histoTree[i]<<endl;
      total+=histoTree[i];
    }

    //cout<<"Number of evaluated individuals without tree pruning"<<endl;
    for(int i=0;i<MAX_CXT+1;i++){
      //	cout<<i<<'\t'<<histoNoTree[i]<<endl;
      total+=histoNoTree[i];
    }
    cout<<"Number of states with stats after marginal "<<numberOfStatesWithStatsAfterMarginal  <<endl;
    cout<<"Pruned states "<<numberOfNodesBeforePruning <<endl;
    cout<<"Total number of evaluated individuals "<<total<<endl;

  }



};





template <class POPU, class MODEL>
int fitness<POPU,MODEL>::popfitness(POPU& popul,  MODEL& smodel, int with_trees, int threshold_trees, int recalculateAll,int erase)
{
  individual ind2;
  double f;
  int ctnew = 0;

  for ( int i=0; i<popul.size(); i++ ) {

    if (!recalculateAll &&  has_old && old_popul.find_chromo(popul[i], ind2) )
      f = ind2.get_fitness();
    else {
      int height=0;

      cerr<<"Calculating fitness of individual "<<i;
      //	__leakbefore("chromofitness :",s1,s2,s3);
      if(threshold_trees>-1)
	if(with_trees && (popul[i].get_chromo().count()<=threshold_trees))
	  f = chromofitness(popul[i].get_chromo(),smodel, 1, 0, 0, height);
	else
	  f = chromofitness(popul[i].get_chromo(),smodel, 0, 0, 0, height);//here height is a dummy parameter
      //	__leakafter("just after the table destruction",s1,s2,s3);
      else
	f = chromofitness(popul[i].get_chromo(),smodel, with_trees, 0, 0, height);

      if((height>0)&&erase){
	chromosome c=popul[i].get_chromo();
	int n_genes_to_erase=c.count() - height;
	if(n_genes_to_erase>0){
	  cerr<<"Erasing "<<n_genes_to_erase<<" genes"<<endl;
	  cerr<<"Before erasing ";
	  c.print(cerr,MAX_CXT);
	  cerr<<endl;
	  for(int j=MAX_CXT-1;(j>=0)&& n_genes_to_erase;j--)
	    if(c.get(map[j])){
	      c.reset(map[j]);
	      n_genes_to_erase--;
	    }
	  popul[i].set_chromo(c);
	  cerr<<"After erasing  ";
	  popul[i].get_chromo().print(cerr,MAX_CXT);
	  cerr<<endl;
	  //DEBUG
	  //double f2 = chromofitness(popul[i].get_chromo(),smodel, 1, 0, 0, height);
	  //cerr<<"Fitness before "<<f<<endl;
	  //cerr<<"Fitness after "<<f2<<endl;

	}
      }

      cerr<<" done."<<endl;
      ctnew++;
    }
    popul[i].set_fitness(f);
  }
  has_old = true;
  old_popul = popul;
  return ctnew;
}x
template <class POPU, class MODEL>
FLOAT_TYPE fitness<POPU,MODEL>::chromofitness(const chromosome& cxb, MODEL& smodel,int with_trees,int printStatistics,char * filenameToSaveTree,int & height,vector<bool> * desc){//height is used to return the height of the tree after pruning, only when trees are used obviously
  //__leakbefore("just before table creation",ss1,ss2,ss3);
  FLOAT_TYPE f, d;

  int weight=cxb.count();
  if(with_trees)
    histoTree[weight]++;
  else
    histoNoTree[weight]++;

  if(with_trees)
    cerr<<"WITH TREES"<<endl;
  //double s=log((double)smodel.size())/log(2.0);
  //if(cxb.count() + log((double)SIZE_FACTOR)/log(2.0) > s) //make a table of the same size  //we are checking if 2^(pattern weight)*SIZE_FACTOR>smodel.size()
  //	if(cxb.count() > s){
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

    numberOfStatesWithStatsAfterMarginal+=mstat.size();



    if(!with_trees){
      /*			ITERATOR iter = mstat.getAllCountSets().begin();
				unsigned long nonocurring=0;
				for (; iter != mstat.getAllCountSets().end(); ++iter) {
				for(int j=0;j<alphabet::getCard();j++)
				if((*(iter.second()))[j]==0)
				nonocurring++;
				}
				cout<<"Total non-ocurring symbols "<<nonocurring<<endl;
      */
      d=mstat.KTcodelength(printStatistics, printStatistics);
    }else{


      pruningTree<TreeAlphabet,vector<countset> > t;//in fact, we are not using a vector to put the statistics in, but this is a kludge
      unsigned long long numberOfNodesBeforePruning;
      d=t.buildOptimalTree2(mstat.getAllCountSets(),cxb,map,numberOfNodesBeforePruning);
      //t.countLeaves();//debug			
      //t.saveGraph("justafterpruning");

      this->numberOfNodesBeforePruning+=numberOfNodesBeforePruning;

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
    //		mstat.set_nstates(1<<cxb.count());//very important to use the big vector appropiately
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
	//	    cout<<t;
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


  //	mstat.clear();//just for finding leaks

  //__leakafter("just after the table creation",ss1,ss2,ss3);

#ifdef _CHECK_NUMERIC_
  cout<<"NOT NORMALIZED"<<endl;
  f=d;
#else
  //f= d/smodel.get_totcount();
  f=d;
#endif

  //	__leakbefore("just before table deletion",s1,s2,s3);
  //	__leakafter("just after the table destruction",s1,s2,s3);

  return f;
}

template <class POPU, class MODEL>
FLOAT_TYPE fitness<POPU,MODEL>::chromofitness3(const chromosome& cxb, MODEL& smodel,int with_trees,int printStatistics,char * filenameToSaveTree,int & height, MODEL & mstat ){//height is used to return the height of the tree after pruning, only when trees are used obviously
  //__leakbefore("just before table creation",ss1,ss2,ss3);
  FLOAT_TYPE f, d;

  if(with_trees)
    cerr<<"WITH TREES"<<endl;
  //double s=log((double)smodel.size())/log(2.0);
  //if(cxb.count() + log((double)SIZE_FACTOR)/log(2.0) > s) //make a table of the same size  //we are checking if 2^(pattern weight)*SIZE_FACTOR>smodel.size()
  //	if(cxb.count() > s){
  if(cxb.count() > MAX_LINEAR){
    //cerr<<"HASHED"<<endl;
    cerr<<"chromo3:Requesting a table of size "<<smodel.size()<<endl;
    mstat.init(0,0,smodel.size());//the 0's are for the dummy parameters, last 0 is because we want a table of the same size to prevent resizing

    /*static int firstTimeHashed=1;
      static MODEL mstat;//we make it static to avoid calling new and delete for each individual
      if(firstTimeHashed){
      cerr<<"chromo1:Requesting a table of size "<<smodel.size()<<endl;
      mstat.init(0,0,smodel.size());//the 0's are for the dummy parameters
      firstTimeHashed=0;
      }*/

    //__leakbefore("just before table deletion",ss1,ss2,ss3);

    //cerr<<"Acá demora, peso: "<<cxb.count()<<endl;
    smodel.marginal(cxb,mstat);//it doesn't need the map


    if(!with_trees)
      d=mstat.KTcodelength();
    else{

      pruningTree<TreeAlphabet,vector<countset> > t;//in fact, we are not using a vector to put the statistics in, but this is a kludge
      d=t.buildOptimalTree2(mstat.getAllCountSets(),cxb,map);

      height=t.height();

      if(filenameToSaveTree){
	t.saveGraph(filenameToSaveTree);
	//t.saveGraph("arbol.txt");
	cout<<"Tree Height :"<<t.height()<<endl;


	cout<<"Average Leave Depth :"<<t.averageLeaveDepth()<<endl;


      }
    }



    mstat.clear();//clean for the next person
    //__leakafter("just before table deletion",ss1,ss2,ss3);

  }
#ifdef _CHECK_NUMERIC_
  cout<<"NOT NORMALIZED"<<endl;
  f=d;
#else
  //f= d/smodel.get_totcount();
  f=d;
#endif

  //	__leakbefore("just before table deletion",s1,s2,s3);
  //	__leakafter("just after the table destruction",s1,s2,s3);

  return f;
}

/*
// there's a bug here?
template <class POPU, class MODEL>
FLOAT_TYPE fitness<POPU,MODEL>::chromofitness2(const chromosome& cxb, MODEL& smodel,int with_trees,int printStatistics,char * filenameToSaveTree,int & height, MODEL & mstat )//height is used to return the height of the tree after pruning, only when trees are used obviously
{

FLOAT_TYPE f, d;

if(with_trees)
cerr<<"WITH TREES"<<endl;

cerr<<"HASHED"<<endl;
//static int firstTimeHashed=1;
//static MODEL mstat;//we make it static to avoid calling new and delete for each individual
//if(firstTimeHashed){
cerr<<"chromo2:Requesting a table of size "<<smodel.size()<<endl;
mstat.init(0,0,smodel.size());//the 0's are for the dummy parameters, last 0 is because we want a table of the same size to prevent resizing
//firstTimeHashed=0;
//}

//__leakbefore("just before table deletion",ss1,ss2,ss3);

smodel.marginal(cxb,mstat);//it doesn't need the map

if(!with_trees)
d=mstat.KTcodelength();
else{
TEMPORARY
pruningTree<BinaryAlphabet,vector<countset> > t;//in fact, we are not using a vector to put the statistics in, but this is a kludge
d=t.buildOptimalTree2(mstat.getAllCountSets(),cxb,map);

height=t.height();

if(filenameToSaveTree){
t.saveGraph(filenameToSaveTree);
cout<<"Tree Height :"<<t.height()<<endl;
cout<<"Average Leave Depth :"<<t.averageLeaveDepth()<<endl;
END TEMPORARY
//	    cout<<t;
}


//mstat.clear();//clean for the next person

#ifdef _CHECK_NUMERIC_
cout<<"NOT NORMALIZED"<<endl;
f=d;
#else
f= d/smodel.get_totcount();
#endif


return f;
}
*/

#define SUBS_INSIST 1 //we want to insist on substitutions
//add_insist and del_insist are not working since it lacks some logic analogous to what is done in substitutions
//improved again, etc
#define ADD_INSIST 0 //we want to insist on add
//#define DEL_INSIST 0 //we want to insist on del //defined as a variable now.
//#define _PERSEV 1
//#define BOUNCE 1

template <class POPU, class MODEL>
double fitness<POPU,MODEL>::greedy_add(cxtbitstring & c,int with_trees,statmodel_hashed & bigStats,timer tmr,ostream& os,chromosome * last){
  os<<"Optimizing   :";
  cerr<<"GREEDY"<<endl;
  c.print(os);
  os<<endl;

  int h;

  FLOAT_TYPE best_f=chromofitness(c,bigStats,with_trees,0,0,h);//get the statistics and the fitness for the given pattern
  os<<"Comparing with "<<best_f<<endl;

  cxtbitstring best_c=c;

  int improvement_during_additions;

  FLOAT_TYPE temp_best_f;
  cxtbitstring temp_best_c;


  int insist=1;
  while(insist){
    insist=0;

    os<<"ADDITIONS"<<endl;

    temp_best_f=best_f;
    temp_best_c=best_c;

    for(int i=0;i<MAX_CXT;i++){
      if(!best_c.get(i)){
	cerr<<"Adding position "<<i<<endl;
	cxtbitstring c1(best_c);
	c1.set(i);

	h=0;
	FLOAT_TYPE f1 = chromofitness(c1,bigStats,with_trees,0,0,h);//here we need to use small_stats
	cerr<<"Fitness calculated "<<f1<<endl;


	if((f1<temp_best_f)){
	  os<<"Improved, now comparing with "<<f1<<endl;

	  int erase=1;
	  if((h>0)&&erase){
	    int n_genes_to_erase=c1.count() - h;
	    if(n_genes_to_erase>0){
	      os<<"Erasing "<<n_genes_to_erase<<" genes"<<endl;
	      os<<"Before erasing ";
	      c1.print(os,MAX_CXT);
	      os<<endl;
	      for(int j=MAX_CXT-1;(j>=0)&& n_genes_to_erase;j--)
		if(c1.get(map[j])){
		  c1.reset(map[j]);
		  n_genes_to_erase--;
		}
	      os<<"After erasing  ";
	      c1.print(os,MAX_CXT);
	      os<<endl;
	      //DEBUG
	      double fAUX = chromofitness(c1,bigStats,with_trees,0,0,h);
	      cerr<<"Fitness before "<<f1<<endl;
	      cerr<<"Fitness after "<<fAUX<<endl;

	    }
	  }



	  improvement_during_additions=1;

	  temp_best_c=c1;
	  temp_best_f=f1;
	}

      }
    }


    if(improvement_during_additions){
      os<<"Improved with addition: "<<endl;temp_best_c.print(os);
      os<<endl<<"Code length "<<temp_best_f<<endl;

      os<<"Time since beginning ";
      tmr.print("",os);

      best_f=temp_best_f;
      best_c=temp_best_c;


    }
  }
  c=best_c;
  return best_f;

}

//tries to improve c by fliping N positions
template <class POPU, class MODEL>
void fitness<POPU,MODEL>::hill_climbing(cxtbitstring & c,double & c_fitness, int with_trees,statmodel_hashed & smodel,int N,ostream& os){
  for(int i = 0;i < N;i++){
    cxtbitstring tempcxb = c;
    int pos = individual::rng.uniform(MAX_CXT);//needs to be initialized
    tempcxb.flip(pos);
    int h;
    double tempfitness = chromofitness(tempcxb,smodel,with_trees,0,0,h);
    if( tempfitness < c_fitness){
      os<<"Improved by hillclimbing"<<endl;
      c = tempcxb;
      c_fitness = tempfitness;
      c.print(os);
      os<<"Fitness: "<<c_fitness<<endl;
    }
  }
}

typedef individual INDI;

struct ltCFP
{
  bool operator()(const INDI & i1,const  INDI & i2) const{
    return ((i1 < i2)||((i1.get_fitness() == i2.get_fitness())&&(i1.get_chromo() < i2.get_chromo()))); //lower fitness or equal fitness but different chromosome
  }
};
#define RANKING_SIZE 10


template <class POPU, class MODEL>
double fitness<POPU,MODEL>::genetic_optimize(cxtbitstring & c,int with_trees,statmodel_hashed & sts, int populsize, int survivors, double expectedFlips,	double expectedSwaps,	int scalingType,int crossoverType, int reproductionType,int hillClimbing, int weight_bound, char * pattern,bool stopWhenFit, int maxStallingGenerations,double stopWhenFitVal,unsigned long maxTimeAllowed,unsigned seed, timer tmrTotal,ostream& os){
  timer tmr;
  tmr.reset();

  set<INDI, ltCFP> bestChromos;
  cxtType ct=_1D;

  evolution evol;
  evol.set_defaults();
  evol.set_popsize(populsize);
  //evol.set_ngenerations(generations);
  //evol.set_mutrate(mutrate);
  //evol.set_mutmix(mutmix);
  evol.set_survivors(survivors);
  evol.set_swaprate(expectedSwaps/MAX_CXT);
  evol.set_fliprate(expectedFlips/MAX_CXT);
  evol.print(cout);

  int weight_threshold=MAX_CXT;//kludge

  int bigK=MAX_CXT;
  cout << "Initializing population of " << evol.get_popsize() << " individuals, k = " << bigK << endl;


  population world(populsize, bigK,scalingType,crossoverType,reproductionType);

  cout<<"Weight bound="<<weight_bound<<endl;
  world.RandomInitial(populsize, bigK, seed,weight_bound);//,weight_bound);

  if(pattern){
    //chromosome cxbFull;
    //cxbFull.set();
    //cout<<"2D pattern"<<endl;
    //pcxt->print_pattern(cxbFull,cout);
    cout<<"Including the given pattern ";
    chromosome cxb(pattern);
    cxb.print(cout,MAX_CXT);
    cout<<endl<<"in the first generation"<<endl;
    individual indiv;
    indiv.set_chromo(cxb);
    world.setIndiv(0,indiv);//overwrite the 0th individual of the random population with the given one
  }
	
  tmr.printreset();

  int do_trees=with_trees; //determines if trees must be used or not for fitness calculation
  /*if(((weight==-1)&&(whentostarttrees==-1))||(whentostarttrees==0))
    do_trees=1;*/
  int recalculateAll=0; // this is used in order to force recalculation when we start using trees

  chromosome last_best(world[0].get_chromo());
  double last_best_fit=DBL_MAX;
  int stallingCounter=0;

  bool finish=false;
#ifdef SDK
  //	for ( int g=0; (!stopWhenFit)&&(g<evol.get_ngenerations())||(stopWhenFit)&&(last_best_fit>stopWhenFitVal)&&(tmrTotal.getUserTime()<maxTimeAllowed); g++ ) {			
  for ( int g=0; (!stopWhenFit)&&(stallingCounter<maxStallingGenerations)||(stopWhenFit)&&(last_best_fit>stopWhenFitVal)&&(tmrTotal.getUserTime()<maxTimeAllowed); g++ ) {
	
#else
    for ( int g=0; (!stopWhenFit)&&(g<evol.get_ngenerations())||(stopWhenFit)&&(last_best_fit>stopWhenFitVal)&&(tmrTotal.elapsed()<maxTimeAllowed); g++ ) {
      //	for ( int g=0; (homogeneityStop)&&(world.homogeneity()<homogeneityThreshold)||(stallStop)&&(stallingCounter<maxStallingGenerations)||(stopWhenFit)&&(last_best_fit>stopWhenFitVal)&&(tmrTotal.elapsed()<maxTimeAllowed); g++ ) {

#endif
	


      cerr<<"Computing generation "<< g << endl;
      cout << "Generation " << g << " : computing fitness ...";

      int ctnew = popfitness(world, sts,do_trees,weight_threshold,recalculateAll,1);
      //do_trees=with_trees;//we don't do trees for the 0-th generation but we do for the rest
      if(recalculateAll)
	recalculateAll=0;


      cout << "evaluated " << ctnew << " new individuals" << endl;

      cout << "sorting ..." << endl;
      world.sortit();
	

      if(hillClimbing){
	cout<<"Hillclimbing on the best individual..."<<endl;
	double best_fitness=world[0].get_fitness();
	cxtbitstring best_chromo=world[0].get_chromo();
	hill_climbing(best_chromo,best_fitness, with_trees,sts,hillClimbing,cout);
	if(best_fitness<world[0].get_fitness()){
	  cout<<"Replacing best"<<endl;
	  world[0].set_chromo(best_chromo);
	  world[0].set_fitness(best_fitness);
	}
      }

      if(maxStallingGenerations&&g&&(last_best==world[0].get_chromo())){
	stallingCounter++;
	if(stallingCounter==maxStallingGenerations)
	  finish=true;
      }else
	stallingCounter=0;



      //if(greedy){
      //	if(!(last_best==world[0].get_chromo())/*||(g==0)*/){//if best has changed
      //		cerr<<"Trying to improve best individual with greedy addition"<<endl;
      //		chromosome cxb(world[0].get_chromo());
      //		//chromosome pos;
      //		//pos.set();
      //		double f_res=fit.greedy_add(cxb,do_trees,sts.model(),tmrTotal);

      //		if(!(cxb==world[0].get_chromo())){
      //			cout<<"Greedy improvement, substituting worst"<<endl;
      //			cout<<"Adding :"<<endl;
      //			cxb.print(cout);
      //			cout<<endl;

      //			individual indiv;
      //			indiv.set_chromo(cxb);
      //			indiv.set_fitness(f_res);
      //			world.setIndiv(world.size()-1,indiv);//overwrite the 0th individual of the random population with the given one

      //			cout << "sorting again..." << endl;
      //			world.sortit();
      //		}
      //	}
      //}

      //if(!(last_best==world[0].get_chromo()))
      histo();


      last_best=world[0].get_chromo();
      last_best_fit=world[0].get_fitness();

      world.print();



      //		if(ct==_2D)
      //			world.print_best2Dpattern(c2D);
      //		else if(ct==_PAR2D)
      //			world.print_bestPARpattern(cPAR);


      if(bestChromos.empty()) ///generacion inicial
	for(int i=0;(i<world.size())&&(bestChromos.size()<RANKING_SIZE);i++)
	  bestChromos.insert(world[i]);//inserts a copy of the individuals
      else{
	int stop=0;
	for(int i=0;(i<world.size())&&!stop;i++)
	  if(world[i] < *bestChromos.rbegin()){
	    bestChromos.insert(world[i]);
	    if(bestChromos.size()>RANKING_SIZE)
	      bestChromos.erase(*bestChromos.rbegin());
	  }else
	    stop=0;
      }
#ifdef _DEBUG
      cout<<"Best individuals found :"<<endl;
      for(set<INDI, ltCFP>::iterator it=bestChromos.begin();it!=bestChromos.end();it++){
	it->get_chromo().print(cout);
	cout<<endl<<"Fitness: "<<it->get_fitness()<<endl;
      }
#endif

      cout << "Generation " << g << " " << flush;
      tmr.printreset("Fitness+sorting");
      cout<<"Total time since beginning ";
      tmrTotal.print();

      double weight=-1;

      cerr<<"WEIGHT "<<weight<<endl;
      cerr<<"DO TREES "<<do_trees<<endl;

      if(!do_trees){//once we begin using trees, we never stop until the end
	//do_trees=world.percentageBelowThreshold(portionpop,weight);

	do_trees=world.averageBelowThreshold(weight);
	if(do_trees){
	  cout<<"Beginning computation with trees, after the evolution, recalculating all existent individuals"<<endl;
	  recalculateAll=1;
	}


	//if(g==whentostarttrees-1)
	//	do_trees=1;
      }


      if((expectedFlips==0)&&(expectedSwaps==0)&&(world[0].get_chromo()==world[world.size()-1].get_chromo())){
	cout<<"CAN'T EVOLVE. STOP."<<endl;			
	break;//no mutation, homogenous population, can't evolve
      }

      //				if ( g < evol.get_ngenerations()-1 ) {
      if (!finish){
	cout << "Evolving ... " << endl;
	world.evolve(evol);
	tmr.printreset("Evolution");



      }




    }

#ifdef SDK
    if((stopWhenFit)&&(last_best_fit>stopWhenFitVal)&&(tmrTotal.getUserTime()>maxTimeAllowed)){
      cout<<tmrTotal.getUserTime()<<"  "<<maxTimeAllowed<<endl;

#else
      if((stopWhenFit)&&(last_best_fit>stopWhenFitVal)&&(tmrTotal.elapsed()>maxTimeAllowed)){
#endif
	cout<<"STOPPED because maxTimeAllowed reached"<<endl;
      }
      cout<<"Best individuals found :"<<endl;
      for(set<INDI, ltCFP>::iterator it=bestChromos.begin();it!=bestChromos.end();it++){
	it->get_chromo().print(cout);
	cout<<endl<<"Fitness: "<<it->get_fitness()<<endl;
      }

      //	for(set<INDI, ltCFP>::iterator it=bestChromos.begin();it!=bestChromos.end();it++){
      //		if(ct==_2D)
      //			c2D.print_pattern(it->get_chromo());
      //		else if(ct==_PAR2D)
      //			cPAR.print_pattern(it->get_chromo());
      //	}

      //checkWithAC(bestChromos.begin()->get_chromo(),with_trees,sts,fit,fname1,ct,data);

      c=bestChromos.begin()->get_chromo();
      return bestChromos.begin()->get_fitness();
      //return last_best_fit;
    }


    template <class POPU, class MODEL>
      double fitness<POPU,MODEL>::greedy_optimize(cxtbitstring & c,int with_trees,statmodel_hashed & bigStats,int add,int subst,int del,int shortcut,int randPerm,int max_pers, timer tmr,double threshold, ostream& os,chromosome * last){
      os<<"Optimizing   :";
      c.print(os);
      os<<endl;

      int del_param=del; //save del parameter to know if deletions must be turned on after a real improvement when doing persevering greedy.

      /*if(BOUNCE){
	add=1;
	del=0;
	subst=0;
	}*/


      int h;

      //we call a small cycle a deletion or substitution cycle

      FLOAT_TYPE best_f_before_smallcycle=chromofitness(c,bigStats,with_trees,0,0,h);//get the statistics and the fitness for the given pattern
      os<<"Comparing with "<<best_f_before_smallcycle<<endl;


      /*statmodel_hashed * small_stats=new statmodel_hashed;
	chromofitness3(c,bigStats,with_trees,0,0,h,*small_stats);//let's reduce stats
      */

      cxtbitstring best_c_before_smallcycle=c;

      double all_times_best_f=best_f_before_smallcycle;
      cxtbitstring all_times_best_c=best_c_before_smallcycle;


      cxtbitstring not_so_bad_c;
      FLOAT_TYPE not_so_bad_f;

      int improvement_during_substitutions;
      int improved_again;
      int improvement_during_deletions;
      int improvement_during_additions;
      int continue_anyway;

      int doSwaps=subst;

      int persevere=0;
      int DEL_INSIST=0;
      if(max_pers>0){
	persevere=1;
	DEL_INSIST=1;
	//del=0;
      }
      int persevering=0;
      do{
	improved_again=0;
	improvement_during_substitutions=0;
	improvement_during_deletions=0;
	improvement_during_additions=0;
	continue_anyway=0;
	FLOAT_TYPE temp_best_f;
	cxtbitstring temp_best_c;

	if(del){
	  int insist=1;
	  while(insist){
	    insist=0;

	    if(best_c_before_smallcycle.count()>0){//otherwise nothing to delete or substitute
	      os<<"DELETION"<<endl;

	      temp_best_f=best_f_before_smallcycle;//here we store the temporary best during a small cycle
	      temp_best_c=best_c_before_smallcycle;

	      //not_so_bad_f=DBL_MAX;

	      for(int i=0;i<MAX_CXT;i++){
		if(best_c_before_smallcycle.get(i)){
		  cerr<<"Deleting position "<<i<<endl;
		  cxtbitstring c1(best_c_before_smallcycle);
		  c1.reset(i);
		  cerr<<"Evaluating : ";
		  c1.print(cerr);
		  cerr<<endl;
		  FLOAT_TYPE f1 = chromofitness(c1,bigStats,with_trees,0,0,h);

		  /*
		    cerr<<small_stats->size();

		    FLOAT_TYPE f2 = chromofitness(c1,*small_stats,with_trees,0,0,h);
		    if(f1!=f2){
		    cerr<<"Something wrong with chromofitness3, etc"<<endl;
		    exit(10);
		    }*/

		  //DEBUG					FLOAT_TYPE f1 = fit.chromofitness(c1,bigStats,with_trees,0,0,h);
		  cerr<<"Fitness calculated "<<f1<<endl;
		  //cerr<<"Fitness calculated "<<f2<<endl;


		  if(f1<temp_best_f){
		    os<<"Improved, now comparing with "<<f1<<endl;
		    improvement_during_deletions=1;
		    improved_again=1;
		    temp_best_c=c1;
		    temp_best_f=f1;

		  }
		  //else if(persevere&&(f1<not_so_bad_f)){
		  //	not_so_bad_f=f1;
		  //	not_so_bad_c=c1;
		  //}

		}
	      }

	      if (improved_again) {
		improved_again=0;
		os<<"Improved with deletion: "<<endl;temp_best_c.print(os);
		os<<endl<<"Code length "<<temp_best_f<<endl;
		os<<"Time since beginning ";
		tmr.print("",os);
		histo();

		best_f_before_smallcycle=temp_best_f;
		best_c_before_smallcycle=temp_best_c;

		if(best_f_before_smallcycle<all_times_best_f){
		  //if(persevering){
		  //	persevering=0;
		  //	os<<"Real improvement!"<<endl;
		  //}
		  all_times_best_f=best_f_before_smallcycle;
		  all_times_best_c=best_c_before_smallcycle;
		}



		//reduce stats with the best pattern found during previous cycle
		/*statmodel_hashed * aux=new statmodel_hashed;
		  chromofitness3(best_c_before_smallcycle,*small_stats,with_trees,0,0,h,*aux);
		  delete small_stats;
		  small_stats=aux;
		*/

		insist=DEL_INSIST;

	      }
#define MOREVERBOSE
#ifdef MOREVERBOSE
	      os<<"Time since beginning ";
	      tmr.print("",os);
	      histo();
#endif

	    }
	  }
	}
	if(add){
	  if(persevering)
	    if(doSwaps)
	      subst=0;//skip substitutions, already done
	  int insist=1;
	  while(insist){
	    insist=0;

	    os<<"ADDITIONS"<<endl;

	    temp_best_f=best_f_before_smallcycle;
	    temp_best_c=best_c_before_smallcycle;

	    not_so_bad_f=DBL_MAX;

	    for(int i=0;i<MAX_CXT;i++){
	      if(!best_c_before_smallcycle.get(i)){
		cerr<<"Adding position "<<i<<endl;
		cxtbitstring c1(best_c_before_smallcycle);
		c1.set(i);

		h=0;
		FLOAT_TYPE f1 = chromofitness(c1,bigStats,with_trees,0,0,h);//here we need to use small_stats
		cerr<<"Fitness calculated "<<f1<<endl;


		if((f1<temp_best_f)){
		  os<<"Improved, now comparing with "<<f1<<endl;

		  int erase=1;
		  if((h>0)&&erase){
		    int n_genes_to_erase=c1.count() - h;
		    if(n_genes_to_erase>0){
		      os<<"Erasing "<<n_genes_to_erase<<" genes"<<endl;
		      os<<"Before erasing ";
		      c1.print(os,MAX_CXT);
		      os<<endl;
		      for(int j=MAX_CXT-1;(j>=0)&& n_genes_to_erase;j--)
			if(c1.get(map[j])){
			  c1.reset(map[j]);
			  n_genes_to_erase--;
			}
		      os<<"After erasing  ";
		      c1.print(os,MAX_CXT);
		      os<<endl;
		      //DEBUG
		      double fAUX = chromofitness(c1,bigStats,with_trees,0,0,h);
		      cerr<<"Fitness before "<<f1<<endl;
		      cerr<<"Fitness after "<<fAUX<<endl;

		    }
		  }



		  improvement_during_additions=1;

		  temp_best_c=c1;
		  temp_best_f=f1;
		}
		else if(persevere&&(f1<not_so_bad_f)){
		  not_so_bad_f=f1;
		  not_so_bad_c=c1;
		}

	      }
	    }


	    if(improvement_during_additions){
	      os<<"Improved with addition: "<<endl;temp_best_c.print(os);
	      os<<endl<<"Code length "<<temp_best_f<<endl;

	      os<<"Time since beginning ";
	      tmr.print("",os);
	      histo();

	      //improvement is negative
	      double improvement=100*(temp_best_f/best_f_before_smallcycle-1);


	      best_f_before_smallcycle=temp_best_f;
	      best_c_before_smallcycle=temp_best_c;



	      if(best_f_before_smallcycle<all_times_best_f){
		if(persevering){
		  persevering=0;
		  del=del_param;//turn on deletions if initially on
		  os<<"Real improvement!"<<endl;
		}
		all_times_best_f=best_f_before_smallcycle;
		all_times_best_c=best_c_before_smallcycle;
	      }

	      if(improvement>threshold){
		os<<"Not enough improvement: "<<improvement<<"%"<<endl;
		//break;//////////////BREAKING FOR!!!!!!!!!! DIRTY!!!!!!!!!
		improvement_during_additions=0;//break while
		improvement_during_deletions=0;//break while
	      }

	      /*
	      //reduce stats with the best pattern found during previous cycle
	      statmodel_hashed * aux=new statmodel_hashed;
	      chromofitness3(best_c_before_smallcycle,bigStats,with_trees,0,0,h,*aux);
	      delete small_stats;
	      small_stats=aux;
	      */

	      insist=ADD_INSIST;

	    }
#ifdef MOREVERBOSE
	    os<<"Time since beginning ";
	    tmr.print("",os);
	    histo();
#endif

	  }
	}

	if(subst){
	  if(persevering){
	    add=1;//turn on additions that have been disabled.
	    continue_anyway=1;	
	  }
	  int insist=1;
	  while(insist){
	    insist=0;
	    if (best_c_before_smallcycle.count() > 0) { //otherwise nothing to delete or substitute
	      //now try substitutions, we keep only the best substitution
	      os << "SUBSTITUTIONS" << endl;

	      temp_best_f = best_f_before_smallcycle;
	      temp_best_c = best_c_before_smallcycle;

	      int perm_i[MAX_CXT];
	      if(randPerm)
		randomPerm(perm_i,MAX_CXT);
	      else
		for(int m=0;m<MAX_CXT;m++)perm_i[m]=m;

	      //    for (int i = MAX_CXT - 1; (i >= 0);i--){
	      for (int ii = MAX_CXT - 1; (ii >= 0)&& !(improvement_during_substitutions&&shortcut); ii--) {
		int i=perm_i[ii];
		if (best_c_before_smallcycle.get(i)) {
		  cerr << "trying substitution of position " << i << endl;
		  //       for (int j = 0; (j < MAX_CXT);j++)

		  int perm_j[MAX_CXT];
		  if(randPerm)
		    randomPerm(perm_j,MAX_CXT);
		  else
		    for(int m=0;m<MAX_CXT;m++)perm_j[m]=m;

		  for (int jj = 0; (jj < MAX_CXT)&& !(improvement_during_substitutions&&shortcut); jj++){
		    int j=perm_j[jj];
		    if (!best_c_before_smallcycle.get(j)){
		      cerr << "with position " << j << endl;
		      cxtbitstring c1(best_c_before_smallcycle);
		      c1.reset(i);
		      c1.set(j);
		      FLOAT_TYPE f1 = chromofitness(c1, bigStats, with_trees, 0,
						    0, h); //here we need to use small_stats
		      //DEBUG							FLOAT_TYPE f1 = fit.chromofitness(c1,bigStats,with_trees,0,0,h);//here we need to use small_stats
		      cerr << "Fitness calculated " << f1 << endl;

		      if (f1 < temp_best_f) {
			os << "Improved, now comparing with " << f1 << endl;
			improvement_during_substitutions = 1;
			improved_again=1;

			temp_best_c = c1;
			temp_best_f = f1;

			insist=SUBS_INSIST;
		      }
		    }
		  }
		}
	      }


	      if (improved_again) {
		improved_again=0;
		os << "Improved with substitution: "<<endl;
		temp_best_c.print(os);
		os << endl << "Code length " << temp_best_f << endl;

		os<<"Time since beginning ";
		tmr.print("",os);
		histo();

		best_f_before_smallcycle = temp_best_f;
		best_c_before_smallcycle = temp_best_c;

		if(best_f_before_smallcycle<all_times_best_f){
		  if(persevering){
		    persevering=0;
		    del=del_param;//turn on deletions if initially on
		    os<<"Real improvement!"<<endl;
		  }
		  all_times_best_f=best_f_before_smallcycle;
		  all_times_best_c=best_c_before_smallcycle;
		}

		/*
		//reduce stats with the best pattern found during previous cycle
		statmodel_hashed * aux=new statmodel_hashed;
		chromofitness3(best_c_before_smallcycle,bigStats,with_trees,0,0,h,*aux);
		delete small_stats;
		small_stats=aux;
		*/

	      }
	    }
#ifdef MOREVERBOSE
	    os<<"Time since beginning ";
	    tmr.print("",os);
	    histo();
#endif
	  }
	}


	if(persevere&&!continue_anyway)//if continue_anyway has been set it means that we want to continue with additions after the substitutions
	  //			if((del&&(temp_best_c.count()>0))||(add&&(temp_best_c.count()<MAX_CXT)))//there is still something to do
	  //				if((!del&&!improvement_during_substitutions&&!improvement_during_additions)
	  //					||(!add&&!improvement_during_substitutions&&!improvement_during_deletions)){


	  if((add&&(temp_best_c.count()<max_pers)|| del&&(temp_best_c.count()>0))&&(!improvement_during_substitutions&&!improvement_during_additions&&!improvement_during_deletions )){
	    continue_anyway=1;
	    os<<"Best at this moment is"<<endl;
	    all_times_best_c.print(os);
	    os<<endl<<"With code length: "<<all_times_best_f<<endl;

	    os<<"Can't improve, let's continue anyway with: ";
	    temp_best_c=not_so_bad_c;
	    temp_best_f=not_so_bad_f;			
	    temp_best_c.print(os);
	    os<<endl<<"Code length "<<temp_best_f<<endl;

	    best_f_before_smallcycle=temp_best_f;
	    best_c_before_smallcycle=temp_best_c;

	    persevering=1;


	    //subst=0;//stop doing substitutions
	    if(doSwaps){
	      subst=1;//let's go for substituions on the not so bad pattern
	      add=0; //do substitutions right now, and the continue with additions
	    }else{
	      subst=0;
	      add=1;
	    }
	    //if(add)
	    del=0;//stop doing deletions to avoid infinite loops

	    if(last)
	      if(add&&(temp_best_c.count()==max_pers)||del&&(temp_best_c.count()==0))
		(*last)=best_c_before_smallcycle;




	    /*	if((temp_best_c.count()==max_pers)&&BOUNCE){
		os<<"REVERSING"<<endl;
		add=0;del=1;
		}*/
	    //statmodel_hashed * aux=new statmodel_hashed;;
	    //reduce stats with the best pattern found during previous cycle
	    //chromofitness2(best_c_before_smallcycle,*mstat_before_smallcycle,with_trees,0,0,h,*aux);
	    //delete mstat_before_smallcycle;
	    //mstat_before_smallcycle=aux;
	  }



      }while(improvement_during_deletions || improvement_during_substitutions ||improvement_during_additions||continue_anyway);

      //c=best_c_before_smallcycle;//return optimized pattern
      //return best_f_before_smallcycle;//return its fitness
      c=all_times_best_c;
      return all_times_best_f;



      /*os<<"Opt. result  :";
	c.print(os);
	os<<endl;*/


    }


    /* OLD VERSION
       template <class POPU, class MODEL>
       double fitness<POPU,MODEL>::optimize_in_positions(cxtbitstring & c,cxtbitstring & positions,int with_trees,statmodel_hashed & bigStats,int add,int subst,int del,int shortcut,int randPerm){
       cout<<"Optimizing   :";
       c.print(cout);
       cout<<endl<<"in positions :";
       positions.print(cout);
       cout<<endl;


       int h;

       //we call a small cycle a deletion or substitution cycle

       //cuando evaluamos sustituciones, necesariamente tenemos que usar las small_stats
       //cuando evaluamos borrados, podemos usar las ultimas estadisticas que tenemos (mstat_before_small_cycle)

       statmodel_hashed * small_stats=new statmodel_hashed;
       statmodel_hashed * mstat_before_smallcycle=new statmodel_hashed;

       //here we reduce the stats, to the positions considered, we are going to use small_stats when evaluating substitutions
       chromofitness2(positions,bigStats,with_trees,0,0,h,*small_stats);
       FLOAT_TYPE best_f_before_smallcycle=chromofitness2(positions&c,bigStats,with_trees,0,0,h,*mstat_before_smallcycle);//get the statistics and the fitness for the given pattern
       cout<<"Comparing with "<<best_f_before_smallcycle<<endl;

       cxtbitstring best_c_before_smallcycle=c;

       cxtbitstring not_so_bad_c;
       FLOAT_TYPE not_so_bad_f;

       int improvement_during_substitutions;
       int improved_again;
       int improvement_during_deletions;
       int improvement_during_additions;
       int continue_anyway;
       do{
       improved_again=0;
       improvement_during_substitutions=0;
       improvement_during_deletions=0;
       improvement_during_additions=0;
       continue_anyway=0;
       FLOAT_TYPE temp_best_f;
       cxtbitstring temp_best_c;

       if(del){
       if(best_c_before_smallcycle.count()>0){//otherwise nothing to delete or substitute
       cout<<"DELETION"<<endl;

       temp_best_f=best_f_before_smallcycle;//here we store the temporary best during a small cycle
       temp_best_c=best_c_before_smallcycle;

       not_so_bad_f=100000;

       for(int i=0;i<MAX_CXT;i++){
       if(best_c_before_smallcycle.get(i)&&positions.get(i)){
       cerr<<"Deleting position "<<i<<endl;
       cxtbitstring c1(best_c_before_smallcycle);
       c1.reset(i);
       cerr<<"Evaluating : ";
       c1.print(cerr);
       cerr<<endl;
       //FLOAT_TYPE f2 = chromofitness(c1,*mstat_before_smallcycle,with_trees,0,0,h);
       FLOAT_TYPE f1 = chromofitness(c1,bigStats,with_trees,0,0,h);

       //DEBUG					FLOAT_TYPE f1 = fit.chromofitness(c1,bigStats,with_trees,0,0,h);
       cerr<<"Fitness calculated "<<f1<<endl;
       //cerr<<"Fitness calculated "<<f2<<endl;


       if(f1<temp_best_f){
       cout<<"Improved, now comparing with "<<f1<<endl;
       improvement_during_deletions=1;

       temp_best_c=c1;
       temp_best_f=f1;
       }
       #ifdef _PERSEV
       else if(f1<not_so_bad_f){
       not_so_bad_f=f1;
       not_so_bad_c=c1;
       }
       #endif
       }
       }

       if(improvement_during_deletions){
       cout<<"Improved with deletion: ";temp_best_c.print(cout);
       cout<<endl<<"Code length "<<temp_best_f<<endl;

       best_f_before_smallcycle=temp_best_f;
       best_c_before_smallcycle=temp_best_c;
       statmodel_hashed * aux=new statmodel_hashed;;

       //reduce stats with the best pattern found during previous cycle
       chromofitness2(best_c_before_smallcycle,*mstat_before_smallcycle,with_trees,0,0,h,*aux);
       delete mstat_before_smallcycle;
       mstat_before_smallcycle=aux;
       }
       }
       }
       if(add){
       cout<<"ADDITIONS"<<endl;

       temp_best_f=best_f_before_smallcycle;
       temp_best_c=best_c_before_smallcycle;

       not_so_bad_f=100000;

       for(int i=0;i<MAX_CXT;i++){
       if(!best_c_before_smallcycle.get(i)&&positions.get(i)){
       cerr<<"Adding position "<<i<<endl;
       cxtbitstring c1(best_c_before_smallcycle);
       c1.set(i);

       FLOAT_TYPE f1 = chromofitness(c1,bigStats,with_trees,0,0,h);//here we need to use small_stats
       cerr<<"Fitness calculated "<<f1<<endl;


       if((f1<temp_best_f)){
       cout<<"Improved, now comparing with "<<f1<<endl;

       improvement_during_additions=1;

       temp_best_c=c1;
       temp_best_f=f1;
       }
       #ifdef _PERSEV
       else if(f1<not_so_bad_f){
       not_so_bad_f=f1;
       not_so_bad_c=c1;
       }
       #endif

       }
       }


       if(improvement_during_additions){
       cout<<"Improved with addition: ";temp_best_c.print(cout);
       cout<<endl<<"Code length "<<temp_best_f<<endl;

       best_f_before_smallcycle=temp_best_f;
       best_c_before_smallcycle=temp_best_c;
       statmodel_hashed * aux=new statmodel_hashed;;

       //reduce stats with the best pattern found during previous cycle
       chromofitness2(best_c_before_smallcycle,*mstat_before_smallcycle,with_trees,0,0,h,*aux);
       delete mstat_before_smallcycle;
       mstat_before_smallcycle=aux;
       }
       }

       if(subst){
       int insist=1;
       while(insist){
       insist=0;
       if (best_c_before_smallcycle.count() > 0) { //otherwise nothing to delete or substitute
       //now try substitutions, we keep only the best substitution
       cout << "SUBSTITUTIONS" << endl;

       temp_best_f = best_f_before_smallcycle;
       temp_best_c = best_c_before_smallcycle;

       int perm_i[MAX_CXT];
       if(randPerm)
       randomPerm(perm_i,MAX_CXT);
       else
       for(int m=0;m<MAX_CXT;m++)perm_i[m]=m;

       //    for (int i = MAX_CXT - 1; (i >= 0);i--){
       for (int ii = MAX_CXT - 1; (ii >= 0)&& !(improvement_during_substitutions&&shortcut); ii--) {
       int i=perm_i[ii];
       if (best_c_before_smallcycle.get(i)) {
       cerr << "trying substitution of position " << i << endl;
       //       for (int j = 0; (j < MAX_CXT);j++)

       int perm_j[MAX_CXT];
       if(randPerm)
       randomPerm(perm_j,MAX_CXT);
       else
       for(int m=0;m<MAX_CXT;m++)perm_j[m]=m;

       for (int jj = 0; (jj < MAX_CXT)&& !(improvement_during_substitutions&&shortcut); jj++){
       int j=perm_j[jj];
       if (!best_c_before_smallcycle.get(j) && positions.get(j)) {
       cerr << "with position " << j << endl;
       cxtbitstring c1(best_c_before_smallcycle);
       c1.reset(i);
       c1.set(j);
       FLOAT_TYPE f1 = chromofitness(c1, bigStats, with_trees, 0,
       0, h); //here we need to use small_stats
       //DEBUG							FLOAT_TYPE f1 = fit.chromofitness(c1,bigStats,with_trees,0,0,h);//here we need to use small_stats
       cerr << "Fitness calculated " << f1 << endl;

       if (f1 < temp_best_f) {
       cout << "Improved, now comparing with " << f1 << endl;
       improvement_during_substitutions = 1;
       improved_again=1;

       temp_best_c = c1;
       temp_best_f = f1;

       insist=SUBS_INSIST;
       }
       }
       }
       }
       }


       if (improved_again) {
       improved_again=0;
       cout << "Improved with substitution: ";
       temp_best_c.print(cout);
       cout << endl << "Code length " << temp_best_f << endl;

       best_f_before_smallcycle = temp_best_f;
       best_c_before_smallcycle = temp_best_c;
       statmodel_hashed * aux = new statmodel_hashed; ;

       //reduce stats with the best pattern found during previous cycle
       chromofitness2(best_c_before_smallcycle, * mstat_before_smallcycle,
       with_trees, 0, 0, h, * aux);
       delete mstat_before_smallcycle;
       mstat_before_smallcycle = aux;
       }
       }
       }
       }
       #ifdef _PERSEV
       if((del&&(temp_best_c.count()>0))||(add&&(temp_best_c.count()<MAX_CXT)))
       if((!del&&!improvement_during_substitutions&&!improvement_during_additions)
       ||(!add&&!improvement_during_substitutions&&!improvement_during_deletions)){
       if(del&&(not_so_bad_c.count()>0)||add&&(not_so_bad_c.count()<MAX_CXT)){
       continue_anyway=1;
       cout<<"Can't improve, let's continue anyway with: ";
       temp_best_c=not_so_bad_c;
       temp_best_f=not_so_bad_f;			
       temp_best_c.print(cout);
       cout<<endl<<"Code length "<<temp_best_f<<endl;

       best_f_before_smallcycle=temp_best_f;
       best_c_before_smallcycle=temp_best_c;
       statmodel_hashed * aux=new statmodel_hashed;;

       //reduce stats with the best pattern found during previous cycle
       chromofitness2(best_c_before_smallcycle,*mstat_before_smallcycle,with_trees,0,0,h,*aux);
       delete mstat_before_smallcycle;
       mstat_before_smallcycle=aux;
       }
       }
       #endif

       }while(improvement_during_deletions || improvement_during_substitutions ||improvement_during_additions||continue_anyway);
       delete small_stats;
       delete mstat_before_smallcycle;

       c=best_c_before_smallcycle;//return optimized pattern
       return best_f_before_smallcycle;//return its fitness




       cout<<"Opt. result  :";
       c.print(cout);
       cout<<endl;


       }

    */






#endif // __FITNESS__
