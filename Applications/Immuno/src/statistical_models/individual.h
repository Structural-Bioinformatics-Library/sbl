#ifndef __INDIVIDUAL__
#define __INDIVIDUAL__

#include "random48.h"
#include <set>
#include <cstdlib>
using namespace std;
#include "cxtbitstring.h"
//#include "binImgStats.h"

#define MUT_SWAP 1000
#define MUT_FLIP 1


class individual {
	cxtbitstring chromo;
	int ngenes;     // number of gene positions
	double fitness; // evaluated at the population level
	int parents[2];
	int mutated;
public:
            static random48 rng;

private:
	void set_defaults() {
		fitness = 0.0;
		chromo.reset();
		ngenes = chromo.size();
		parents[0]=parents[1]=-1;
		mutated=false;
	}
	void mutate_flip(double frate);
	void mutate_swap(double trate);

public:
	individual() { set_defaults(); }
	individual(int ng) { set_defaults(); ngenes = ng; }
	individual(const individual& i) {
		chromo=i.chromo;
		ngenes=i.ngenes;
		fitness=i.fitness;
		parents[0] = i.parents[0];
		parents[1] = i.parents[1];
		mutated = i.mutated;
	}

	individual& operator=(const individual& i){
	  chromo=i.chromo;
	  ngenes=i.ngenes;
	  fitness=i.fitness;
	  parents[0] = i.parents[0];
	  parents[1] = i.parents[1];
	  mutated = i.mutated;
	  return *this;
	}

	cxtbitstring get_chromo() const { return chromo; }

	//Added by Alix
	void set_chromo(cxtbitstring c){
		chromo=c;
	}


	double get_fitness() const { return fitness; }
	int *get_parents() { return parents; }
	void set_fitness(double f) { fitness = f; }
	void set_ngenes(int ng) { ngenes  = ng; }
	void set_parents(int p1, int p2) {
		parents[0]=p1;
		parents[1]=p2;
	}
	int count()  { return chromo.count(); }
	void randomize(int wt=-1, int bound=MAX_CXT); // generate a random individual
	individual(const individual& p1, const individual& p2, bool unifCrossover=false); // a child of p1 and p2
	void mutate(double mutrate, double mutmix);
	void reset_mutated() { mutated = 0; }
	int get_mutated() { return mutated;}
	static void set_seed(int s);
	bool operator==(const individual& ind1) {
		return chromo == ind1.chromo;
	}
	//agregado
	int get_ngenes(){return ngenes;}
	void crossover(const individual& p2,individual& child1,individual& child2 );
};



bool operator<(const individual& a, const individual& b );
#endif // __INDIVIDUAL__
