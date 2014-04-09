#include "individual.h"
#include <vector>
using namespace std;

random48 individual::rng;  // a global rng throughout

void individual::set_seed(int s) { rng.srand48(s); } 

bool operator<(const individual& a, const individual& b ) {
	return a.get_fitness() < b.get_fitness();
}

void individual::randomize(int wt, int bound) { // generate a random individual 

	int maxk;
	maxk = ngenes;	

	if ( maxk > MAX_CXT ) {
		cerr << "*** ERROR: individual.randomize: maxk=" << maxk << " too big. MAX_CXT = " << MAX_CXT << endl;
		exit(10);
	}

	if (wt==-1)
		if(bound==1)
			wt=1;
		else	
			wt=	rng.uniform((bound<maxk?bound:maxk)+1);

	int b;
	if ( wt > (maxk)/2 ) { 
		chromo.set();			
		chromo >>= (chromo.size()-maxk);//this is for cases when K!=MAX_CXT
		wt = maxk-wt;
		b = 1;
	}
	else {
		chromo.reset();
		b = 0;
	}
	for ( int i=0; i<wt; i++ ) {
		int l;
		do {
			l = rng.uniform(maxk); 
		} while ( chromo[l] != b );
		chromo.flip(l);
	}
	if ( chromo.count() != (b?(maxk-wt):wt) ) {
		cerr << "***WHAT? " << b << " " << chromo.count() <<" != " << wt << endl;
		exit(10);
	}
	//chromo.print();
}

#if 1
individual::individual(const individual& p1, const individual& p2, bool unifCrossover)
{
/*	if(unifCrossover){
		individual child;
		child.chromo.reset();

		child.chromo.set(l);
		
		child.set_ngenes();


	}else{*/
		// two individuals have sex and produce an offspring
		cxtset dif;
		individual child;
		vector<int> locations;
		//cerr<<"p2.ngenes "<<p2.ngenes<<endl;
		//cerr<<"p2.ngenes "<<p2.ngenes<<endl;

		for ( int i=0; i < p1.ngenes; i++ ) {
			if ( p1.chromo.cxtset::get(i) ) { // gene is set in p1
				locations.push_back(i);
			}
			if ( p2.chromo.cxtset::get(i) ) {
				locations.push_back(i);

			}
		}
		int nlocs = (int)locations.size();

#if 1
		int nnlocs = nlocs/2 + (nlocs%2)*rng.uniform(2);
#else
		int nnlocs = max<int>(p1.chromo.count(),p2.chromo.count());
//		int nnlocs = nlocs/2 + (nlocs%2);
#endif

		child.chromo.reset();
		child.set_ngenes(p1.ngenes);

		for ( int j=0; j<nnlocs; j++ ) {
			int l, k;
			do {
				k = rng.uniform(nlocs);
				l = locations[k];

			} while ( l < 0 );
			child.chromo.set(l);
			locations[k] = -1;//we erase the location
			//but locations can appear twice, so we must erase these occurences also
			if ( k && (locations[k-1]==l )) locations[k-1] = -1;
			if ( (k<(int)locations.size()-1) && locations[k+1]==l ) locations[k+1] = -1;
		}
		this->chromo = child.chromo;
		this->ngenes = child.ngenes;
		this->fitness = 0.0; // will be computed later
	//}
}
#else
//OR CROSSOVER
individual::individual(const individual& p1, const individual& p2, bool unifCrossover)
{
		individual child;
		child.chromo.reset();
		child.set_ngenes(p1.ngenes);
		child.set_chromo(p1.get_chromo()|p2.get_chromo());

		this->chromo = child.chromo;
		this->ngenes = child.ngenes;
		this->fitness = 0.0; // will be computed later

}
#endif

//parent 1 is this object, parent 2 is p2
void individual::crossover(const individual& p2,individual& child1,individual& child2 )
{
		child1.chromo.reset();
		child1.set_ngenes(this->ngenes);
		child1.fitness = 0.0;  // will be computed later

		child2.chromo.reset();
		child2.set_ngenes(this->ngenes);
		child2.fitness = 0.0;  // will be computed later


		for(int i=0;i<MAX_CXT;i++){
			if(rng.uniform(2)){		
				child1.chromo.set(i,this->chromo.get(i));
				child2.chromo.set(i,p2.chromo.get(i));
			}else{
				child1.chromo.set(i,p2.chromo.get(i));
				child2.chromo.set(i,this->chromo.get(i));
			}

		}
}

void individual::mutate(double mr, double mm)
{
	int weight=chromo.count();
	mutated = 0;
	double frate = mr*mm;
	double trate = mr*(1-mm);
	for ( int i=0; i<ngenes; i++ ) {
		if ( rng.d() < frate ) { 
			chromo.cxtset::flip(i);
			mutated += MUT_FLIP;
		}
		if ( (rng.d() < trate )&&weight) { // do "swap" type mutation:
			                     // flips location i and a random location
			                     // with value different from i's
			int t = chromo.get(i);
			chromo.cxtset::flip(i);
			int l = rng.uniform(ngenes-1); 
			int j = (i+l)%ngenes; // jump ahead a random distance in the chromosome
			// search for the first gene that is different and flip it
			for (int jj=0 ; jj < ngenes; j=(j+1)%ngenes, jj++ ) {
				if ( j==i ) continue; // don't flip gene i back
				if ( chromo.get(j) != t ) {
					chromo.cxtset::flip(j);
					break;
				}
			}
			mutated += MUT_SWAP;
		}
	}
}
