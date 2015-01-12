
//#include "__leaks.h"
#include <math.h>
#include "statmodel.h"
//#include "cxt.h"


//int countset::alpha = 0;

int comparects( const void *p1, const void *p2 ) {
  labeledcountset *l1 = (labeledcountset *)p1;
  labeledcountset *l2 = (labeledcountset *)p2;

  if ( l1->getct() < l2->getct() ) return 1;
  if ( l1->getct() > l2->getct() ) return -1;
  else return 0;
}

const double REL_THRESHOLD = 0.01;
FLOAT_TYPE statmodel_linear::KTcodelength(bool doprint, int verb)
{
  FLOAT_TYPE clen = 0.0;
  long totin = 0;
  unsigned int nstates = 0;
  vector<int> stats(alphabet::getCard());
  unsigned long i = 0;//for printing
  for (unsigned ind = 0; ind < nstates; ind++) {
    unsigned long  ntot;
    /*		if ( verb > STAT_NONVERBOSE ) {
		cout<<endl;
		cxtstring b(i);
		cout<<b.to_string()<<'\t';
		//cxt<fbindex2D> c;
		//c.print_pattern(b);
		//cout<<endl;
		//b.print();
		//cout<<endl;
		//cout <<  b << endl;
		//(iter.second())->print(); cout << endl;
		}
    */
    ntot=0;
    for(int j=0;j<alphabet::getCard();j++){
      stats[j] = (*(getCountset(ind)))[j];
      ntot+=stats[j];
    }
    if ( ntot ) {
      FLOAT_TYPE st_clen = KTEstimator(stats, alphabet::getCard());
#ifdef _CHECK_NUMERIC_
      if((st_clen>0)&&(clen+st_clen==clen)){
	cout<<"CATASTROPHIC"<<endl;
	cerr<<"CATASTROPHIC"<<endl;
      }
#endif

      clen += st_clen;

      if ( verb > STAT_NONVERBOSE ) {
	//cout<<i<<"\t";
	for(int j=0;j<alphabet::getCard();j++){
	  cout<<(double)stats[j]/(double)ntot<<'\t';
	}
	i++;
	cout<<"T "<<ntot<<endl;
      }

    }
    totin += ntot;
    nstates ++;
  }
  if ( doprint ) {
    cout << "Total samples in: " << totin << "  States: " << nstates << endl;
    cout << "Estimated code length: " << clen << " bits  CR = " << clen/totin << endl;
  }
  totcount = totin;
  this->nstates = nstates;
  return clen;
}

/*ONLY BINARY
  FLOAT_TYPE statmodel_linear::KTcodelength(bool doprint, int verb)
  {
  FLOAT_TYPE clen = 0.0;
  long totin = 0;
  vector<int> stats(2);

  for (unsigned i=0; i<nstates; i++) {
  unsigned long  ntot;
  //	if ( verb > STAT_NONVERBOSE ) {
  //		cxtbitstring b(i);
  //
  //			//b.print();
  //			cout <<  b << endl;
  //			(iter->second)->print(); cout << endl;
  //		}
  stats[0] = (*(getCountset(i)))[0];
  stats[1] = (*(getCountset(i)))[1];
  ntot = stats[0]+stats[1];
  if ( ntot ) {
  FLOAT_TYPE st_clen = KTEstimator(stats, 2);
  clen += st_clen;
  }
  totin += ntot;

  }
  if ( doprint ) {
  cout << "Total samples in: " << totin << "  States: " << nstates << endl;
  cout << "Estimated code length: " << clen << " bits  CR = " << clen/totin << endl;
  }
  totcount = totin;
  return clen;
  }
*/




//WARNING here, some variables are used without being intialized, says the compiler
/*void statmodel_linear::analyze() {
  unsigned ntot = 0;
  if ( lcts == 0 ) {
  lcts = new labeledcountset[nstates];
  }
  // make a copy of the context model, including state
  // numbers, so we can sort it
  for ( unsigned int s=0; s<nstates; s++ ) {
  lcts[s].init(cts[s]);
  lcts[s].label = (unsigned)s;
  ntot += lcts[s].getct();
  }
  if ( ntot != totcount ) {
  cerr << "**** PANIC: count mismatch (at statmodel::analyze())"
  << totcount << " != " << ntot << endl;
  abort();
  }

  // now sort contexts by order of occurrence
  qsort((void *)lcts, nstates, sizeof(lcts[0]), comparects);

  unsigned mins;
  double minpm = 1.0;
  int minb;
  for (unsigned int s=0; s<nstates; s++ ) {
  if ( (double)lcts[s].getct() < (double)totcount*rel_threshold )
  break;
  unsigned pm = totcount;
  int b;
  for ( unsigned a=0; a<alpha; a++ ) {
  unsigned c = lcts[s][a];
  if ( c < pm ) {
  b = a;
  pm = c;
  }
  }
  double dpm = (double)pm/lcts[s].getct();
  if ( dpm < minpm ) {
  minpm = dpm;
  mins = lcts[s].getlabel();
  minb = b;
  }
  }

  cout << "Sorted contexts: " << endl;
  print(rel_threshold);
  cout << endl;
  cout << "Min p = " << minpm << " = P(" << minb << "|0x" << hex << mins << ")" << dec << endl;
  cout << "Reliability threshold = " << rel_threshold << " satisfied by " << s << " states" << endl;


  }
*/

#ifdef _USE_STL_HASH_
void statmodel_hashed::incr(cxtstring& bs, int a)
{
  ITERATOR iter = hashtab.find(bs);
  if ( iter == hashtab.end() ) { // enter new element in table
    bincountset *ctrp = new bincountset[1];
    PAIR valuePair(bs, ctrp);
    hashtab.insert(valuePair);
    iter = hashtab.find(bs);
  }

  iter->second->incr(a);
}

#else
void statmodel_hashed::incr(cxtstring& bs, int a)
{

  ITERATOR iter = hashtab.find(bs);

  if ( iter == hashtab.end() ) { // enter new element in table
    //bincountset ctrp;
    PAIR valuePair;
    valuePair.key=bs;
    hashtab.insert(valuePair);
    iter = hashtab.find(bs);//WE'VE JUST INSERTED IT, WE SHOULD FIND IT!!
  }


  iter.second()->incr(a);

}
#endif




#ifdef _USE_STL_HASH_
FLOAT_TYPE statmodel_hashed::KTcodelength(bool doprint, int verb)
{
  FLOAT_TYPE clen = 0.0;
  long totin = 0;
  int nstates = 0;
  vector<int> stats(alphabet::getCard());
  ITERATOR iter = hashtab.begin();
  unsigned long i=0;//for printing
  for (; iter != hashtab.end(); ++iter) {
    unsigned long  ntot;
    if ( verb > STAT_NONVERBOSE ) {
      cout<<endl;
      cxtstring b(iter->first);
      cout<<b.to_string()<<'\t';
      //cxt<fbindex2D> c;
      //c.print_pattern(b);
      //cout<<endl;
      //b.print();
      //cout<<endl;
      //cout <<  b << endl;
      //(iter.second())->print(); cout << endl;
    }
    ntot=0;
    for(int j=0;j<alphabet::getCard();j++){
      stats[j] = (*(iter->second))[j];
      ntot+=stats[j];
    }
    if ( ntot ) {
      FLOAT_TYPE st_clen = KTEstimator(stats, alphabet::getCard());
#ifdef _CHECK_NUMERIC_
      if((st_clen>0)&&(clen+st_clen==clen)){
	cout<<"CATASTROPHIC"<<endl;
	cerr<<"CATASTROPHIC"<<endl;
      }
#endif
      
      clen += st_clen;
      
      if ( verb > STAT_NONVERBOSE ) {
	//cout<<i<<"\t";
	for(int j=0;j<alphabet::getCard();j++){
	  cout<<(double)stats[j]/(double)ntot<<'\t';
	}
	i++;
	cout<<"T "<<ntot<<endl;
      }

    }
    totin += ntot;
    nstates ++;
  }
  if ( doprint ) {
    cout << "Total samples in: " << totin << "  States: " << nstates << endl;
    cout << "Estimated code length: " << clen << " bits  CR = " << clen/totin << endl;
  }
  totcount = totin;
  this->nstates = nstates;
  return clen;
}
/* ONLY BINARY, be careful
   FLOAT_TYPE statmodel_hashed::KTcodelength(bool doprint, int verb)
   {
   FLOAT_TYPE clen = 0.0;
   long totin = 0;
   int nstates = 0;
   vector<int> stats(2);
   ITERATOR iter = hashtab.begin();
   for (; iter != hashtab.end(); iter++) {
   unsigned long  ntot;
   if ( verb > STAT_NONVERBOSE ) {
   cxtstring b(iter->first);

   //b.print();
   cout <<  b << endl;
   (iter->second)->print(); cout << endl;
   }
   stats[0] = (*(iter->second))[0];
   stats[1] = ((*iter->second))[1];
   ntot = stats[0]+stats[1];
   if ( ntot ) {
   FLOAT_TYPE st_clen = KTEstimator(stats, 2);
   #ifdef _CHECK_NUMERIC_
   if((st_clen>0)&&(clen+st_clen==clen)){
   cout<<"CATASTROPHIC"<<endl;
   cerr<<"CATASTROPHIC"<<endl;
   }
   #endif
   clen += st_clen;
   }
   totin += ntot;
   nstates ++;
   }
   if ( doprint ) {
   cout << "Total samples in: " << totin << "  States: " << nstates << endl;
   cout << "Estimated code length: " << clen << " bits  CR = " << clen/totin << endl;
   }
   totcount = totin;
   this->nstates = nstates;
   return clen;
   }
*/
#else
#ifdef _USE_STL_VECTOR_

FLOAT_TYPE statmodel_hashed::KTcodelength(bool doprint, int verb)
{
  FLOAT_TYPE clen = 0.0;
  long totin = 0;
  int nstates = 0;
  vector<int> stats(alphabet::getCard());
  ITERATOR iter = hashtab.begin();
  unsigned long i=0;//for printing
  for (; iter != hashtab.end(); ++iter) {
    // DEBUG
    // std::cerr << iter.first().to_string() << " " << iter.second()->to_string() << std::endl;
    // std::cerr << alphabet::getCard() << std::endl;
    unsigned long  ntot;
    if ( verb > STAT_NONVERBOSE ) {
      cout<<endl;
      cxtstring b(iter.first());
      cout<<b.to_string()<<'\t';
      //cxt<fbindex2D> c;
      //c.print_pattern(b);
      //cout<<endl;
      //b.print();
      //cout<<endl;
      //cout <<  b << endl;
      //(iter.second())->print(); cout << endl;
    }
    ntot=0;
    for(int j=0;j<alphabet::getCard();j++){
      stats[j] = (*(iter.second()))[j];
      ntot+=stats[j];
    }
    if ( ntot ) {
      FLOAT_TYPE st_clen = KTEstimator(stats, alphabet::getCard());
#ifdef _CHECK_NUMERIC_
      if((st_clen>0)&&(clen+st_clen==clen)){
	cout<<"CATASTROPHIC"<<endl;
	cerr<<"CATASTROPHIC"<<endl;
      }
#endif

      clen += st_clen;

      if ( verb > STAT_NONVERBOSE ) {
	//cout<<i<<"\t";
	for(int j=0;j<alphabet::getCard();j++){
	  cout<<(double)stats[j]/(double)ntot<<'\t';
	}
	i++;
	cout<<"T "<<ntot<<endl;
      }

    }
    totin += ntot;
    nstates ++;
  }
  if ( doprint ) {
    cout << "Total samples in: " << totin << "  States: " << nstates << endl;
    cout << "Estimated code length: " << clen << " bits  CR = " << clen/totin << endl;
  }
  totcount = totin;
  this->nstates = nstates;
  return clen;
}
#else
/* ONLY BINARY, BE CAREFUL
   FLOAT_TYPE statmodel_hashed::KTcodelength(bool doprint, int verb)
   {
   FLOAT_TYPE clen = 0.0;
   long totin = 0;
   int nstates = 0;
   int stats[2];
   ITERATOR iter = hashtab.begin();
   for (; iter != hashtab.end(); iter++) {
   unsigned long  ntot;
   if ( verb > STAT_NONVERBOSE ) {
   cxtstring b(iter.first());

   //b.print();
   cout <<  b << endl;
   (iter.second())->print(); cout << endl;
   }
   stats[0] = (*iter.second())[0];
   stats[1] = (*iter.second())[1];
   ntot = stats[0]+stats[1];
   if ( ntot ) {
   FLOAT_TYPE st_clen = KTEstimator(stats, 2);
   clen += st_clen;
   }
   totin += ntot;
   nstates ++;
   }
   if ( doprint ) {
   cout << "Total samples in: " << totin << "  States: " << nstates << endl;
   cout << "Estimated code length: " << clen << " bits  CR = " << clen/totin << endl;
   }
   totcount = totin;
   this->nstates = nstates;
   return clen;
   }
*/
#endif
#endif
FLOAT_TYPE statmodel_hashed::KTcodelengthNormal(bool doprint, int verb)
{
  FLOAT_TYPE clen = KTcodelength(doprint, verb);
  return clen/totcount;
}

void statmodel_hashed::print(int verb)
{
  KTcodelength(false, verb);
}

#ifdef _USE_STL_HASH_
void statmodel_hashed::marginal(const cxtbitstring& marg, statmodel_hashed& marg_stats)
{
  if ( hashtab.size() == 0 ) {
    cerr << "*** ERROR: trying to take marginal before gathering statistics" << endl;
    exit(10);
  }
  vector<int> stats(2);
  ITERATOR iter = hashtab.begin();
  for (; iter != hashtab.end(); iter++) {
    stats[0] = (*(iter->second))[0];
    stats[1] = (*(iter->second))[1];
    cxtstring key = (iter->first);
    key.opAnd(marg);
    cxthash::iterator iter2 = marg_stats.hashtab.find(key);
    if ( iter2 == marg_stats.hashtab.end() ) {
      bincountset *ctrp = new bincountset[1];
      PAIR valuePair(key, ctrp);
      marg_stats.hashtab.insert(valuePair);
      iter2 = marg_stats.hashtab.find(key);
    }
    iter2->second->merge(*(iter->second));//WARNING: this does not update totcount in statmodel
  }

}
#else
#ifdef _USE_STL_VECTOR_
void statmodel_hashed::marginal(const cxtbitstring& marg, statmodel_hashed& marg_stats)
{
  if ( hashtab.size() == 0 ) {
    cerr << "*** ERROR: trying to take marginal before gathering statistics" << endl;
    exit(10);
  }
  //vector<int> stats(alphabet::getCard());
  ITERATOR iter = hashtab.begin();
  cxtstring key;
  for (; iter != hashtab.end(); ++iter) {
    //stats[0] = (*(iter.second()))[0];
    //stats[1] = (*(iter.second()))[1];
    key = (iter.first());
    key.opAnd(marg);

    ITERATOR iter2 = marg_stats.hashtab.find(key);

    if ( iter2 == marg_stats.hashtab.end() ) {

      PAIR valuePair;

      valuePair.key=key;

      valuePair.datum.init(*(iter.second()));

      //			__leakbefore("inside marginal",s1,s2,s3);

      marg_stats.hashtab.insert(valuePair);
      //			marg_stats.hashtab.clear();

      //			__leakafter("inside marginal",s1,s2,s3);

      //iter2 = marg_stats.hashtab.find(key);

    }else{
      iter2.second()->merge(*(iter.second()));//WARNING: this does not update totcount in statmodel
    }
  }



#ifdef _DEBUG
  cerr<<"Collision rate "<<marg_stats.hashtab.collisionRate()<<endl;
  cerr<<"Load Factor "<<marg_stats.hashtab.loadFactor()<<endl;
  cerr<<"Number of elements inside "<<marg_stats.hashtab.size()<<endl;
  cerr<<"Hash table size "<<marg_stats.hashtab.getArrSize()<<endl;
  cerr<<"Max trials "<<marg_stats.hashtab.getMaxTrials()<<endl;
  /*	cerr<<"Max list length "<<marg_stats.hashtab.access.maxLength()<<endl;
	cerr<<"Avg non null list length "<<marg_stats.hashtab.access.avgNonNullListLength()<<endl;
	cerr<<"Over length 1 ratio "<<marg_stats.hashtab.access.overLength1Ratio()<<endl;
	cerr<<"Zero length ratio "<<marg_stats.hashtab.access.zeroLengthRatio()<<endl;
  */

#endif
}

#else
void statmodel_hashed::marginal(const cxtbitstring& marg, statmodel_hashed& marg_stats)
{
  if ( hashtab.size() == 0 ) {
    cerr << "*** ERROR: trying to take marginal before gathering statistics" << endl;
    exit(10);
  }
  //	int [2] stats; not used??
  ITERATOR iter = hashtab.begin();
  for (; iter != hashtab.end(); iter++) {
    //		stats[0] = (*(iter.second()))[0];
    //		stats[1] = (*(iter.second()))[1];
    cxtstring key = (iter.first());
    key &= marg;
    ITERATOR iter2 = marg_stats.hashtab.find(key);
    if ( iter2 == marg_stats.hashtab.end() ) {
      PAIR valuePair;
      valuePair.key=key;
      marg_stats.hashtab.insert(valuePair);
      iter2 = marg_stats.hashtab.find(key);
    }
    iter2.second()->merge(*(iter.second()));//WARNING: this does not update totcount in statmodel
  }
}
#endif
#endif

#ifndef _USE_STL_HASH_

 
void statmodel_hashed::marginal(const cxtbitstring& marg, statmodel_linear & marg_stats, int * map)
{
  if ( hashtab.size() == 0 ) {
    cerr << "*** ERROR: trying to take marginal before gathering statistics" << endl;
    exit(10);
  }

  cxtstring::maskB m;

  if(map)
    m.init2(marg,map);
  else{
    int mapAux[MAX_CXT];
    for(int i=0;i<MAX_CXT;i++)
      mapAux[i]=i;
    m.init2(marg,mapAux);
  }

  ITERATOR iter = hashtab.begin();
  for (; iter != hashtab.end(); ++iter) {
    cxtstring key = (iter.first());

    //unsigned long s=key.extract(marg);

    //cout<<"converting ..."<<endl<<key.to_string()<<endl;
    //cout<<"mask"<<endl;
    //cxtbitstring aux(marg);
    //aux.print();

    unsigned long s=0;
    int i=m.nextSymbol(key,1);

    int siz=marg.count();
    int j=siz-1;
    i=m.nextSymbol(key);

    while(i!=-1){
      s+=i*pow((double)ALPHABET_CARD,(double)j);
      i=m.nextSymbol(key);
      j--;
    }

    //cout<<"result "<<s<<endl;
    marg_stats.getCountset(s)->merge(*(iter.second()));//WARNING: this does not update totcount in statmodel
  }
}


#endif






//FLOAT_TYPE statmodel_hashed::marginalKTcodelength(const cxtbitstring& marg)
//{
//#ifdef _USE_STL_HASH_
//		statmodel_hashed margstat;
//#else
//		statmodel_hashed margstat(hashtab.size());//maybe we can do it smaller
//#endif
//
//		marginal(marg, margstat);
//
//		FLOAT_TYPE d = margstat.KTcodelength();
//
//		margstat.clear();
//		return d;
//}
//FLOAT_TYPE statmodel_hashed::marginalKTcodelengthNormal(const cxtbitstring& marg)
//{
//		FLOAT_TYPE d = marginalKTcodelength(marg);
//		return d/totcount;
//}
