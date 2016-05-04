#ifndef __STATS
#define __STATS

#include <iostream>
#include <fstream>
//#include <bitset>
#include "misc.h"
#include "sizebounds.h"
#include "statmodel.h"
#include "cxtbitstring.h"
//#include "bindata.h"
//#include "imghdr.h"
#include "TreeAlphabet.h"

using namespace std;

#define STAT_VERBOSE 1
#define STAT_NONVERBOSE 0

enum FileType { _BMP, RAW, BIN};//INV for invalid
enum cxtType { _1D, _2D, _PAR2D};


//this class represents the collected statistics
//it allows different representations of the statistics (MODEL)

template<class MODEL> class stats {
  int bigK;		// max context order
  int k;			// context order after prunning
  MODEL * cxm;         // the context model
  double threshold;     // a parameter for the context model
  int    causal;   // whether contexts will be causal or noncausal
public:

  unsigned long nkeys;


  // Ctors	
  //stats(unsigned long hashSize=0) {cxm=0;bigK=MAX_CXT; k=MAX_CXT;}//cxm.init(alphabet::getCard(),bigK,hashSize);}
  stats() {cxm=0;bigK=MAX_CXT; k=MAX_CXT;}//cxm.init(alphabet::getCard(),bigK,hashSize);}

  ~stats(){if(cxm) delete cxm;}

  //	stats(int bK, int kk, unsigned long hashSize=0):bigK(bK),k(kk) { cxm.init(alphabet::getCard(),bigK,hashSize); }
	

  //void init(int bK, int kk,unsigned long hashSize=0) { k = kk; bigK = bK; cxm.init(alphabet::getCard(), bigK, hashSize); }

  void incr(cxtstring& cix, int a) { cxm->incr(cix,a); }
	
  void print(int verb=STAT_NONVERBOSE) { cxm->print(verb); }
	
  //void compute_marginal(cxtstring &bs, MODEL& mcxm);

  MODEL& model() { return (*cxm); }

	
  // xsm changed shadowing nkeys for lnkeys 
  void init(unsigned long lnkeys){ cxm=new MODEL;cxm->init(alphabet::getCard(),bigK,lnkeys); }
	
  //template <class INDEX>
  //int collectstats(symdata<INDEX>& data,int skipPeriod=0);
	
  //void initReadAndCollect(char* filename, FileType ft, cxtType ct, void * data2, int mainRow=-1,int skipPeriod=0);
};


// template <class MODEL>
// template <class INDEX>
// int stats<MODEL>::collectstats( symdata<INDEX> & data,int skipPeriod){//data can be an instance of a derived class of symdata
// 
// 	symdata<INDEX> dataAux;
// 	dataAux.init(data.getcurrentindex(),data.getcurrentindex(),MAX_CXT);//padding is not relevant for this, it doesn't matter
// 	dataAux.clear();
// 	//dataAux.marginreflect();
// 	dataAux.marginreset();
// 
// 	data.marginreset();//not necessary, we take contexts from dataAux
// 
// 	set<cxtstring,ltstr> auxSet;//avoids duplicates
// 	cout << "counting distinct keys ..." << endl;
// 	data.reset(); 
// 	for ( int i=0; ; i++ ) {
// 		auxSet.insert(data.getbigcontext(k));
// 		if ( data.nextsymb() == EOF ) break;
// 	}
// 	
// 	nkeys=auxSet.size();
// 	
// 	cout<<"Number of distinct keys : "<<nkeys<<endl;
// 	cxm->init(alphabet::getCard(), bigK, nkeys );//let's create a hash table of this exact size
// 
// 	bool par2d=false;
// 	int skipSize=0;
// 	if(skipPeriod){
// 		cxt<INDEX> * cxt_ptr=data.get_cxt_pattern_ptr();
// 		skipSize=cxt_ptr->getmaxdisth();
// 		cout<<"ASSUMING PARALLEL SEQUENCES"<<endl;
// 		par2d=true;
// /*		if((skipPeriod<0)||(skipSize>=skipPeriod)){
// 			cerr<<"bad skip period"<<endl;		
// 			exit(10);
// 		}*/
// 	}
// 
//   	//the third parameter specifies the size of the hash_table
// 	//cerr<<"Main hash table creation, requested size: "<<data.getcurrentindex().getboundi()*data.getcurrentindex().getboundj()<<endl;
// 	//cxm.init(bigK,k, data.getcurrentindex().getboundi()*data.getcurrentindex().getboundj());
// 	cout << "building stats ..." << endl;
// 
// 	data.reset();
// 	dataAux.reset();
// 
// 
// 	//ONLY SKIP INITIAL SAMPLES WHOSE CONTEXT FALL IN THE MARGIN
// 	//unsigned long periodCount=skipPeriod;
// 	unsigned sizeCount=skipSize;
// 	for ( int i=0; ; i++ ) {
// 		cxtstring cix;
// 		if(par2d)
// 			cix = data.getbigcontext(k);
// 		else
// 			cix = dataAux.getbigcontext(k);
// 
// 		//DEBUG
// //#define _PRINTDATA
// #ifdef _PRINTDATA
// 			cout<<"Get big context: "<<cix.to_string()<<endl;
// 			data.get_cxt_pattern_ptr()->print_pattern2(cix);
// #endif
// 		int   a   = (int)data.getcurrent();
// 		if(sizeCount){
// 			sizeCount--;//skip data Collection
// #ifdef _PRINTDATA
// 			cerr<<"Skipping"<<endl;
// #endif
// 		}else
// 			incr(cix, a);
// 
// /*		periodCount--;
// 		if(periodCount==0){
// 			sizeCount=skipSize;
// 			periodCount=skipPeriod;
// 		}
// */			
// 		dataAux.set(dataAux.getcurrentindex(),a);
// 		//dataAux.marginreflect();
// 		dataAux.pixelreflect(dataAux.getcurrentindex());
// 		dataAux.nextsymb();
// 
// 
// 		if ( data.nextsymb() == EOF ) break;
// 	}
// #ifdef _PRINTDATA
// 			print(STAT_NONVERBOSE);
// #endif
// 			return 0;
// }
// 
// template <class MODEL> 
// void stats<MODEL>::compute_marginal(cxtstring &bs, MODEL& mcxm) 
// {
// 	cxm->marginal(bs, mcxm);
// }
// 
// //BIN: each symbol takes a byte and at the beginning there are
// //2 unsigned long that give the number of cols and rows
// //RAW: if binary alphabet: 8 symbols per byte otherwise 1 symbol per byte
// //only 1D
// //BMP: binary, 1D not allowed
// //if ct=_PAR2D data must be read bottom2top
// 
// template <class MODEL> 
// void stats<MODEL>::initReadAndCollect(char* filename, FileType ft, cxtType ct, void * data2, int mainRow,int skipPeriod){
// /*	if((alph<2)||(alph>256)){
// 		cerr<<"Wrong cardinality"<<endl;
// 		exit(10);
// 	}
// */
// 
// 	int bottom2top=0;
// 	TreeAlphabet::init();
// 	//alphabet::setCard(alph);//it's static, not necessary to initialize
// 	//alphabet::init();
// 
// 	int rows,cols,prows,pcols;
// 
// 	// open input file
// 	__NMODETYPE nmode = (ios::in)|(ios::binary);
// 	ifstream ifs(filename, nmode);
// 	if ( !ifs ) {
// 		cerr << "Error opening file " << filename << endl;
// 		exit(10);
// 	}
// 
// 	if(ft==_BMP){
// 		if(ct==_1D){
// 			cerr<<"BMP can't be used with 1D"<<endl;
// 			exit(10);
// 		}
// 		if(ALPHABET_CARD!=2){
// 			cerr<<"BMP requires alphabet cardinality=2"<<endl;
// 			exit(10);
// 		}
// 
// 		bottom2top=1;
// 
// 		bmphdr bhdr;
// 
// 		bhdr.readmagic(ifs);
// 		if ( bhdr.magic_is("BM") ) {
// 			bhdr.settype(TYPE_BMP);
// 		}else
// 			exit(10);
// 
// 		if ( bhdr.unreadmagic(ifs) != 0) {
// 			cerr << "problems unreading magic" << endl;
// 		}
// 
// 		if ( bhdr.read(ifs) != 0 ) {
// 			cerr << "Failed reading input header" << endl;
// 			exit(10);
// 		}
// 		bhdr.print(cout);
// 
// 		cout << bhdr.getmagic() << " size = "
// 			<< bhdr.getcols() << " cols, "
// 			<< bhdr.getrows() << " rows" << endl;
// 		cols=bhdr.getcols();
// 		rows=bhdr.getrows(); 
// 		pcols=bhdr.getpcols();
// 		prows=bhdr.getprows();
// 	}else if(ft==RAW){
// 		if(ct!=_1D){
// 			cerr<<"RAW requires 1D"<<endl;
// 			exit(10);
// 		}
// 		bmphdr hdr;
// 		hdr.findsize(ifs,ALPHABET_CARD!=2);
// 		cols=hdr.getcols();
// 		rows=hdr.getrows(); 
// 		//pcols=hdr.getpcols();//useless
// 		//prows=hdr.getprows();//useless
// 	}else{//ft==BIN
// 		unsigned long ucols,urows;
// 		ifs.read((char*)&ucols,sizeof(unsigned long));
// 		ifs.read((char*)&urows,sizeof(unsigned long));
// 
// 		cols=ucols;
// 		rows=urows;
// 		cout<<cols<<' '<<rows<<endl;
// 	}
// 	
// 	if(ct==_PAR2D){
// 		if((mainRow<0)||(mainRow>=rows)){
// 			cerr<<"Wrong main row"<<endl;
// 			exit(10);
// 		}
// 
// 		fbindex2D::mainrow=mainRow;
// 		fbindex2D::numberofseqs=rows;
// 		bottom2top=1;
// 	}
// 
// 	//int hashsize=rows*cols;
// 
// 	cxm=new MODEL;
// 	//cxm->init(alphabet::getCard(), bigK, hashsize);
// 
// 
// 	if((ft==_BMP)&&(ct==_2D)){
// 		bindex2D dims(0, 0, rows, cols);
// 		bindex2D pdims(0, 0, prows, pcols);
// 		bindata<bindex2D>* & data=(bindata<bindex2D>* &) data2;
// 		data->init(dims,pdims,MAX_CXT);
// 		data->read(ifs,bottom2top);
// #ifdef _PRINTDATA
// 			data->print();
// #endif
// 		// initialize image
// 		//data->reset();  // resets current symbol to first symbol on upper left corner
// 		//data->marginreflect(); // fill margins with reflection of edge rows/cols
// 		//data->marginreset();
// 		collectstats(*data);
// 
// 	}else if((ft==_BMP)&&(ct==_PAR2D)){
// 		fbindex2D dims(0, 0, rows, cols);
// 		fbindex2D pdims(0, 0, prows, pcols);
// 		data2=new bindata<fbindex2D>;
// 		bindata<fbindex2D>* & data=(bindata<fbindex2D>* &) data2;
// 		data->init(dims,pdims,MAX_CXT);
// 		data->read(ifs,bottom2top);
// #ifdef _PRINTDATA
// 			data->print();
// #endif
// 		// initialize image
// 		//data->reset();  // resets current symbol to first symbol on upper left corner
// 		//data->marginreflect(); // fill margins with reflection of edge rows/cols
// 		//data->marginreset();
// 		collectstats(*data,skipPeriod);
// 
// 	}else if((ft==RAW)&&(ALPHABET_CARD==2)){
// 		bindex1D dims(0, rows*cols);
// 		//bindex1D pdims(0, hdr->getprows()*hdr->getpcols());
// 		
// 		bindata<bindex1D>* & data=(bindata<bindex1D>* &) data2;
// 		data->init(dims,dims,MAX_CXT);
// 		data->read(ifs,bottom2top);
// #ifdef _PRINTDATA
// 			data->print();
// #endif
// 		// initialize image
// 		//data->reset();  // resets current symbol to first symbol on upper left corner
// 		//data->marginreflect(); // fill margins with reflection of edge rows/cols
// 		//data->marginreset();
// 		collectstats(*data,skipPeriod);
// 
// 	}else 
// 	if((ft==RAW)&&(ALPHABET_CARD!=2)){
// 		bindex1D dims(0, rows*cols);
// 		//bindex1D pdims(0, hdr->getprows()*hdr->getpcols());
// 		
// 		symdata<bindex1D>* & data=(symdata<bindex1D>* &) data2;
// 		data->init(dims,dims,MAX_CXT);
// 		data->read(ifs,bottom2top);
// #ifdef _PRINTDATA
// 			data->print();
// #endif
// 		// initialize image
// 		//data->reset();  // resets current symbol to first symbol on upper left corner
// 		//data->marginreflect(); // fill margins with reflection of edge rows/cols
// 		//data->marginreset();
// 		collectstats(*data,skipPeriod);
// 
// 	}else if((ft==BIN)&&(ct==_1D)){
// 		bindex1D dims(0, rows*cols);
// 		//bindex1D pdims(0, hdr->getprows()*hdr->getpcols());
// 		
// 		symdata<bindex1D>* & data=(symdata<bindex1D>* &) data2;
// 		data->init(dims,dims,MAX_CXT);
// 		data->read(ifs,bottom2top);
// #ifdef _PRINTDATA
// 			data->print();
// #endif
// 		// initialize image
// 		//data->reset();  // resets current symbol to first symbol on upper left corner
// 		//data->marginreflect(); // fill margins with reflection of edge rows/cols
// 		//data->marginreset();
// 		collectstats(*data,skipPeriod);
// 
// 	}else if((ft==BIN)&&(ct==_2D)){
// 		bindex2D dims(0,0, rows,cols);
// 		
// 		symdata<bindex2D>* & data=(symdata<bindex2D>* &) data2;
// 		data->init(dims,dims,MAX_CXT);
// 		data->read(ifs,bottom2top);
// #ifdef _PRINTDATA
// 			data->print();
// #endif
// 		// initialize image
// 		//data->reset();  // resets current symbol to first symbol on upper left corner
// 		//data->marginreflect(); // fill margins with reflection of edge rows/cols
// 		//data->marginreset();
// 		collectstats(*data);
// 
// 	}else if((ft==BIN)&&(ct==_PAR2D)){
// 		fbindex2D dims(0,0, rows,cols);
// 		data2=new symdata<fbindex2D>;
// 		symdata<fbindex2D>* & data=(symdata<fbindex2D>* &) data2;
// 		data->init(dims,dims,MAX_CXT);
// 		data->read(ifs,bottom2top);
// #ifdef _PRINTDATA
// 			data->print();
// #endif
// 		// initialize image
// 		//data->reset();  // resets current symbol to first symbol on upper left corner
// 		//data->marginreflect(); // fill margins with reflection of edge rows/cols
// 		//data->marginreset();
// 		collectstats(*data,skipPeriod);
// 
// 	}
// 	print(STAT_NONVERBOSE);
// 
// }

#endif
