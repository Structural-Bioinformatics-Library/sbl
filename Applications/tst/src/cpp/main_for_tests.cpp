#include "PFS.h"
#include <list>
#include <iostream>
#include <iterator>
#include <cmath>
#include <fstream>
#include <sstream>
using namespace std;




int main(int argc, char *argv[])
{

  if(argc<2){
    cerr<<"no file specified"<<endl;
    exit(1);
  }


  /*
  SwitchCore c(2,2);
  std::vector<double> p;
  p.push_back(0.6);
  p.push_back(0.1);
  p.push_back(0.1);
  p.push_back(0.1);
  p.push_back(0.1);

  c.print();
  c.update(p.begin(),p.end());
  c.print();
  
  c.update(p.begin(),p.end());
  c.print();
  */

  typedef char Sym_type;
  typedef std::vector<Sym_type> Ctxt;
#define ALPHABET_CARD 128

  //2 for binary alphabet
  typedef Ctxt_KT< ALPHABET_CARD , Sym_type, Ctxt, UnsignedAlphabetValidity<Sym_type> , KOrderContextFilter<Ctxt>,   VectComp<Ctxt> > Markov_OrderK;

  KOrderContextFilter<Ctxt> markovFilter;

  //  typedef Ctxt_KT< ALPHABET_CARD , Sym_type, Ctxt, UnsignedAlphabetValidity<Sym_type> , KOrderContextFilter<1, Ctxt>,   VectComp<Ctxt> > Markov_Order1;

  //  typedef Ctxt_KT< ALPHABET_CARD , Sym_type, Ctxt, UnsignedAlphabetValidity<Sym_type> , KOrderContextFilter<2, Ctxt>,   VectComp<Ctxt> > Markov_Order2;

  Markov_OrderK e_markv_ord0(0,markovFilter);
  Markov_OrderK e_markv_ord1(1,markovFilter);
  //  Markov_Order2 e_markv_ord2;

  
  vector<PFS<Sym_type, Ctxt>*> experts;
  experts.push_back(&e_markv_ord0);
  experts.push_back(&e_markv_ord1);

  BMA < Sym_type, Ctxt > bma(experts.begin(),experts.end());
  //try copy constructor
  BMA < Sym_type, Ctxt > bma2(bma);
  BMA < Sym_type, Ctxt > bma3(bma);
  bma3=bma2;

  //SwitchSlow < Sym_type, Ctxt > sws(experts.begin(),experts.end());
  SwitchDefault < Sym_type, Ctxt > swd(experts.begin(),experts.end());

  vector<PFS<Sym_type, Ctxt>*> aux;
  aux.push_back(&bma);
  aux.push_back(&swd);
  BMA < Sym_type, Ctxt > bma_plus_swd (aux.begin(),aux.end());


  //let's put all the experts here
  vector<PFS<Sym_type, Ctxt>*> all_experts;
  all_experts.push_back(&e_markv_ord0);
  all_experts.push_back(&e_markv_ord1);
  all_experts.push_back(&bma);
  //all_experts.push_back(&bma2);
  //all_experts.push_back(&bma3);
  all_experts.push_back(&swd);
  all_experts.push_back(&bma_plus_swd);

  //should be initialized to 0
  vector<double>  cum_losses(all_experts.size(),0.0);
  
  //GET DATA FROM FILE

  
  std::ifstream in(argv[1]);
 
  std::stringstream buffer;
  buffer << in.rdbuf();
  
  std::string data(buffer.str());

  unsigned long long int data_size=data.length();

  Sym_type default_ctxt=0;


  for(unsigned long long int j=0;j<data_size;j++){
    Ctxt c;
    if(j==0){
      c.push_back(default_ctxt);
      c.push_back(default_ctxt);
    }else if(j==1){
      c.push_back(data[j-1]);
      c.push_back(default_ctxt);
    }
    else{
      c.push_back(data[j-1]);
      c.push_back(data[j-2]);
    }
    cout<<"j="<<j<<"\t";
    cout<<"Context: "<<c[0]<<c[1]<<" length "<<c.size();
    Sym_type current=data[j];
    cout<<" Current: "<<current<<" to int "<<(int)current<<endl;
    //cout<<" order 0 markov predicts : "<<all_experts[0]->predict(current,c)<<endl;
    WP cum_logprob_expert0 = cum_losses[0] + log(all_experts[0]->predict(current,c));
    //cout<<" cum_losses[0] "<<cum_losses[0]<<endl;
    //cout<<" cum_logprob_expert0 "<<cum_logprob_expert0<<endl;

    for(vector<PFS<Sym_type, Ctxt>*>::size_type i=0;i<all_experts.size();i++){
      WP prob = all_experts[i]->predict_and_process(current,c);
      //cout<<prob<<" ";
      WP loss=log(prob);
      cum_losses[i]+=loss;
      //cout<<cum_losses[i]<<" ";
      cout<<cum_logprob_expert0-cum_losses[i] <<'\t';
    }
    cout<<endl;
  }

  //std::cout<<endl<<"cumulated losses:"<<endl;
  //std::copy(cum_losses.begin(), cum_losses.end(), std::ostream_iterator<double>(std::cout, "\t"));



  std::vector<WP> bmaw, swdw,bma_plus_swdw;

  bma.model_weights(bmaw);
  swd.model_weights(swdw);
  bma_plus_swd.model_weights(bma_plus_swdw);


  std::cout<<endl<<"BMA:"<<endl;
  std::copy(bmaw.begin(), bmaw.end(), std::ostream_iterator<WP>(std::cout, "\t"));
  std::cout<<endl<<"SWD:"<<endl;
  std::copy(swdw.begin(), swdw.end(), std::ostream_iterator<WP>(std::cout, "\t"));
  std::cout<<endl<<"BMA:BMA+SWD:"<<endl;
  std::copy(bma_plus_swdw.begin(), bma_plus_swdw.end(), std::ostream_iterator<WP>(std::cout, "\t"));
  cout<<endl;
  
  return 0;
}
