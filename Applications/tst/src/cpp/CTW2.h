#ifndef _CTW2_H_
#define _CTW2_H_

//#include "mpreal.h"

/*
double   log2(mpfr::mpreal prob){
  return log2(prob).toDouble();
}
double   log2(double prob){
  return log2(prob);
}
*/

#include "Results.h"

#include "Complete_weighted_graph.h"

#include <sstream>
#include <fstream>

#include "xml_serialization.h"

#include <boost/circular_buffer.hpp>
#include <boost/tuple/tuple.hpp>


template <class RPTree, class WP>
class TreeWeight {
public:
    RPTree tree;
    WP posterior_weight[2]; //indexed by constants CTW, CTS
};

template <class RPTree>
class T_CTW2 {

    typedef typename RPTree::Point_cloud       Point_Cloud;
    typedef typename Point_cloud::Point_d       Point_d;
    typedef typename Point_cloud::Sym_Type       Sym_Type;
    typedef typename Point_cloud::size_type size_type;
    typedef typename RPTree::WP       WP;
    typedef typename RPTree::FT       FT;
public:
    typedef TreeWeight<RPTree,WP>  TreeWeight_type;
    typedef vector<TreeWeight_type > MixtureType;

private:
    typedef typename MixtureType::iterator model_iterator;

    MixtureType  mixture_model;

public:
    typedef multiset<double> ordered_list;


    //alpha level used to combine p-values (Benjamini-Yekutyeli)(see Cuesta-Alberto paper)
    unsigned combine_pvalues(double alpha, ordered_list & projections_pvalues) {

        typedef typename ordered_list::size_type size_type;
        size_type k = projections_pvalues.size();

        //cout<<"k:"<<k<<endl;
        double H_k=0;
        //sum backwards to avoid catastrophic cancellation
        for(size_type j=k; j>=1; j--)
            H_k+=1.0/(double)j;

        unsigned hypothesis=0;

        typename ordered_list::iterator it=projections_pvalues.begin();
        for(size_type i=1; i<=k; i++,it++) {
            //cout<<" p: "<<*it<<flush;
            if(*it<=((double)i*alpha)/((double)k*H_k)) {
                hypothesis=1;
                break; //one is enough
            }
        }

        //cout<<endl;
        return hypothesis;

    }



    WP mean(std::vector<WP> & v) {

        typedef typename std::vector<WP>::size_type size_type;
        size_type n = v.size();

        if(n>0) {
            WP acc=v[0];
            for(size_type i=1; i<n; i++)
                acc+=v[i];
            return acc/n;
        }
        else return 0;

    }


    
    void buildTrees(RP_MDL_result & res,Point_Cloud & pcz, int iter_max, double delta, int split_size_threshold) {
        //if a non empty pcz is given for rptree construction, then use it
        //otherwise copy pc to maintain the original order
        //since each rptree orders it in a different way

        mixture_model.resize(0);//delete everything first.
        mixture_model.resize(iter_max);


        //build the trees
        //they all share the same pc: slices are valid only just after creation
        //this is why we compute the non-seq prob here (for the sanity check only)
        for(int i=0; i<iter_max; i++) {

            // build the tree, kpotufe's style
            if(delta>0.0)
                mixture_model[i].tree.adaptiveRPtree(pcz,delta);
            else {
                mixture_model[i].tree.bsize=split_size_threshold;
                mixture_model[i].tree.recursive_split(pcz);
            }

            cout<<"R";
            cout.flush();

            //SANITY CHECK
            //WP nonseq_prob_CTW = mixture_model[i].tree.CTW_prob(removeGlobal, knownroot);
            //CTW_probs.push_back(nonseq_prob_CTW);
            //END SANITY CHECK

        }
        cout<<endl;
        
        res.delta = delta;
        res.split_size_threshold = split_size_threshold;

    }

    
    void reinitSEQCT(bool switching, int alphabet_size, bool removeGlobal, bool knownroot, typename Point_Cloud::P0Dist_T & p0Dist, int regT){
      int iter_max = mixture_model.size();
      for(int i=0; i<iter_max; i++) {
          mixture_model[i].tree.initialize_SEQCT(switching,alphabet_size, removeGlobal, knownroot, p0Dist, (regression_type) regT);
          mixture_model[i].posterior_weight[switching]=WP(1)/WP(iter_max);
      }

    }
    
    //switch and reset when detection occurs
    void driftSwitchTest(Point_Cloud & pc, std::ofstream & ofs,size_type delta, typename Point_Cloud::P0Dist_T & p0Dist, double alpha){
      
      int regT = HISTO;
      bool switching = true;
      int alphabet_size = 2;
      bool removeGlobal = false;
      bool knownroot = true;
      
      
      int iter_max = mixture_model.size();

      vector<size_type> total_counters(2,0);
      
      //initialize trees and posterior for each tree
      reinitSEQCT(switching,alphabet_size,removeGlobal,knownroot,p0Dist, regT);
      
      
      WP seq_prob_CT_2 = 1;
      WP seq_prob_P0 = 1;

      //double cum_gain=0;

      
      Point_cloud::size_type stopping_time;
      Point_cloud::iterator last_break=pc.get_begin();
      
      //ofs<<"b1"<<"\t"<<"b2"<<"\t"<<"log_pvalue"<<std::endl;
      
      ofs<<alpha<<std::endl;
      
      for(typename Point_cloud::iterator it= pc.get_begin(); it!=pc.get_end(); it++) {

          Point_d & ctxt = it->template get<0>();
          Sym_Type & sym = it->template get<3>();

        
          WP sym_prob_trees_mixture=0;
          //MIX USING POSTERIOR
          for(int i=0; i<iter_max; i++) {
              WP sym_prob=mixture_model[i].tree.CT_prob_symbol(switching,true, ctxt,sym);
              sym_prob_trees_mixture+=sym_prob*mixture_model[i].posterior_weight[switching];

          }

          WP P0prob_sym=p0Dist[it->template get<3>()];

          seq_prob_P0 *= P0prob_sym;

          //double gain=log2(sym_prob_trees_mixture)-log2(P0prob_sym);
          //cum_gain+=gain;

          //it->template get<6>().push_back(gain);

//           ofs2<<it->template get<0>()<< " " << it->template get<3>()<<" "
//                   <<P0prob_sym<<" "
//                   <<sym_prob_trees_mixture<<endl;
// 
//           ofs<<it->template get<0>()<< " " << it->template get<3>()<<" "
//                   <<gain<<endl;
          

          seq_prob_CT_2*=sym_prob_trees_mixture;

          //refTotal/total_prob<=alpha
          double log_pvalue=(seq_prob_P0/seq_prob_CT_2).getLog2();
          
          total_counters[sym]++;

          // - outputs p-value and [a,b] 
          size_type b1= total_counters[0];
          size_type b2= delta+total_counters[1];
          
      
          int change= log_pvalue <= log2(alpha);
          
          ofs<<b1<<"\t"<<b2<<"\t"<<log_pvalue<<"\t"<<change<< std::endl;
          std::cout<<b1<<"\t"<<b2<<"\t"<<log_pvalue<<"\t"<<change<< std::endl;

          
          if( change) {
              stopping_time=it-last_break;
              std::cout<<"breaking at "<<stopping_time<<std::endl;
              
              //reinitialize everything
              last_break=it;
              seq_prob_CT_2 = 1;
              seq_prob_P0 = 1;
              //cum_gain=0;
              
              //initialize trees and posterior for each tree
              reinitSEQCT(switching,alphabet_size,removeGlobal,knownroot,p0Dist, regT);

              //consume b2-b1 symbols 0 and the corresponding symbols 1
              size_type to_consume=b2-b1;
              while((to_consume>0) && ((it+1)!=pc.get_end())){
                Sym_Type & sym2 = (++it)->template get<3>();
                if(sym2==0)
                  --to_consume;
                total_counters[sym2]++;
              }
              
          }else{

            if(log_pvalue>0){
              //reset cumulated probs
              seq_prob_CT_2 = 1;
              seq_prob_P0 = 1;
            }
            
            //UPDATE POSTERIOR WEIGHT
            WP acc=0;
            for(int i=0; i<iter_max; i++) {
                mixture_model[i].posterior_weight[switching]=
                    mixture_model[i].tree.get_root()->prob[switching] / WP(iter_max);
                acc+=mixture_model[i].posterior_weight[switching];
            }
            for(int i=0; i<iter_max; i++)
                mixture_model[i].posterior_weight[switching]/=acc;

          }
      }
    }
      

      
       

        

        
      
      
      
    
    

    

    //dr_counters in trees are assumed to be 0
    size_type driftTest(Point_Cloud & pc, std::ofstream & ofs, size_type window_size,size_type buffer_size,
                        typename Point_Cloud::P0Dist_T & p0Dist, double alpha, size_type shift){
      unsigned pc_window = 2*window_size;
      CGAL_precondition(pc.get_size()>=pc_window);
      
      int iter_max = mixture_model.size();
      
      vector<size_type> counters_before_window(2,0);
      vector<size_type> total_counters(2,0);

      //size_type b;
  
      bool  forget=false;      
      
      for(int i=0; i<iter_max; i++) {
        mixture_model[i].tree.setP0Dist(p0Dist);
      }
      
      WP p0Prob(1.);
                       
      
      
      typename Point_cloud::iterator it;
      //size_type to_consume=0;
      size_type a1,b1,b2;
      size_type a2=0; //this value shouldn't be used
//       size_type b1 = shiftForIntervals[0]; //intialization not really needed, just in case pc is empty but it shouldn't be
//       size_type b2 = shiftForIntervals[1];//intialization not really needed, just in case pc is empty but it shouldn't be
      for(it= pc.get_begin(); it!=pc.get_end(); it++) { 
        //update counters in tree
        Point_d & ctxt = it->template get<0>();
        Sym_Type & sym = it->template get<3>();

        p0Prob*=p0Dist[sym];

        
        for(int i=0; i<iter_max; i++) {
             mixture_model[i].tree.update_dr_counts(ctxt , sym, 1);
         }
        
       
        //SANITY Check do sequential computation to compare??
        
        total_counters[sym]++;

        if(!forget)
          if(total_counters[0]+total_counters[1]>pc_window)
            forget=true;
      
          
        if(forget){//we have a full window + at least 1 symbol , thus we have to forget the one getting out the window
          
          //forget sample getting out the window by updating counters and by updating counters_before_window[label]
         
         Point_d & ctxt = (it-pc_window)->template get<0>();
         Sym_Type & sym = (it-pc_window)->template get<3>();
          
         for(int i=0; i<iter_max; i++) {
             mixture_model[i].tree.update_dr_counts(ctxt , sym, -1);
         }

         p0Prob/=p0Dist[sym];

         
         counters_before_window[sym]++;
       
       
        }

        WP ctwProb(0);
        //then use gamma computation on tree calling  counterBasedCTW()
        for(int i=0; i<iter_max; i++) {
          ctwProb+= mixture_model[i].tree.dr_counterBasedCTW() / WP(iter_max);
        }
        
        // - outputs p-value and [a,b] 
        a1= 1 + counters_before_window[0] + shift; //+ shiftForIntervals[0];
        a2= 1 + window_size+buffer_size + counters_before_window[1] + shift;//+ shiftForIntervals[1];
        b1= total_counters[0] + shift;//+ shiftForIntervals[0];
        b2= total_counters[1] + window_size+buffer_size + shift;//+ shiftForIntervals[1];
        
        double log_pvalue = (p0Prob/ctwProb).getLog2();
        
        ofs<<a1<<"\t"<<b1<<"\t"<<a2<<"\t"<<b2<<"\t"<<log_pvalue<<std::endl;
        std::cout<<a1<<"\t"<<b1<<"\t"<<a2<<"\t"<<b2<<"\t"<<log_pvalue<<std::endl;

        if(log_pvalue <= log2(alpha)){
          //to_consume=a2-b1-1; 
          //it++; //since we are going to break, we need to increment it before
          //std::cout<<"Next symbol to process in the mixed sequence"<<it - pc.get_begin() << std::endl;
          //size_type shift = a2-1;
          //std::cout<<"Shift in the original sequence: " << shift << std::endl;
          break;
        }
        
      }
      
//       shiftForIntervals[0] = b1;//this is because the next windows will start from this positions + the shift obtained by the consumption
//       shiftForIntervals[1] = b2;
//      return make_pair(it,to_consume);
        return a2-1;
    }
    
    
    

        
//     //WRONG AND INCOMPLETE IMPLEMENTATION
//     //CANT do all this stuff sequentially
//     //alternative would be Adaptive Context Tree Weighting paper Neill et al.
//     void driftTest(Point_Cloud & pc, std::string  ofilename1, size_type window) {
//         CGAL_precondition(mixture_model.size()>0);
//         std::ofstream ofs(ofilename1.c_str());
// 
//         unsigned int alphabet_size= pc.get_number_of_pops();
// 
//         vector<WP> P0Dist = pc.get_P0Dist();
//         int iter_max = mixture_model.size();
// 
//         bool switching=false;
//         bool removeGlobal=false;
//         bool knownroot=true;
//         int regT = HISTO;
// 
//         //initialize trees and posterior for each tree
//         for(int i=0; i<iter_max; i++) {
//             mixture_model[i].tree.initialize_SEQCT(switching,alphabet_size, removeGlobal, knownroot, P0Dist, (regression_type) regT);
//             mixture_model[i].posterior_weight[switching]=WP(1)/WP(iter_max);
//         }
// 
//         WP seq_prob_CT_2 = 1;
//         WP seq_prob_P0 = 1;
// 
//         double pvalue;
//        
//        //point, label, multiplicative contribution to p-value
//        typedef boost::tuple<Point_d,Sym_Type,WP> buff_tuple; 
//        boost::circular_buffer<buff_tuple> cb(window);
//         
//         for(typename Point_cloud::iterator it= pc.get_begin(); it!=pc.get_end(); it++) {
// 
//           
//           if(cb.full()){
//             buff_tuple& oldest=cb.back();
// 
//             //remove its contribution from pvalue
//             pvalue/=oldest.get<2>();
//             
//             //forget oldest in trees
//             for(int i=0; i<iter_max; i++) {
//               mixture_model[i].tree.forget(oldest.get<0>(),oldest.get<1>());
//             }
//           }
//           
// 
//             WP sym_prob_trees_mixture=0;
//             //MIX USING POSTERIOR
//             for(int i=0; i<iter_max; i++) {
//                 WP sym_prob=mixture_model[i].tree.CT_prob_symbol(switching,true, it->template get<0>(),it->template get<3>());
//                 sym_prob_trees_mixture+=sym_prob*mixture_model[i].posterior_weight[switching];
// 
//             }
// 
//             WP P0prob_sym=P0Dist[it->template get<3>()];
// 
//             seq_prob_P0 *= P0prob_sym;
// 
//             seq_prob_CT_2*=sym_prob_trees_mixture;
// 
//             pvalue=(seq_prob_P0/seq_prob_CT_2).getWeightProb();
// 
//             //UPDATE POSTERIOR WEIGHT
//             WP acc=0;
//             for(int i=0; i<iter_max; i++) {
//                 mixture_model[i].posterior_weight[switching]=
//                     mixture_model[i].tree.get_root()->prob[switching] / WP(iter_max);
//                 acc+=mixture_model[i].posterior_weight[switching];
//             }
//             for(int i=0; i<iter_max; i++)
//                 mixture_model[i].posterior_weight[switching]/=acc;
// 
//         }
// 
// 
// 
// 
// 
// 
//     }

    
    ///nperm= number of extra permutations (total=nperm+1)
    ///switching=CTS=1 for switching, otherwise weighting
    //buildRPtrees : specifies whether rp trees should be built or reused from previous run
    //if pcz is non empty it is used for rptree building, otherwise a copy of pc is assigned to pcz and used for that
    void seqCT_2(int switching, Point_Cloud & pc, bool removeGlobal , bool knownroot , int nperm, int seed_for_permutations, double alpha, RP_MDL_result & res,std::string ofilename1, std::string ofilename2="" ) {

        CGAL_precondition(mixture_model.size()>0);
      
        cout<<"switching="<<switching<<endl;


        cout.precision(5);
        cout  <<fixed;

        //SANITY CHECK, can be removed later:probability for each complete iteration
        /*
        vector<WP> CTW_probs;
        CTW_probs.reserve(iter_max);
        */
        //END SANITY CHECK

        unsigned int alphabet_size= pc.get_number_of_pops();

//     vector<WP> P0Dist(alphabet_size);
//     for(unsigned s=0;s<alphabet_size;s++)
//       P0Dist[s]= WP(pcSEQ.getCounts()[s])/WP(pcSEQ.get_size());

        //NOW WE CONSIDER THE DISTRIBUTION THAT GENERATED THE RANDOM SEQUENCE
        vector<WP> P0Dist = pc.get_P0Dist();

        std::ofstream ofs(ofilename1.c_str());
        std::ofstream ofs2(ofilename2.c_str());

        int iter_max = mixture_model.size();

        boost::random::mt19937 gen(seed_for_permutations);

        for(int p=0; p<=nperm; p++) {

            if(nperm>=1) //only shuffle it if many permutations are required, otherwise keep the given order
                pc.full_shuffle(gen);


//            for(int regT = HISTO; regT <= KNN; regT++ ) {
            int regT = HISTO;

            //initialize trees and posterior for each tree
            for(int i=0; i<iter_max; i++) {
                mixture_model[i].tree.initialize_SEQCT(switching,alphabet_size, removeGlobal, knownroot, P0Dist, (regression_type) regT);
                mixture_model[i].posterior_weight[switching]=WP(1)/WP(iter_max);
            }

            WP seq_prob_CT_2 = 1;
            WP seq_prob_P0 = 1;

            double cum_gain=0;

            double pvalue=999;
            Point_cloud::size_type stopping_time=pc.get_end()-pc.get_begin()+1;

            for(typename Point_cloud::iterator it= pc.get_begin(); it!=pc.get_end(); it++) {

                WP sym_prob_trees_mixture=0;
                //MIX USING POSTERIOR
                for(int i=0; i<iter_max; i++) {
                    WP sym_prob=mixture_model[i].tree.CT_prob_symbol(switching,true, it->template get<0>(),it->template get<3>());
                    sym_prob_trees_mixture+=sym_prob*mixture_model[i].posterior_weight[switching];

                }

                WP P0prob_sym=P0Dist[it->template get<3>()];

                seq_prob_P0 *= P0prob_sym;

                double gain=log2(sym_prob_trees_mixture)-log2(P0prob_sym);
                cum_gain+=gain;

                //it->template get<6>().push_back(gain);

                if(nperm==0) {
                    ofs2<<it->template get<0>()<< " " << it->template get<3>()<<" "
                            <<P0prob_sym<<" "
                            <<sym_prob_trees_mixture<<endl;

                    ofs<<it->template get<0>()<< " " << it->template get<3>()<<" "
                            <<gain<<endl;
                }


                seq_prob_CT_2*=sym_prob_trees_mixture;

                //refTotal/total_prob<=alpha
                pvalue=(seq_prob_P0/seq_prob_CT_2).getWeightProb();
                if( pvalue <= alpha) {
                    stopping_time=it-pc.get_begin();
                    std::cout<<"breaking at "<<stopping_time<<std::endl;
                    break;
                }


                //UPDATE POSTERIOR WEIGHT
                WP acc=0;
                for(int i=0; i<iter_max; i++) {
                    mixture_model[i].posterior_weight[switching]=
                        mixture_model[i].tree.get_root()->prob[switching] / WP(iter_max);
                    acc+=mixture_model[i].posterior_weight[switching];
                }
                for(int i=0; i<iter_max; i++)
                    mixture_model[i].posterior_weight[switching]/=acc;

            }


            if(switching) {
                res.cts2_os_pvalue_bound = pvalue;
                res.cts2_stopping_time = stopping_time;
                res.cts2_seqgain = cum_gain;
            } else {
                res.ctw2_os_pvalue_bound = pvalue;
                res.ctw2_stopping_time = stopping_time;
                res.ctw2_seqgain = cum_gain;
            }
            res.max_iter=iter_max;
            res.knownroot = knownroot;
            res.removeGlobal = removeGlobal;
            res.alpha = alpha;

            if(nperm==0) {
                cout<<"seq CT2: "<<-log2(seq_prob_CT_2)<<endl;
                cout<<"cum_gain: "<<cum_gain<<endl;
            } else {
                cout<<"*";
                cout.flush();
            }
//            }  // ends for(int regT = HISTO; regT <= KNN; regT++ ) {
        }

        cout<<endl;


        //DO THIS FOR EACH SYMBOL SHOWING ALL GAINS
//         for(typename Point_cloud::iterator it= pc.get_begin(); it!=pc.get_end(); it++) {
//             ofs<<it->template get<0>()<< " " << it->template get<3>()<<" ";
//             for(int p=0; p<=nperm; p++) {
//                 ofs<<it->template get<6>()[p]<<" ";
//             }
//             ofs<<endl;
//         }

        //SANITY CHECK
        /*
            WP sanity_CTW2_prob=0;

            cout<<"***** individual trees *****"<<endl;
            for(int i=0;i<iter_max;i++){
              cout<<"root->prob_CTW: "<<-log2(mixture_model[i].tree.get_root()->prob_CTW)<<endl;
              cout<<"non-seq CL: "<<-log2(CTW_probs[i])<<endl;
              sanity_CTW2_prob+=CTW_probs[i]/WP(iter_max);

            }
            cout<<"****************************"<<endl;

            cout<<"nonseq CTW2: "<<-log2(sanity_CTW2_prob)<<endl;

            double uncond_cost=MLCodelength<typename Point_Cloud::CountVec,double>(pc.getCounts());

            cout<<"non-seq gain: "<<log2(sanity_CTW2_prob)+uncond_cost<<endl;
        */
        //END SANITY CHECK


    }



    void train_and_prune(RP_MDL_GTest_result & res,Point_Cloud & pc, int split_size_threshold,
                         int iter_max, double delta, std::string persistencefname,
                         std::string pvalueFname) {


        bool makeGraph=!persistencefname.empty();

        bool apost_weights= false;
        Complete_weighted_graph<typename Point_Cloud::NodeIdType,WP> *cwg;
        if(makeGraph) {
            cout<<"Initializing Complete graph's structure"<<endl;
            cout<<"USING UNIFORM TREE WEIGHTS FOR PERSISTENCE"<<endl;
            cwg= new Complete_weighted_graph<typename Point_Cloud::NodeIdType,WP> (pc.get_size(),iter_max,apost_weights);
        }
        double uncond_cost=uncondCodelength<typename Point_Cloud::CountVec,double, WP>(pc.getCounts(),pc.get_P0Dist());

        cout<<"delta(if >0 :kpotufe's tree): "<<delta<<endl;
        cout<<"if >0 :standard kpotufe"<<endl;

        std::ofstream pval_ofs(pvalueFname.c_str());

        //here we record the total gain contribution of each point, then it will be normalized
        for(typename Point_cloud::iterator it= pc.get_begin(); it!=pc.get_end(); it++)
            it->template get<6>().resize(1,0.);

        ordered_list pvalues;

        for(int i=0; i<iter_max; i++) {
            RPTree tree;


            // build the tree, kpotufe's style
            if(delta>0.0)
                tree.adaptiveRPtree(pc,delta);
            else {
                tree.bsize=split_size_threshold;
                tree.recursive_split(pc);
            }


            double conditional_cost = tree.naturalPrune();

            double nohyper_pvalue = std::min(1.,exp2(conditional_cost-uncond_cost));

            bool exact=true;

            double gtest_pvalue = tree.GTest();
            double exact_pvalue = tree.fisherTest();
            double pvalue = (exact?exact_pvalue:gtest_pvalue);

            cout<<i<<"\tcompression ratio: "<<conditional_cost/uncond_cost
                <<"\tno-hypercomp p-val: "<<nohyper_pvalue
                <<(exact?"\tfisher p-val: ":"\tg-test p-val: ")<< pvalue <<endl;



            pval_ofs<<pvalue<<endl;
            pvalues.insert(pvalue);
            res.pvalues_list.push_back(pvalue);
            res.exact_pvalue = exact;

//             stringstream fname;
//             fname << "tree" << i << ".xml";
//             ofstream ofs(fname.str().c_str());
//             boost::archive::xml_oarchive xml(ofs);
//             xml << boost::serialization::make_nvp("TREE",tree);

            if(makeGraph) {
                //just go to the leaves and consider all pairs there, addProb(1)
                tree.compute_votes(*cwg);
            }

            if(i<10) {
                stringstream ss ;
                ss << persistencefname << "_cc_J" << i << ".txt";
                std::string s(ss.str());
                tree.saveClusters(s);//s is passed by ref
            }

        }

        //now normalize to obtain the average gain contribution of each point
        for(typename Point_cloud::iterator it= pc.get_begin(); it!=pc.get_end(); it++)
            it->template get<6>()[0] /= iter_max;

        double alpha[]= {0.1,0.05,0.01,0.005,0.001,0.0005,0.0001};
        int nalpha = sizeof(alpha) / sizeof(double);
        for(int i=0; i<nalpha; i++) {
            unsigned accepted_hypothesis=combine_pvalues( alpha[i],pvalues);
            res.alpha_hyp.push_back(std::pair<double,unsigned>(alpha[i],accepted_hypothesis));
            cout << "alpha: "<<  alpha[i] << " accepted_hypothesis: " << accepted_hypothesis<<endl;
            if(alpha[i]==0.05)
                res.accepted_hypothesis0_05 = accepted_hypothesis;
        }

        res.max_iter=iter_max;
        //res.delta = delta;
        res.split_size_threshold = split_size_threshold;


        if(makeGraph) {
            std::ofstream ofs(persistencefname.c_str());
            cwg->print(ofs,true);//true for votes
        }
    }




//     void prune(std::string persistencefname) {
// 
//         CGAL_precondition(mixture_model.size()>0);
// 
//         int iter_max=mixture_model.size();
// 
//         bool makeGraph=!persistencefname.empty();
// 
//         bool apost_weights= false;
//         Complete_weighted_graph<typename Point_Cloud::NodeIdType,WP> *cwg;
//         if(makeGraph) {
//             cout<<"Initializing Complete graph's structure"<<endl;
//             cout<<"USING UNIFORM TREE WEIGHTS FOR PERSISTENCE"<<endl;
//             cwg= new Complete_weighted_graph<typename Point_Cloud::NodeIdType,WP> (mixture_model[0].tree.get_root()->get_whole_pc().get_size(),iter_max,apost_weights);
//         }
// 
// 
//         for(int i=0; i<mixture_model.size(); i++) {
// 
//             mixture_model[i].tree.naturalPrune();
// 
//             if(makeGraph) {
//                 //just go to the leaves and consider all pairs there, addProb(1)
//                 mixture_model[i].tree.compute_votes(*cwg);
//             }
// 
// //             if(i<10){
// //               stringstream ss ;
// //               ss << persistencefname << "_cc_J" << i << ".txt";
// //               std::string s(ss.str());
// //               mixture_model[i].tree.saveClusters(s);//s is passed by ref
// //             }
// 
//         }
// 
// 
//         if(makeGraph) {
//             std::ofstream ofs(persistencefname.c_str());
//             cwg->print(ofs,true);//true for votes
//         }
//     }







    void train_and_prune_nohyper(RP_MDL_result & res,Point_Cloud & pc, int split_size_threshold,
                                 int iter_max, double delta, bool comp_expectedGain, std::string persistencefname,
                                 std::string pvalueFname) {

        bool makeGraph=!persistencefname.empty();

        bool apost_weights= false;
        Complete_weighted_graph<typename Point_Cloud::NodeIdType,WP> *cwg;
        if(makeGraph) {
            cout<<"Initializing Complete graph's structure"<<endl;
            cout<<"USING UNIFORM TREE WEIGHTS FOR PERSISTENCE"<<endl;
            cwg= new Complete_weighted_graph<typename Point_Cloud::NodeIdType,WP> (pc.get_size(),iter_max,apost_weights);
        }
        double uncond_cost=uncondCodelength<typename Point_Cloud::CountVec,double, WP>(pc.getCounts(),pc.get_P0Dist());

        cout<<"delta(if >0 :kpotufe's tree): "<<delta<<endl;
        cout<<"if >0 :standard kpotufe"<<endl;
//#else
//      cout<<"if >0 :kpotufe with noisy splits everytime"<<endl;
//#endif

        std::ofstream pval_ofs(pvalueFname.c_str());

        //here we record the total gain contribution of each point, then it will be normalized
        for(typename Point_cloud::iterator it= pc.get_begin(); it!=pc.get_end(); it++)
            it->template get<6>().resize(1,0.);

        ordered_list pvalues;

        for(int i=0; i<iter_max; i++) {
            RPTree tree;


            // build the tree, kpotufe's style
            if(delta>0.0)
                tree.adaptiveRPtree(pc,delta);
            else {
                tree.bsize=split_size_threshold;
                tree.recursive_split(pc);
            }



            double conditional_cost = tree.prune();

            tree.computeGainContribution();

            double pvalue = std::min(1.,exp2(conditional_cost-uncond_cost));
            cout<<i<<"\tcompression ratio: "<<conditional_cost/uncond_cost<<"\tp-value: "<<pvalue  <<endl;
            pval_ofs<<pvalue<<endl;
            pvalues.insert(pvalue);

//             stringstream fname;
//             fname << "tree" << i << ".xml";
//             ofstream ofs(fname.str().c_str());
//             boost::archive::xml_oarchive xml(ofs);
//             xml << boost::serialization::make_nvp("TREE",tree);

            if(makeGraph) {
                //just go to the leaves and consider all pairs there, addProb(1)
                tree.compute_votes(*cwg);
            }

            if(i<10) {
                stringstream ss ;
                ss << persistencefname << "_cc_J" << i << ".txt";
                std::string s(ss.str());
                tree.saveClusters(s);//s is passed by ref
            }

        }

        //now normalize to obtain the average gain contribution of each point
        for(typename Point_cloud::iterator it= pc.get_begin(); it!=pc.get_end(); it++)
            it->template get<6>()[0] /= iter_max;


        if(makeGraph) {
            std::ofstream ofs(persistencefname.c_str());
            cwg->print(ofs,true);//true for votes
        }
    }


    template <class StatCollection, class StatType>
    double computePermPvalue(StatCollection & permStats, StatType stat) {
        int extreme_count=0;

        int nperm=0;
        for(typename StatCollection::iterator it=permStats.begin(); it!=permStats.end(); it++) {
            nperm ++;
            //cout<<"perm CTW^2 codelength: "<<minuslog2(shufflesCTW2[i])<<endl;
            if(*it<=stat)
                extreme_count++;
        }

        //+1 suggested here: http://www.ncbi.nlm.nih.gov/pmc/articles/PMC379178/
        //www.stat.cmu.edu/~cshalizi/402/lectures/08-bootstrap/lecture-08.pdf
        //www.ncbi.nlm.nih.gov/pubmed/21044043
        //The valid but conservative p-value pu has been recommended by a number of authors
        //including Davison and Hinkley (1997), Manly (1997) and Ernst (2004).
        double perm_pvalue= ((double)extreme_count+1)/((double)nperm+1);

        return perm_pvalue;
    }



    void train_and_prune_perm(RP_MDL_perm_result & res,Point_Cloud & pc, int split_size_threshold,
                              int iter_max, int nperm, int seed_for_permutations, double delta,
                              std::string persistencefname) {

        bool makeGraph=!persistencefname.empty();

        bool apost_weights= false;
        Complete_weighted_graph<typename Point_Cloud::NodeIdType,WP> *cwg;
        if(makeGraph) {
            cout<<"Initializing Complete graph's structure"<<endl;
            cout<<"USING UNIFORM TREE WEIGHTS FOR PERSISTENCE"<<endl;
            cwg= new Complete_weighted_graph<typename Point_Cloud::NodeIdType,WP> (pc.get_size(),iter_max,apost_weights);
        }
        double uncond_cost=uncondCodelength<typename Point_Cloud::CountVec,double, WP>(pc.getCounts(),pc.get_P0Dist());

        cout<<"delta(if >0 :kpotufe's tree): "<<delta<<endl;
        cout<<"if >0 :standard kpotufe"<<endl;
        //#else
        //      cout<<"if >0 :kpotufe with noisy splits everytime"<<endl;
        //#endif


        vector<FT> shufflesAvgCodelength(nperm,0.);
        FT actualAvgCodelength=0.;


        //here we record the total gain contribution of each point
        for(typename Point_cloud::iterator it= pc.get_begin(); it!=pc.get_end(); it++)
            it->template get<6>().resize(1,0.);



        for(int i=0; i<iter_max; i++) {
            RPTree tree;


            // build the tree, kpotufe's style
            if(delta>0.0)
                tree.adaptiveRPtree(pc,delta);
            else {
                tree.bsize=split_size_threshold;
                tree.recursive_split(pc);
            }


            FT conditional_cost = tree.naturalPrune();
            //cout<<"actual cost: "<<conditional_cost<<endl;

            actualAvgCodelength += conditional_cost/iter_max;

            ///TODO
            /// pass iter_max to computeGainContribution
            tree.computeGainContribution();

            double pvalue = std::min(1.,exp2(conditional_cost-uncond_cost));
            cout<<i<<"\tcompression ratio: "<<conditional_cost/uncond_cost<<"\tno-hyper p-value: "<<pvalue  <<endl;


            if(makeGraph) {
                //just go to the leaves and consider all pairs there, addProb(1)
                tree.compute_votes(*cwg);
            }



            if(nperm>0) {
                //permutation test
                //cout<<"SEED: "<<seed_for_permutations<<endl;
                //I WANT THE SAME PERMUTATIONS FOR EACH TREE
                boost::random::mt19937 gen(seed_for_permutations);

                //we are going to shuffle ids, so we need to save its normal state in order to compute real codelengths in next iterations
                pc.save_ids_state();

                for(int j=0; j<nperm; j++) {
                    //cout<<"shuffling ids"<<endl;
                    pc.shuffle_population_ids(gen);
                    FT perm_cost = tree.naturalPrune();
                    shufflesAvgCodelength[j] += perm_cost/iter_max;
                    //cout<<"perm_cost: "<<perm_cost<<endl;

                }

                pc.restore_ids_state();

            }

            if(nperm>0) {
                FT perm_pvalue = computePermPvalue(shufflesAvgCodelength,actualAvgCodelength);
                cout<<"(SLOW)current perm p-value: "<<perm_pvalue<<endl;
            }


//             stringstream fname;
//             fname << "tree" << i << ".xml";
//             ofstream ofs(fname.str().c_str());
//             boost::archive::xml_oarchive xml(ofs);
//             xml << boost::serialization::make_nvp("TREE",tree);


#if 0
            if(i<10) {
                stringstream ss ;
                ss << persistencefname << "_cc_J" << i << ".txt";
                std::string s(ss.str());
                tree.saveClusters(s);//s is passed by ref
            }
#endif

        }

        //now normalize to obtain the average gain contribution of each point
        for(typename Point_cloud::iterator it= pc.get_begin(); it!=pc.get_end(); it++)
            it->template get<6>()[0] /= iter_max;


        //compute p-value based on rank of actual avgCodelength vs permutations
        res.perm_pvalue = computePermPvalue(shufflesAvgCodelength,actualAvgCodelength);
        if(nperm>0)
            cout<<"perm p-value: "<<res.perm_pvalue<<endl;


        if(makeGraph) {
            std::ofstream ofs(persistencefname.c_str());
            cwg->print(ofs,true);//true for votes
        }


    }



    ///returns PROBABILITY given by CTW^2 oR CTS^2
    ///also returns a vector of CTW^2 PROBABILITIES given by the label shuffles (nperm)
    ///also returns pvalue given by permutations
    ///projections_test: project according to RP trees and use a one-dim test
    ///projections_alpha: alpha level used to combine p-values (Benjamini-Yekutyeli)(see Cuesta-Alberto paper)
    ///projections_pvalue: pvalue obtained for each tree
    ///posterior model is a vector containing the trained rptrees  and the posterior probability for each rptree
    ///pc is used for geometry and for CTW (and for permutation test), rptree orders it so, another order (pcSEQ) should be used for CTS.
    void train_and_stattest(RP_MDL_result & res,Point_Cloud & pc, int iter_max, int split_size_threshold, int nperm, int seed_for_permutations, bool do_switch, bool projections_test,double projections_alpha, bool removeGlobal , bool knownroot, bool comp_expectedGain, std::string persistencefname, bool unif_weighting, double delta) {

        
        //, double &  perm_pvalue, double &  ctw2_pvalue , double &  cts2_pvalue , double & uncond_cost, double &  ctw2_cost,double &  cts2_cost, unsigned & rp_ks_accepted_hypothesis, multiset<double> & projections_pvalues,PosteriorType  & mixture_model){

        bool makeGraph=!persistencefname.empty();

        double perm_pvalue=999;
        double ctw2_pvalue=999;
        double cts2_pvalue=999;
        double uncond_cost=-1;
        double ctw2_cost=-1;
        double cts2_cost=-1;
        unsigned rp_ks_accepted_hypothesis=999;
        ordered_list projections_pvalues;
        //PosteriorType mixture_model;


        //double n=pc.get_size();

        //this is the point cloud for CTS. pc will be ordered by the rptree costruction.
        //thus, I need to copy it before to use the original order (which can be shuffled by the calling
        //function or not)
        Point_Cloud pcSEQ(pc);


        cout.setf(ios::fixed);
        cout.precision(1);


//    uncond_cost=MLCodelength<typename Point_Cloud::CountVec,double>(pc.getCounts());
        uncond_cost=uncondCodelength<typename Point_Cloud::CountVec,double, WP>(pc.getCounts(),pc.get_P0Dist());

        cout<<"uncond cost "<<uncond_cost<<endl;

        //try multiple partitionings
        //mpfr::mpreal mean_prob=pow(mpfr::mpreal(2),-CTW_cost2);
        WP CTW_mean_prob=0;
        WP CTS_mean_prob=0;
        vector<WP> shufflesCTW2_mean_prob(nperm,0);

        //in these vectors we store the probability obtained for each iteration
        vector<WP> CTW_probs;
        vector<WP> CTS_probs;
        vector<vector<WP> > shufflesCTW_probs(nperm); // in this case, for each permutation, each iteration

        CTW_probs.reserve(iter_max);
        CTS_probs.reserve(iter_max);
        for(int j=0; j<nperm; j++)
            shufflesCTW_probs[j].reserve(iter_max);


        cout<<"(unconditional - conditional codelengths)"<<endl;

        if(projections_test) {
            projections_pvalues.clear();
            cout<<"alpha for one-dim p-values combination (benjamini, yekutyeli)"<<projections_alpha<<endl;
        }

        /////// NOW rptrees are assumed already built
        mixture_model.resize(iter_max);
        //be careful:all the rptrees will share the same pc

        cout  <<fixed;

        /////////////Let's create the table where probabilities are accumulated (conditioned on each tree)
        bool apost_weights= !unif_weighting;//false=uniform weighting
        Complete_weighted_graph<typename Point_Cloud::NodeIdType,WP> *cwg;
        if(makeGraph) {
            cout<<"Initializing Complete graph's structure"<<endl;
            if(apost_weights)
                cout<<"USING A POSTERIORI TREE WEIGHTS FOR PERSISTENCE"<<endl;
            else
                cout<<"USING UNIFORM TREE WEIGHTS FOR PERSISTENCE"<<endl;

            cwg= new Complete_weighted_graph<typename Point_Cloud::NodeIdType,WP> (pc.get_size(),iter_max,apost_weights);
        }
        ///////////////////////////////////////////////////////////////

        cout<<"Using HISTOGRAM estimation"<<endl;

        for(int i=0; i<iter_max; i++) {
            //RPTree & t = mixture_model[i].tree;

            // build the tree, kpotufe's style
            if(delta>0.0)
                mixture_model[i].tree.adaptiveRPtree(pc,delta);
            else {
                mixture_model[i].tree.bsize=split_size_threshold;
                mixture_model[i].tree.recursive_split(pc);
            }
            //cout<<"Tree built"<<endl<<flush;
            mixture_model[i].tree.initializeEstimatorType(HISTO,knownroot,removeGlobal);

            double last_RP_KS_pvalue;
            if(projections_test) {
                last_RP_KS_pvalue=mixture_model[i].tree.RP_KS();
                projections_pvalues.insert(last_RP_KS_pvalue);
            }

            //WP CTS_prob,CTW_prob;
            if(do_switch) {
                CTS_probs.push_back(mixture_model[i].tree.CTS_prob(pcSEQ));
                mixture_model[i].posterior_weight[CTS] = CTS_probs.back() / iter_max; // will be normalized later
            }

            WP nonseq_prob_CTW = mixture_model[i].tree.CTW_prob();

            if(makeGraph) {
                //mixture_model[i].tree.naturalPrune();
                //mixture_model[i].tree.compute_votes(*cwg);
                
                //after CTW_prob, aposteriori probs are computed and can be used for computing the graph's weights
                
                mixture_model[i].tree.compute_CTW_apost_CondProbs(*cwg,i);
                //mixture_model[i].tree.compute_CTW_apost_CondProbs_weighted_by_expecGain(cwg, removeGlobal, knownroot);

                //DEBUG
                //cwg.print(std::cout);
            }

            ///////SEQUENTIAL STUFF
            /*      WP seq_prob_CTW = 1;

                  unsigned int alphabet_size= pcSEQ.get_number_of_pops();
                  vector<WP> P0Dist(alphabet_size);
                  for(unsigned s=0;s<alphabet_size;s++)
            	P0Dist[s]= WP(pcSEQ.getCounts()[s])/WP(pcSEQ.get_size());

                  mixture_model[i].tree.initialize_CTW(alphabet_size, removeGlobal, knownroot, P0Dist);

                  for(typename Point_cloud::iterator it= pcSEQ.get_begin();it!=pcSEQ.get_end();it++){
            	WP sym_prob=mixture_model[i].tree.CTW_prob_symbol(true, it->template get<0>(),it->template get<3>(), removeGlobal, knownroot);
            	seq_prob_CTW*=sym_prob;
                  }

                  cout<<endl;
                  cout<<"non-seq CL: "<<-log2(nonseq_prob_CTW)<<endl;
                  cout<<"root->prob_CTW: "<<-log2(mixture_model[i].tree.get_root()->prob_CTW)<<endl;
                  cout<<"    seq CL: "<<-log2(seq_prob_CTW)<<endl;
                  cout<<"CTW_codel (with learned root)  : "<<mixture_model[i].tree.CTW_codelength()<<endl;
            */
            ///////END OF SEQUENTIAL STUFF


            CTW_probs.push_back(nonseq_prob_CTW);
            mixture_model[i].posterior_weight[CTW] = CTW_probs.back() / iter_max; // will be normalized later


            if(do_switch) {
                //iterative computation in order to avoid CATASTROPHIC CANCELLATION ???
                //CTS_mean_prob+=(CTS_prob-CTS_mean_prob)/i;
                CTS_mean_prob=mean(CTS_probs);

                cts2_cost=-log2(CTS_mean_prob);

                if(cts2_cost<uncond_cost) {
                    cts2_pvalue= exp2(cts2_cost-uncond_cost);
                } else
                    cts2_pvalue = 1.0;

            }
            //CTW_mean_prob+=(CTW_prob-CTW_mean_prob)/i;

            CTW_mean_prob=mean(CTW_probs);

            ctw2_cost=-log2(CTW_mean_prob);
            if(ctw2_cost<uncond_cost)
                ctw2_pvalue= exp2(ctw2_cost-uncond_cost);
            else
                ctw2_pvalue = 1.0;

            //CTW CODELENGTH
            //cout<<fixed<<"\tCTWCL:\t"<<-log2(CTW_probs.back());

            cout<<fixed<<"CTW:\t"<<(uncond_cost +log2(CTW_probs.back()))

                <<"\tCTW^2:\t"<<(uncond_cost- ctw2_cost)
                <<scientific<<"\tCTW2_pval:\t"<<ctw2_pvalue;
            if(do_switch) {
                //CTS CODELENGTH
                //cout<<fixed<<"\tCTSCL:\t"<<-log2(CTS_probs.back());

                cout<<fixed<<"\tCTS:\t"<<(uncond_cost+log2(CTS_probs.back()))

                    <<"\tCTS^2:\t"<<(uncond_cost-cts2_cost)
                    <<scientific<<"\tCTS2_pval:\t"<<cts2_pvalue;
            }

            if(projections_test) {
                rp_ks_accepted_hypothesis=combine_pvalues( projections_alpha,projections_pvalues);
                cout<<"\tRP_KS_pval:\t"<<last_RP_KS_pvalue
                    <<"\tRP_KS^2_hyp:\t"<<rp_ks_accepted_hypothesis;
            }

            if(delta>0.0) {
                double KpoAutoML_cost = mixture_model[i].tree.auto_crit_codelength(delta, true);
                double KpoAutoKT_cost = mixture_model[i].tree.auto_crit_codelength(delta, false);
                cout<<fixed<<"\tKPOAutoML:\t"<< uncond_cost - KpoAutoML_cost ;
                cout<<fixed<<"\tKPOAutoKT:\t"<< uncond_cost - KpoAutoKT_cost ;
            }

            cout.flush();



            if(nperm>0) {
                //permutation test
                //cout<<"SEED: "<<seed_for_permutations<<endl;
                //I WANT THE SAME PERMUTATIONS FOR EACH TREE
                boost::random::mt19937 gen(seed_for_permutations);

                //we are going to shuffle ids, so we need to save its normal state in order to compute real codelengths in nex iterations
                pc.save_ids_state();

                for(int j=0; j<nperm; j++) {
                    //cout<<"shuffling ids"<<endl;
                    pc.shuffle_population_ids(gen);
                    shufflesCTW_probs[j].push_back(mixture_model[i].tree.CTW_prob());
                    //cout<<"shuffle prob:"<<CTW_perm_prob;
                    //iterative computation in order to avoid CATASTROPHIC CANCELLATION ???

                    //shufflesCTW2_mean_prob=(CTW_perm_prob-shufflesCTW2[j])/i;
                    shufflesCTW2_mean_prob[j]=mean(shufflesCTW_probs[j]);


                }

                pc.restore_ids_state();

                //recompute CTW because a posteriori leaf probs are overwritten when computed on permutations
                mixture_model[i].tree.CTW_prob();


            }


            //permutation test
            perm_pvalue=999;
            if(nperm>0) {
                int extreme_count=0;

                for(int j=0; j<nperm; j++) {

                    //cout<<"perm CTW^2 codelength: "<<minuslog2(shufflesCTW2[i])<<endl;
                    if(shufflesCTW2_mean_prob[j]>=CTW_mean_prob)
                        extreme_count++;
                }

                //+1 suggested here: http://www.ncbi.nlm.nih.gov/pmc/articles/PMC379178/
                //www.stat.cmu.edu/~cshalizi/402/lectures/08-bootstrap/lecture-08.pdf
                //www.ncbi.nlm.nih.gov/pubmed/21044043
                //The valid but conservative p-value pu has been recommended by a number of authors
                //including Davison and Hinkley (1997), Manly (1997) and Ernst (2004).
                perm_pvalue= ((double)extreme_count+1)/((double)nperm+1);
                cout//<<"\textreme_count:"<<extreme_count
                        <<scientific<<"\tCTW2 permpval: "<<perm_pvalue;

            }

            cout<<endl;

        }

        cout<<endl;


        //normalize = compute posterior weights
        if(do_switch) {
            WP acc=0;
            for(int i=0; i<iter_max; i++)
                acc+=mixture_model[i].posterior_weight[CTS];

            for(int i=0; i<iter_max; i++)
                mixture_model[i].posterior_weight[CTS]/=acc;

        }
        WP acc=0;
        for(int i=0; i<iter_max; i++)
            acc+=mixture_model[i].posterior_weight[CTW];
        for(int i=0; i<iter_max; i++)
            mixture_model[i].posterior_weight[CTW]/=acc;

        ////////////////PERSISTENCE with CTW
        if(makeGraph) {
            if(apost_weights) {
                vector<WP> weights(iter_max);
                //now posterior weights are computed we can finish the graph's weight computation
                for(int i=0; i<iter_max; i++)
                    weights[i]=mixture_model[i].posterior_weight[CTW];
                //weights[i]= WP(1)/WP(iter_max);//uniform weighting
                cwg->computeTotalProb(weights);
            }
            else{
              
                //cwg->normalize();
            }

            //WP threshold=0.05; // discard edges with weight(probability) lower than 0.5
            //std::cout<<"DISCARDING EDGES WITH WEIGHT LOWER THAN "<<threshold<<std::endl;
            //cwg.computePersistence(threshold);
            //cwg.computePersistence();
            //cwg.print(std::cout);
            std::ofstream ofs(persistencefname.c_str());
            bool printVotes=false;
            cwg->print(ofs,printVotes);
        }
        //////////////////////////////////


        if(do_switch) {
            cout<<"CTS2 weights for each tree"<<endl;
            for(int i=0; i<iter_max; i++)
                cout<<mixture_model[i].posterior_weight[CTS]<<" ";
            cout<<endl;
        } else {
            cout<<"CTW2 weights for each tree"<<endl;
            for(int i=0; i<iter_max; i++)
                cout<<mixture_model[i].posterior_weight[CTW]<<" ";
            cout<<endl;
        }


        /////////// BUILD RESULT //////////////


        if(comp_expectedGain)
            compute_expectedGain(pc,iter_max, do_switch, removeGlobal, knownroot);
        //compute_max_expectedGain(pc,iter_max, do_switch, removeGlobal, knownroot);

        ///// here ends computation of expected gain per point with a posteriori dist


        //a posteriori dist per point for CTW if do_switch=false, otherwise for CTS


//        for(typename Point_cloud::iterator it= pc.get_begin(); it!=pc.get_end(); it++) {
//
//
//             it->template get<6>().resize(1,predict_aposteriori(do_switch,it->template get<0>(),
//                             it->template get<3>(), removeGlobal, knownroot).getWeightProb());//just the a posteriori cond prob
//
//         }


        ///// here ends computation of expected gain per point with a posteriori dist


        res.delta = delta;
        res.split_size_threshold = split_size_threshold;


        res.ctw=true;
        res.max_iter=iter_max;


        if(do_switch)
            res.cts2_conditional_cost = cts2_cost;
        res.ctw2_conditional_cost = ctw2_cost;
//         if(do_switch)
//             res.best_conditional_cost = cts2_cost;
//         else
//             res.best_conditional_cost = ctw2_cost;

        if(do_switch)
            res.cts2_pvalue_bound = cts2_pvalue ;
        res.ctw2_pvalue_bound = ctw2_pvalue ;
//         if(do_switch)
//             res.p_value_bound = cts2_pvalue ;
//         else
//             res.p_value_bound = ctw2_pvalue ;

        //if(do_rp_ks){
        res.rp_ks.accepted_hypothesis=rp_ks_accepted_hypothesis;
        res.rp_ks.alpha=projections_alpha;
        res.rp_ks.pvalues_list.resize( projections_pvalues.size());
        std::copy ( projections_pvalues.begin(), projections_pvalues.end(), res.rp_ks.pvalues_list.begin() );
        //}

        res.unconditional_cost = uncond_cost;


        res.ctw2_perm_pvalue=perm_pvalue;
        res.nperm=nperm;

        res.knownroot = knownroot;
        res.removeGlobal = removeGlobal;

        //return res;



    }


    TreeWeight<RPTree, WP> & get_Tree(int index) {
        return mixture_model[index];
    }

    TreeWeight<RPTree, WP> & getCTS_MAP_Tree(int & index) {
        model_iterator max_i;
        WP max_weight=0;
        int i=0;
        for(model_iterator it=mixture_model.begin(); it!=mixture_model.end(); it++) {
            //cout<<"tree: weight: "<< it->posterior_weight_CTS<<endl;
            if(it->posterior_weight[CTS]>max_weight) {
                max_i=it;
                max_weight=it->posterior_weight[CTS];
                index=i;
            }
            i++;
        }

        max_i->tree.logical_CTS_prune();

        return *max_i;

    }


    //removeGlobal and knownroot not really relevant since, during training,
    // posterior has been updated to be consistent with this option
    // TO DO: remove them
    WP predict_aposteriori(int switching, Point_d & c, unsigned sym,bool removeGlobal, bool knownroot) {
        WP sym_prob_trees_mixture=0;
        //MIX USING POSTERIOR
        for(model_iterator mit=mixture_model.begin(); mit!=mixture_model.end(); mit++) {
            //update=false, we are not learning here
            WP sym_prob=mit->tree.CT_prob_symbol(switching,false, c,
                                                 sym, removeGlobal,
                                                 knownroot);
            sym_prob_trees_mixture+=sym_prob*mit->posterior_weight[switching];

        }
        return sym_prob_trees_mixture;
    }


    //this function should be removed and predict_aposteriori should be used instead
    WP predict_CTS2(Point_d & c, unsigned sym) {
        CGAL_precondition(mixture_model.size()>0);
        CGAL_precondition(sym<mixture_model[0].tree.get_root()->leaf_dist.size());

        WP acc=0;
        for(model_iterator mit=mixture_model.begin(); mit!=mixture_model.end(); mit++)
            acc+=mit->tree.predict_CTS(c,sym) * mit->posterior_weight[CTS];
        return acc;
    }


    unsigned classify_CTS2(Point_d & c) {
        CGAL_precondition(mixture_model.size()>0);
        unsigned alphabet_size=mixture_model[0].tree.get_root()->leaf_dist.size();

        WP max_prob=0;
        unsigned max_i=0;
        for(unsigned i=0; i<alphabet_size; i++) {
            WP prob_i=predict_CTS2(c,i);
            if(prob_i>max_prob) {
                max_prob=prob_i;
                max_i=i;
            }

        }

        return max_i;
    }


    void classify_CTS2(Point_Cloud & pc, std::ofstream & ofs) {
        CGAL_precondition(mixture_model.size()>0);

        for(typename Point_cloud::iterator it= pc.get_begin(); it!=pc.get_end(); it++) {

            unsigned predicted=classify_CTS2(it->template get<0>());
            ofs<<it->template get<0>()<<predicted<<" "<<predict_CTS2(it->template get<0>(),predicted) <<endl;


        }


    }


    void classify_CTS2_MAP(Point_Cloud & pc, std::ofstream & ofs) {
        CGAL_precondition(mixture_model.size()>0);

        int dummy;
        //this selects the best tree and logically prunes it
        RPTree & MAPt= getCTS_MAP_Tree(dummy).tree;

        for(typename Point_cloud::iterator it= pc.get_begin(); it!=pc.get_end(); it++) {

            //classification based on the CTS MAP
            vector<WP> dist=MAPt.predict_CTS_MAP(it->template get<0>());
            typename vector<WP>::iterator max_it=std::max_element(dist.begin(),dist.end());

            unsigned predicted= max_it - dist.begin();

            ofs<<it->template get<0>()<<predicted<<" "<<*max_it<<endl;

        }

    }


protected:
    void compute_expectedGain(Point_Cloud & pc,int iter_max, bool do_switch, bool removeGlobal, bool knownroot) {
        //expected gain per point for CTW if do_switch=false, otherwise for CTS

        unsigned int alphabet_size= pc.get_number_of_pops();

//         vector<WP> P0Dist(alphabet_size);
//         for(unsigned s=0; s<alphabet_size; s++)
//             P0Dist[s]= WP(pc.getCounts()[s])/WP(pc.get_size());

        //NOW WE CONSIDER THE DISTRIBUTION THAT GENERATED THE RANDOM SEQUENCE
        vector<WP> P0Dist = pc.get_P0Dist();


        for(typename Point_cloud::iterator it= pc.get_begin(); it!=pc.get_end(); it++) {

            double expec_gain=0;

            //conditional prob of symbol 0
            WP pcond0;

            //compute prob for each symbol in each context given by given point clouds
            for(unsigned int sym=0; sym<alphabet_size; sym++) {

                WP sym_prob_trees_mixture=0;
                //MIX USING POSTERIOR
                for(int i=0; i<iter_max; i++) {
                    //update=false, we are not learning here
                    //removeGlobal not really relevant since, during training,
                    // posterior has been updated to be consistent with this option
                    WP sym_prob=mixture_model[i].tree.CT_prob_symbol(do_switch,false, it->template get<0>(),sym);
                    sym_prob_trees_mixture+=sym_prob*mixture_model[i].posterior_weight[do_switch];

                }
                if(sym==0)
                    pcond0 = sym_prob_trees_mixture;

                WP P0prob_sym=P0Dist[sym];

                //contribution to expected gain
                expec_gain+=sym_prob_trees_mixture.getWeightProb() * (log2(sym_prob_trees_mixture)-log2(P0prob_sym));

            }
            it->template get<6>().resize(1,expec_gain);//just the expected gain=KL divergence
            it->template get<8>()=pcond0.getWeightProb();
        }

    }

    void compute_max_expectedGain(Point_Cloud & pc,int iter_max, bool do_switch, bool removeGlobal, bool knownroot) {
        //expected gain per point for CTW if do_switch=false, otherwise for CTS

        unsigned int alphabet_size= pc.get_number_of_pops();

//         vector<WP> P0Dist(alphabet_size);
//         for(unsigned s=0; s<alphabet_size; s++)
//             P0Dist[s]= WP(pc.getCounts()[s])/WP(pc.get_size());

        //NOW WE CONSIDER THE DISTRIBUTION THAT GENERATED THE RANDOM SEQUENCE
        vector<WP> P0Dist = pc.get_P0Dist();

        for(typename Point_cloud::iterator it= pc.get_begin(); it!=pc.get_end(); it++) {

            double max_expec_gain=0;

            for(int i=0; i<iter_max; i++) {

                double expec_gain_in_this_tree=0;
                //compute prob for each symbol in each context given by given point clouds
                for(unsigned int sym=0; sym<alphabet_size; sym++) {

                    //update=false, we are not learning here
                    //removeGlobal not really relevant since, during training,
                    // posterior has been updated to be consistent with this option
                    WP sym_prob=mixture_model[i].tree.CT_prob_symbol(do_switch,false, it->template get<0>(),
                                sym, removeGlobal,
                                knownroot);
                    WP P0prob_sym=P0Dist[sym];

                    expec_gain_in_this_tree+=sym_prob.getWeightProb() *(log2(sym_prob)-log2(P0prob_sym));

                }


                max_expec_gain=max(max_expec_gain,expec_gain_in_this_tree);

            }

            it->template get<6>().resize(1,max_expec_gain);//just the expected gain=KL divergence

        }

    }

};

#endif
