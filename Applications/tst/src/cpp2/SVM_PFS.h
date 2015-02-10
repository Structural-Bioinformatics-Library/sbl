#ifndef _SVM_PFS_H_
#define _SVM_PFS_H_

#include <dlib/svm.h>
#include "PFS.h"
#include "Dim_d_tools.h"
#include<assert.h>

///Sym_type must be an unsigned type
///valid symbols: 0..alphaCard-1
template<class Sym_type, class Point_d, class WP,class Sym_iterator, class Ctxt_iterator>
//class KNN_PFS : public PFS<typename LabeledKNN::Sym_type,typename LabeledKNN::Point_d, WP>{
class SVM_PFS : public PFS<Sym_type,Point_d, WP,Sym_iterator, Ctxt_iterator> {
public:
    typedef SVM_PFS Self;
    typedef PFS<Sym_type,Point_d, WP,Sym_iterator, Ctxt_iterator> Parent;

    typedef double FT;

    // The svm functions use column vectors to contain a lot of the data on which they
    // operate. So the first thing we do here is declare a convenient typedef.

    // This typedef declares a matrix with 2 rows and 1 column.  It will be the
    // object that contains each of our 2 dimensional samples.   (Note that if you wanted
    // more than 2 features in this vector you can simply change the 2 to something else.
    // Or if you don't know how many features you want until runtime then you can put a 0
    // here and use the matrix.set_size() member function)

    typedef std::map<unsigned long,double> sample_type;
    
    //i was using this one
    //typedef dlib::matrix<FT, 0, 1> sample_type; //<double, 2, 1>

    typedef double label_type;

    typedef std::vector<sample_type> samples_type;
    typedef std::vector<label_type> labels_type;

    typedef typename samples_type::size_type size_type;

    typedef std::vector<size_type>              CountVec;


    // This is a typedef for the type of kernel we are going to use in this example.
    // In this case I have selected the radial basis kernel that can operate on our
    // 2D sample_type objects
    //typedef dlib::sigmoid_kernel<sample_type> kernel_type;
    typedef dlib::sparse_linear_kernel<sample_type> kernel_type;
    
    //i was using this one
    //typedef dlib::radial_basis_kernel<sample_type> kernel_type;
    

    // We can also train a decision function that reports a well conditioned probability
    // instead of just a number > 0 for the +1 class and < 0 for the -1 class.
    typedef dlib::probabilistic_decision_function<kernel_type> probabilistic_funct_type;
    //typedef dlib::normalized_function<probabilistic_funct_type> pfunct_type;
    
    // Here we normalize all the samples by subtracting their mean and dividing by their
    // standard deviation.  This is generally a good idea since it often heads off
    // numerical stability problems and also prevents one large feature from smothering
    // others.  Doing this doesn't matter much in this example so I'm just doing this here
    // so you can see an easy way to accomplish this with the library.  
    //dlib::vector_normalizer<sample_type> normalizer;

protected:
    // Here we create an instance of the pegasos svm trainer object we will be using.
    //dlib::svm_nu_trainer<kernel_type> trainer;
    dlib::svm_c_linear_trainer<kernel_type> trainer;
    
  //I was using this one
    //dlib::svm_c_ekm_trainer <kernel_type> trainer; 
    
    //dlib::svm_c_trainer <kernel_type> trainer; 
    //dlib::svm_pegasos<kernel_type> trainer; 
    
    size_type n; //seen samples

    size_type train_every;

    //svm cost constant
    double c;
    double sq_sigma; 
    
    unsigned dim;

    

    bool kt;//if true use KT estimator over raw prob as if they were votes

    // Now we make objects to contain our samples and their respective labels.
    samples_type samples;
    labels_type labels;

    probabilistic_funct_type learned_pfunct;
    //pfunct_type learned_pfunct; 

public:
 
//     struct SqDist{
//       typedef sample_type::type FT;
//       FT operator()(sample_type & i,sample_type & j){
//         return dlib::length_squared(i-j);
//       }
//     };
  
    SVM_PFS(){}
  
  
    void reset_n(){}
  
    template<class Point_d_iterator>
    SVM_PFS(Sym_type _alphaCard,bool _kt, size_type _train_every, double _c,
             Point_d_iterator beg,Point_d_iterator end ):
        Parent(_alphaCard),n(0),train_every (_train_every),c(_c), kt(_kt) {
        if(_alphaCard!=2) {
            std::cerr << "SVM_PFS: alphaCard must be 2" << std::endl;
            exit(1);
        }
        
        dim=beg->dimension();
        
        size_type expected_n = end - beg;
        samples.reserve(expected_n);
        labels.reserve(expected_n);
   
        // let the normalizer learn the mean and standard deviation of the samples
        for(Point_d_iterator i=beg;i!=end;i++){
          sample_type z;
          point_d_to_sample_type(*i,z);
          samples.push_back(z);
        }
        
//         normalizer.train(samples);
// 
//         learned_pfunct.normalizer = normalizer;
//         
//         // now normalize each sample
//         for (unsigned long i = 0; i < samples.size(); ++i)
//           samples[i] = normalizer(samples[i]); 

//         //Set kernel size to MEAN (median would be better) distance between points in aggregate sample
//         //must be done on normalized samples!
//         T_median_dist<samples_type::iterator,SqDist> median_sqdist;
//         
// #ifndef NDEBUG
//         sq_sigma = dlib::compute_mean_squared_distance(samples);
// #endif
//         //take the 100 first samples only (should be pooled x,y samples)
//         //as in Gretton's code for mmd_boot
//         sq_sigma = median_sqdist(samples.begin(),(samples.size()<=100?samples.end():samples.begin()+100));
        
        
        samples.clear();
        samples.reserve(expected_n);
        

        //T_avg_sq_diameter_d<Kernel_d,Point_d_iterator> avg_sq_diameter;
        //double sq_sigma = avg_sq_diameter(beg,end);
        
        //gamma = - gamma_in_wikipedia_page : http://en.wikipedia.org/wiki/Radial_basis_function_kernel
        double gamma= 1.0/(2.0*sq_sigma);
        
        //i was using this
        //trainer.set_kernel(kernel_type(gamma));
        
        trainer.set_c(c);
        
        //for pegasos:
         //trainer.set_lambda(0.00001);
        
        //trainer.set_kernel(kernel_type(0.15625));
        //trainer.set_nu(0.15625);
        
        
    }

    bool isValid(const Sym_type & x) {
        return (x<this->alphaCard) && (x>=0);
    }


//     void point_d_to_sample_type(const Point_d & c,sample_type & z) {
//         z.set_size(dim);
//         for(unsigned i=0; i<dim; i++)
//           z(i) = c[i];
//           //z[i] = c[i];
//     }

    void point_d_to_sample_type(const Point_d & c,sample_type & z) {
        //z.set_size(dim);
        for(unsigned i=0; i<dim; i++)
          //z(i) = c[i];
          z[i] = c[i];
    }

    
    label_type sym_type_to_label_type(const Sym_type & x) {
        return(x==1?1:-1);
    }

//     Sym_type label_type_sym_type(const label_type & l){
//       return(l==1?1:0);
//     }


    WP predict (const Sym_type & x, const Point_d & c) {
        assert(isValid(x));


        sample_type z;
        point_d_to_sample_type(c,z);

        // we have a function that returns the probability that a given sample is of the +1 class.
        double prob1 = learned_pfunct(z);
        if((prob1<0)||(prob1>1) ){
          std::cerr << "worng probability: "<<prob1<<std::endl;
          exit(1);
        }

        //std::cerr << prob1 << endl;
        
        if(kt) {
            CountVec votes(2);
            votes[1] = round(prob1*n) ;
            votes[0] = round((1-prob1)*n) ;
            return seqKTEstimator<WP>( votes , x);
        } else
            return (x==1?prob1:1-prob1);

    }

    void process (const Sym_type & x, const Point_d & c) {
        assert(isValid(x));

        n++;
        sample_type z;

        point_d_to_sample_type(c,z);
        label_type l=sym_type_to_label_type(x);

        //learn with normalized samples
        //samples.push_back(normalizer(z));
        samples.push_back(z);
        labels.push_back(l);


        if(n % train_every == 0) {

            trainer.train(samples, labels); // perform the actual SVM training and save the results

            //learned_pfunct.function = dlib::train_probabilistic_decision_function(trainer, samples, labels, 3);
            learned_pfunct = dlib::train_probabilistic_decision_function(trainer, samples, labels, 10);
            // Now we have a function that returns the probability that a given sample is of the +1 class.
        }

    }

  void deleteSamples(){
    samples_type().swap(samples);   // clear samples reallocating 
    labels_type().swap(labels);   // clear labels reallocating 
  }
    
  std::string toString(){
    std::stringstream ss;
    ss<<"norm-SVM PFS C="<<c<<
      //" sq_sigma=median_sqdist of first 100 samples " <<
      " KT="<<kt<<" train_every="<<train_every;
    return ss.str(); 
  }

  std::string toSString(){
    return "SVM";
  }
  
  template<class Archive>
void serialize(Archive & ar, const unsigned int version)
{
    //boost::serialization::void_cast_register<Self, Parent>();
    ar & BOOST_SERIALIZATION_BASE_OBJECT_NVP(Parent);
    std::string aux(toString());
    ar & boost::serialization::make_nvp("SVM_PFS",aux);
}

  
    Self * clone() {
        return new Self(*this); //this should copy the knn structure
    }


};

#endif