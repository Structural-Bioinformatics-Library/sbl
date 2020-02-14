#include <iostream>
#include <random>
#include <vector>
#include <list>
#include <chrono>
#include <fstream>
#include <string>
#include <sstream>


class Isotrop_Energy_Well_Physical_System{
public:

    class Conformation{
    public:
        typedef std::vector<double> Data_Type;
        typedef double Float_Type;

    public:
        std::vector<double> data;
        std::vector<double> grad;

    public:
        double energy;

    public:
        double get_energy() const {return energy;}
        std::vector<double>& get_data(){return data;}
        const std::vector<double>& get_data()const{return data;}

        std::vector<double>& get_grad(){return grad;}
        const std::vector<double>& get_grad()const {return grad;}

        double* get_grad_as_C_array(){return grad.data();}

    };

    struct Initial_Parameters{
        int dimension = 0;
    };

public:

    Isotrop_Energy_Well_Physical_System(Initial_Parameters params):
        dim(params.dimension)
    {
    }

    void compute_energy(Conformation* conf){
        double r2 = 0;
        for(int i = 0 ; i < conf->data.size(); i++){
            r2+= std::pow(conf->data[i],2);
        }

        conf->energy = r2;

        for(int i = 0 ; i < conf->data.size(); i++){
            conf->grad[i] = 2*(conf->data[i]);
        }
    }

    virtual bool check_boundary_condition_fast(const Conformation* const pt) final{
        //TODO non symetric space
        //return pt->data[0] > 0 && pt->data[0] < 1;
        return (pt->energy < 1 && pt->energy > 0);
    }

    virtual bool check_boundary_condition_slow(const Conformation* const pt) final{
        return true;
    }

    virtual void get_starting_sample(Conformation* conf) final{

        conf->get_data().resize(dim);
        conf->get_grad().resize(dim);
        for(int i =0;i<dim;i++){
            conf->get_data()[i] = 0;
        }
        conf->get_data()[0] = 0.99;
        compute_energy(conf);
    }

    unsigned int get_dimension(){
        return dim;
    }

    int dim;
};
