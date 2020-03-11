#include <pybind11/pybind11.h>
#include <pybind11/functional.h>
#include <pybind11/stl.h>

/*#include <iostream>
#include <random>
#include <vector>
#include <list>
#include <chrono>
#include <fstream>
#include <string>
#include <sstream>*/

#include <SBL/CSB/Wang_Landau.hpp>
#include <SBL/CSB/No_overstep_move_set.hpp>
#include <SBL/CSB/Gaussian_move_set.hpp>
#include <SBL/CSB/No_overstep_cone_move_set.hpp>
#include <SBL/CSB/Combined_move_set.hpp>


using namespace SBL::GT;

struct Python_Physical_System_Parameters{
    int dimension = 0;
    std::function<double(std::vector<double>)> energy_function;
    std::function<std::vector<double>(std::vector<double>)> grad_function;
    std::function<bool(std::vector<double>)> boundary_function;
    std::function<std::vector<double>()> initial_conformation;

    double test(std::vector<double> x){
        return energy_function(x);
    }
};


class Python_Physical_System{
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

    /*struct Initial_Parameters{
        int dimension = 0;
        std::function<double(std::vector<double>)> energy_function;
        std::function<std::vector<double>(std::vector<double>)> grad_function;
        std::function<bool(std::vector<double>)> boundary_function;
        std::function<std::vector<double>()> initial_conformation;
    };*/
    using Initial_Parameters = Python_Physical_System_Parameters;

public:

    Python_Physical_System(Initial_Parameters params):
        dim(params.dimension),
        energy_function(params.energy_function),
        grad_function(params.grad_function),
        boundary_function(params.boundary_function),
        initial_conformation(params.initial_conformation)
    {
    }

    void compute_energy(Conformation* conf){
        conf->energy = energy_function(conf->data);
        conf->grad = grad_function(conf->data);
    }

    virtual bool check_boundary_condition_fast(const Conformation* const pt) final{
        return boundary_function(pt->data);
    }

    virtual bool check_boundary_condition_slow(const Conformation* const pt) final{
        return true;
    }

    virtual void get_starting_sample(Conformation* conf) final{
        conf->data = initial_conformation();
        compute_energy(conf);
    }

    unsigned int get_dimension(){
        return dim;
    }

    int dim;
    std::function<double(std::vector<double>)> energy_function;
    std::function<std::vector<double>(std::vector<double>)> grad_function;
    std::function<bool(std::vector<double>)> boundary_function;
    std::function<std::vector<double>()> initial_conformation;
};

int add(int i, int j) {
    return i + j;
}

int func_args(const std::function<int(int)>&f){
    return f(10);
}

/*class Move_Set_Selector{
public:
    std::array<double,2> operator()(auto* const startingConf, auto* const newConformation,
                    auto& move_params, auto* physical_system) const{
        std::array<double,2> selector;
        selector[0] = 0.5;
        selector[1] = 0.5;
        return selector;
    }
};*/

//here, we choose to use the Gaussian move set with probability proba_gaussian, which is 0.5 by default
class Move_Set_Selector{
public:
    std::array<double,2> operator()(auto* const startingConf, auto* const newConformation,
                    auto& move_params, auto* physical_system,auto move_sets) const{
        std::array<double,2> selector;
        selector[0] = 1 -  proba_gaussian;
        selector[1] = proba_gaussian;
        return selector;
    }

    static double proba_gaussian;
};

double Move_Set_Selector::proba_gaussian = 0.5;

//in the composition data structures, indice 0 zill be no_overstep, indice 1 for Gaussian
using Combined_MS_Traits = T_Combined_Move_Set_Traits_WL<Move_Set_Selector,No_Overstep_Cone_Move_Set_Traits,Gaussian_Move_Set_Traits>;

using Move_Set_Traits = Combined_MS_Traits;//Composition_Move_Set_Traits_WL<Move_Set_Selector,Gradient_Move_Set_Traits,Gaussian_Move_Set_Traits>;
using WL_Python = T_Wang_Landau<Python_Physical_System,Move_Set_Traits>;
using WL_Params = WL_Python::Parameters;
using DS_Params = WL_Python::WL_DS_Parameters;
using DS_Base_Params = decltype(DS_Params::base_ds_params);

using Combined_MS_Controller_Params = Combined_MS_Traits::Controller<typename Python_Physical_System::Conformation>::Parameters;
using Combined_MS_Params = Combined_MS_Traits::Move_Set<typename Python_Physical_System::Conformation>::Parameters;

using No_Overstep_Cone_MS_Controller_Params = T_No_Overstep_Cone_Move_Set_Controller<typename Python_Physical_System::Conformation>::Parameters;
using No_Overstep_Cone_MS_Params = T_No_Overstep_Cone_Move_Set<typename Python_Physical_System::Conformation>::Parameters;

using Gaussian_MS_Controller_Params = T_Gaussian_Move_Set_Controller<typename Python_Physical_System::Conformation>::Parameters;
using Gaussian_MS_Params = T_Gaussian_Move_Set<typename Python_Physical_System::Conformation>::Parameters;

class DS_Params_Python: public DS_Params
{
public:
    std::function<double(std::vector<double>)> f;
};

using Snapshot = WL_Python::Snapshot;
using DS_Snapshot = WL_Python::WL_DS::DS_Snapshot;
using Bin_Properties = WL_Python::WL_DS::Bin_Properties;

/*template<int i>
static auto get_ms_params_type(){
    WL_Python::Move_Set::Parameters a;
    return std::get<i>(a.params);
}*/

//using Gradient_MS_Params = WL_Python::Move_Set::Parameters;//decltype(get_ms_params_type<0>());
//using Gaussian_MS_Params = decltype(get_ms_params_type<1>());

//using Gradient_MS_Controller_Params = WL_Python::Move_Set_Controller::Parameters;

/*class Python_Move_Set_Params{
public:
    Gradient_MS_Params gradient_ms_params;
    //Gaussian_MS_Params gaussian_ms_params;
    Gradient_MS_Controller_Params gradient_ms_controller_params;
};*/

double test(WL_Params p){
    return p.save_rate;
}

std::vector<Snapshot> run_WL(uint64_t num_steps,WL_Params wl_params,DS_Params_Python ds_params,
            Python_Physical_System_Parameters phy_params_,
            Combined_MS_Params ms_params_,Combined_MS_Controller_Params ms_controller_params_){

    wl_params.roll_back_check_frequency = 10000000;

    //set the function to integrate if needed
    if(ds_params.integrate_function){
        ds_params.integration_function = [ds_params](auto& x){return ds_params.f(x.pt->data);};
    }

    //we only use 1 core, so create array of size 1
    std::array<Python_Physical_System_Parameters,1> phy_params = {phy_params_};
    std::array<Combined_MS_Params,1> ms_params = {ms_params_};
    std::array<Combined_MS_Controller_Params,1> ms_controller_params = {ms_controller_params_};
    WL_Python WL(wl_params,ds_params,phy_params,ms_controller_params,ms_params);
    std::cout << "A" << std::endl;
    WL.run_WL(num_steps);
    std::cout << "B" << std::endl;
    return WL.get_snapshots();
}

namespace py = pybind11;

#ifdef SBL_PYBIND11_OLD
PYBIND11_PLUGIN(WLPython) {
    py::module m("WLPython",
    R"pbdoc(
        Wang-Landau binding for Python
        -----------------------
        .. currentmodule:: WLPython
        .. autosummary::
           :toctree: _generate
           run_WL
           Bin_Properties
    )pbdoc");
#else
PYBIND11_MODULE(WLPython, m) {
    m.doc() = R"pbdoc(
        Wang-Landau binding for Python
        -----------------------
        .. currentmodule:: WLPython
        .. autosummary::
           :toctree: _generate
           run_WL
           Bin_Properties
    )pbdoc";
#endif

    m.def("run_WL",&run_WL,R"pbdoc(
                          run a Wang-Landau simulation
                          returns a vector of snapshots
                       )pbdoc");


    py::class_<Bin_Properties>(m,"Bin_Properties")
            .def(py::init<>())
            .def_readwrite("log_density",&Bin_Properties::density)
            .def_readwrite("histo",&Bin_Properties::histo)
            .def_readwrite("f_accumulate",&Bin_Properties::f_accumulate)
            .def_readwrite("num_f_eval",&Bin_Properties::num_f_eval);

    py::class_<DS_Snapshot>(m,"DS_Snapshot")
            .def(py::init<>())
            .def_readwrite("bin_ranges",& DS_Snapshot::bin_ranges)
            .def_readwrite("bin_properties",& DS_Snapshot::bin_properties)
            .def_readwrite("increment",& DS_Snapshot::increment)
            .def_readwrite("gamma_index",& DS_Snapshot::gamma_index)
            .def_readwrite("num_steps",& DS_Snapshot::num_steps)
            .def_readwrite("exp_regime",& DS_Snapshot::exp_regime)
            .def_readwrite("num_mixing",& DS_Snapshot::num_mixing)
            .def_readwrite("num_steps_mixing",& DS_Snapshot::num_steps_mixing)
            .def_readwrite("climbs",& DS_Snapshot::climbs)
            .def_readwrite("descents",& DS_Snapshot::descents);

    py::class_<Snapshot>(m,"Snapshot")
            .def(py::init<>())
            .def_readwrite("ds_snapshot",&Snapshot::ds_snapshot);


    py::enum_<DS_Base_Params::One_Over_t_Policy>(m,"One_Over_t_Policy")
            .value("Original_WL",DS_Base_Params::One_Over_t_Policy::Original_WL)
            .value("One_Over_t_Switch",DS_Base_Params::One_Over_t_Policy::One_Over_t_Switch)
            .value("One_Over_t_Deterministic",DS_Base_Params::One_Over_t_Policy::One_Over_t_Deterministic);

    py::class_<DS_Base_Params>(m,"DS_Base_Params")
            .def(py::init<>())
            .def_readwrite("initial_bins",&DS_Base_Params::initial_bins)
            .def_readwrite("energy_levels_continuous",&DS_Base_Params::energy_levels_continuous)
            .def_readwrite("accept_new_bins",&DS_Base_Params::accept_new_bins)
            .def_readwrite("new_bins_size",&DS_Base_Params::new_bins_size)
            .def_readwrite("gamma_0",&DS_Base_Params::gamma_0)
            .def_readwrite("one_over_t_algo",&DS_Base_Params::one_over_t_algo)
            .def_readwrite("flat_histogram_threshold",&DS_Base_Params::flat_histogram_threshold)
            .def_readwrite("histo_check_frequency",&DS_Base_Params::histo_check_frequency)
            .def_readwrite("learning_rate",&DS_Base_Params::learning_rate);


    py::class_<DS_Params_Python>(m,"DS_Params")
            .def(py::init<>())
            .def_readwrite("integration_function",&DS_Params_Python::integration_function)
            .def_readwrite("base_ds_params",&DS_Params_Python::base_ds_params)
            .def_readwrite("position_save_frequency",&DS_Params_Python::position_save_frequency)
            .def_readwrite("integration_function",&DS_Params_Python::f)
            .def_readwrite("integrate_function",&DS_Params_Python::integrate_function);


    py::class_<No_Overstep_Cone_MS_Params>(m,"No_Overstep_Cone_MS_Params")
            .def(py::init<>())
            .def_readwrite("coords_to_remove", & No_Overstep_Cone_MS_Params::coords_to_remove);

    py::class_<No_Overstep_Cone_MS_Controller_Params>(m,"No_Overstep_Cone_MS_Controller_Params")
            .def(py::init<>())
            .def_readwrite("update_parameters_frequency", & No_Overstep_Cone_MS_Controller_Params::update_parameters_frequency)
            .def_readwrite("update_stopping_time", & No_Overstep_Cone_MS_Controller_Params::update_stopping_time)
            .def_readwrite("use_cone", & No_Overstep_Cone_MS_Controller_Params::use_cone)
            .def_readwrite("allow_splitting", & No_Overstep_Cone_MS_Controller_Params::allow_splitting)
            .def_readwrite("reduced_dimension", & No_Overstep_Cone_MS_Controller_Params::reduced_dimension)
            //.def_readwrite("proba_exploration", & No_Overstep_Cone_Controller_Params::proba_exploration)
            .def_readwrite("proba_cone", & No_Overstep_Cone_MS_Controller_Params::proba_cone);

    py::class_<Gaussian_MS_Params>(m,"Gaussian_MS_Params")
            .def(py::init<>())
            .def_readwrite("coords_to_remove", & Gaussian_MS_Params::coords_to_remove);

    py::class_<Gaussian_MS_Controller_Params>(m,"Gaussian_MS_Controller_Params")
            .def(py::init<>())
            .def_readwrite("sigma", & Gaussian_MS_Controller_Params::sigma);

    py::class_<Combined_MS_Params>(m,"Combined_MS_Params")
            .def(py::init<>())
            .def_readwrite("params", & Combined_MS_Params::params);

    py::class_<Combined_MS_Controller_Params>(m,"Combined_MS_Controller_Params")
            .def(py::init<>())
            .def_readwrite("params", & Combined_MS_Controller_Params::params);

    py::class_<Move_Set_Selector>(m,"Move_Set_Selector")
            .def(py::init<>())
            .def_readwrite_static("params", & Move_Set_Selector::proba_gaussian);


    py::class_<Python_Physical_System_Parameters>(m,"Physical_System_Params")
            .def(py::init<>())
            .def_readwrite("energy_func",& Python_Physical_System_Parameters::energy_function)
            .def_readwrite("grad_func",& Python_Physical_System_Parameters::grad_function)
            .def_readwrite("boundary_func",& Python_Physical_System_Parameters::boundary_function)
            .def_readwrite("initial_conformation_func",& Python_Physical_System_Parameters::initial_conformation)
            .def_readwrite("dimension",& Python_Physical_System_Parameters::dimension)
            .def("test",& Python_Physical_System_Parameters::test);

    py::enum_<DoS_save_frequency_type>(m,"Save_Type")
            .value("Linear_Scale", DoS_save_frequency_type::Normal_scale)
            .value("Log_Scale", DoS_save_frequency_type::Log_scale);

    py::class_<WL_Params>(m,"WL_Params")
            .def(py::init<>())
            .def_readwrite("debug_display_rate",& WL_Params::debug_display_rate)
            .def_readwrite("save_frequency",& WL_Params::save_frequency)
            .def_readwrite("save_type",& WL_Params::save_type)
            .def_readwrite("save_rate", & WL_Params::save_rate);

    m.def("test",&test);

#ifdef VERSION_INFO
    m.attr("__version__") = VERSION_INFO;
#else
    m.attr("__version__") = "dev";
#endif
}
