#ifndef COMPOSITION_MOVE_SET_HPP
#define COMPOSITION_MOVE_SET_HPP

#include <algorithm>

#include <SBL/CSB/WL_data_structure.hpp>
// metaprogramming tricks from here: https://codereview.stackexchange.com/questions/173564/implementation-of-static-for-to-iterate-over-elements-of-stdtuple-using-c17
//TODO:license?



template <class Conformation,class ... Move_Set_Traits> struct Composition_Move_Params;
template <class Conformation,class ... Move_Set_Traits> struct Composition_Move_Stats;
template <class WL_DS_Interface,int i> class Composition_WL_Move_Set_Data_Interface;

template <template<class Base_Data_Interface,int i> class Composition_Move_Set_Data_Interface, class Conformation, class ... Move_Set_Traits> class Composition_Move_Set_Controller;

template <class Conformation, class Move_Set_Selector, class ... Move_Set_Traits>
class Composition_Move_Set;

template<template<class Base_Data_Interface,int i> class Composition_Move_Set_Data_Interface,class Move_Set_Selector, class ... Move_Set_Traits> class Composition_Move_Set_Traits;

template<class Move_Set_Selector, class ... Move_Set_Traits>
using Composition_Move_Set_Traits_WL = Composition_Move_Set_Traits<Composition_WL_Move_Set_Data_Interface, Move_Set_Selector,Move_Set_Traits...>;


//!
//! \brief 
//! 

template <typename T, T Begin,  class Func, T ...Is>
constexpr void static_for_impl( Func &&f, std::integer_sequence<T, Is...> )
{
    ( f( std::integral_constant<T, Begin + Is>{ } ),... );
}

template <typename T, T Begin, T End, class Func >
constexpr void static_for( Func &&f )
{
    static_for_impl<T, Begin>( std::forward<Func>(f), std::make_integer_sequence<T, End - Begin>{ } );
}

template <class Tuple>
constexpr std::size_t tuple_size( const Tuple & )
{
    return std::tuple_size<Tuple>::value;
}




template <typename Tuple, typename F, std::size_t ...Indices>
void for_each_impl(Tuple&& tuple, F&& f, std::index_sequence<Indices...>) {
    using swallow = int[];
    (void)swallow{1,
        (f(std::get<Indices>(std::forward<Tuple>(tuple))), void(), int{})...
    };
}

template <typename Tuple, typename F>
void for_each(Tuple&& tuple, F&& f) {
    constexpr std::size_t N = std::tuple_size<std::remove_reference_t<Tuple>>::value;
    for_each_impl(std::forward<Tuple>(tuple), std::forward<F>(f),
                  std::make_index_sequence<N>{});
}




//!
//! \brief Collect into a tuple the params of all move sets
//! 
template <class Conformation,class ... Move_Set_Traits>
struct Composition_Move_Params{

    std::tuple<typename Move_Set_Traits::template Move_Set<Conformation>::Move_Params...> move_params;
};

//!
//! \brief Collect into a tuple the stats of all move sets
//! 
template <class Conformation,class ... Move_Set_Traits>
struct Composition_Move_Stats{

    std::tuple<typename Move_Set_Traits::template Move_Set<Conformation>::Move_Stats...> move_stats;
};


//!
//! \brief Class for the i-th move set to access its data stored in the WL DS
//! To see how it works: index i: generates a new interface  
//! for a MS: in each bin: data for each MS
//! for a combined MS: in each bin: tuple for all MS
//! class on top on the interface, to access the data of the i-th MS
//!
template <class WL_DS_Interface,int i>
class Composition_WL_Move_Set_Data_Interface{
public:
    Composition_WL_Move_Set_Data_Interface(WL_DS_Interface wl_ds):ds(wl_ds){}

    Bin_energy_range& get_bin_range(int index){
        return ds.get_bin_range(index);
    }

    auto& get_ms_bin_info(int index){
        return std::get<i>(ds.get_ms_bin_info(index).ms_datas);
        //return ds->bin_properties[index].MS_info;
    }

    Bin_properties_Internal& get_general_bin_info(int index){
        return ds.get_general_bin_info(index);
        //return ds->bin_properties[index];
    }

    int get_number_of_bins(){
        return ds.get_number_of_bins();
        //return ds->bin_ranges.size();
    }

    uint64_t get_num_steps(){
        return ds.get_num_steps();
        //return ds->num_steps;
    }

    int get_gamma_index(){
        return ds.get_gamma_index();
        //return ds->gamma_index;
    }

private:
    WL_DS_Interface ds;
};

/*template <template<class Base_Data_Interface,int i> class Composition_Move_Set_Data_Interface, class ... Move_Set_Traits>
class Composition_Move_Set_Data_Updater{
public:

    class Move_Set_Data{
    public:
        std::tuple<typename Move_Set_Traits::Data_Updater::Move_Set_Data ...> ms_datas;
    };


    void update_info(const auto& newpt,const auto& oldpt,
                     const bool& accepted,const bool& boundary_check, Composition_Move_Stats<Move_Set_Traits...>& move_stats,
                     auto& data_interface){


        static_for<std::size_t, 0, std::tuple_size<my_tuple_t>::value>( [&]( auto i)
        {
            Composition_Move_Set_Data_Interface<decltype(data_interface),i> c_data_interface(data_interface);
            std::get<i>(move_sets_ds).update_info(newpt,oldpt,accepted,boundary_check, std::get<i>(move_stats.move_stats),c_data_interface);
        });
    }

    void reset_bin_info(Move_Set_Data& ms_data){
        static_for<std::size_t, 0, std::tuple_size<my_tuple_t>::value>( [&]( auto i)
        {
            std::get<i>(move_sets_ds).reset_bin_info(std::get<i>(ms_data.ms_datas));
        });
    }

    typedef std::tuple<typename Move_Set_Traits::Data_Updater ...> my_tuple_t;
    std::tuple<typename Move_Set_Traits::Data_Updater...> move_sets_ds;
};*/


//========================================================================================================================================================
//========================================================================================================================================================
//========================================================================================================================================================
//========================================================================================================================================================


//!
//! \brief Contoler : controls the MS
//! WL calls the controller of the  combined MS, which (recursively, thanks to templates) calls 
//! the defered controllers
//!
template <template<class Base_Data_Interface,int i> class Composition_Move_Set_Data_Interface, class Conformation, class ... Move_Set_Traits>
class Composition_Move_Set_Controller{
public:

    typedef Composition_Move_Params<Conformation,Move_Set_Traits ...> Move_Params;

    struct Parameters{
        std::tuple<typename Move_Set_Traits::template Controller<Conformation>::Parameters...> params;
    };

    class Move_Set_Controller_Data{
    public:
        std::tuple<typename Move_Set_Traits::template Controller<Conformation>::Move_Set_Controller_Data ...> ms_datas;
    };

    Composition_Move_Set_Controller() = default;

    Composition_Move_Set_Controller(Parameters params){

        static_for<std::size_t, 0, std::tuple_size<my_tuple_t>::value>( [&]( auto i)
        {
            std::get<i>(move_controllers) = decltype(std::get<i>(move_controllers))(std::get<i>(params.params));
        });
    }

    Move_Params get_move_params(auto& x,auto& data_interface){

        Move_Params params;
        static_for<std::size_t, 0, std::tuple_size<my_tuple_t>::value>( [&]( auto i)
        {
            Composition_Move_Set_Data_Interface<decltype(data_interface),i> c_data_interface(data_interface);
            std::get<i>(params.move_params) = std::get<i>(move_controllers).get_move_params(x,c_data_interface);
        });

        return params;
    }

    void update_parameters_before_move(auto& current_ds_conformation,auto& next_ds_conformation,auto& data_interface,auto& move_set,auto* physical_system){

        static_for<std::size_t, 0, std::tuple_size<my_tuple_t>::value>( [&]( auto i)
        {
            Composition_Move_Set_Data_Interface<decltype(data_interface),i> c_data_interface(data_interface);
            std::get<i>(move_controllers).update_parameters_before_move(current_ds_conformation,next_ds_conformation,c_data_interface,
                                                                        std::get<i>(move_set.move_sets),physical_system);
        });
    }

    std::vector<int> update_parameters(auto& data_interface){

        //TODO change this, merge res form others
        std::vector<int> res;

        static_for<std::size_t, 0, std::tuple_size<my_tuple_t>::value>( [&]( auto i)
        {
            Composition_Move_Set_Data_Interface<decltype(data_interface),i> c_data_interface(data_interface);
            std::vector<int> current_res = std::get<i>(move_controllers).update_parameters(c_data_interface);
            for(auto& bin : current_res){
                if(std::find(res.begin(),res.end(),bin) == res.end())
                    res.push_back(bin);
            }
        });

        return res;
    }

    void update_info(const auto& newpt,const auto& oldpt,
                     const bool& accepted,const bool& boundary_check, Composition_Move_Stats<Conformation,Move_Set_Traits...>& move_stats,
                     auto& data_interface){


        static_for<std::size_t, 0, std::tuple_size<my_tuple_t>::value>( [&]( auto i)
        {
            Composition_Move_Set_Data_Interface<decltype(data_interface),i> c_data_interface(data_interface);
            std::get<i>(move_controllers).update_info(newpt,oldpt,accepted,boundary_check, std::get<i>(move_stats.move_stats),c_data_interface);
        });
    }

    void reset_bin_info(Move_Set_Controller_Data& ms_data){
        static_for<std::size_t, 0, std::tuple_size<my_tuple_t>::value>( [&]( auto i)
        {
            std::get<i>(move_controllers).reset_bin_info(std::get<i>(ms_data.ms_datas));
        });
    }

    typedef std::tuple<typename Move_Set_Traits::template Controller<Conformation>...> my_tuple_t;
    std::tuple<typename Move_Set_Traits::template Controller<Conformation>...> move_controllers;

};


//========================================================================================================================================================
//========================================================================================================================================================
//========================================================================================================================================================
//========================================================================================================================================================

//!
//! \brief As above, but for move sets rather than controllers
//!
template <class Conformation, class Move_Set_Selector, class ... Move_Set_Traits>
class Composition_Move_Set{
public:

    typedef Composition_Move_Params<Conformation,Move_Set_Traits...> Move_Params;
    using Move_Stats = Composition_Move_Stats<Conformation,Move_Set_Traits...>;

    struct Parameters{
        std::tuple<typename Move_Set_Traits::template Move_Set<Conformation>::Parameters...> params;
    };

public:

    Composition_Move_Set() = default;

    Composition_Move_Set(auto* physical_system,Parameters params){

        static_for<std::size_t, 0, std::tuple_size<my_tuple_t>::value>( [&]( auto i)
        {
            std::get<i>(move_sets) = std::tuple_element_t<i,my_tuple_t>(physical_system,std::get<i>(params.params));
            //decltype(std::get<i>(move_sets)) A(physical_system);
        });
    }


    std::pair<double,Move_Stats> generate_conformation(Conformation* const startingConf, Conformation* const newConformation,
                                                                     Move_Params& move_params, auto* physical_system){


        std::pair<double,Move_Stats> move_stats;
        Move_Set_Selector selector;
        auto proba_move_sets = selector(startingConf,newConformation,move_params,physical_system,move_sets);
        std::discrete_distribution<int> distrib(proba_move_sets.begin(),proba_move_sets.end());
        int choice = distrib(rng);

        static_for<std::size_t, 0, std::tuple_size<my_tuple_t>::value>( [&]( auto i)
        {
            if( i == choice){
                auto res = std::get<i>(move_sets).generate_conformation(startingConf,newConformation,
                                                                        std::get<i>(move_params.move_params),physical_system);
                move_stats.first += res.first * proba_move_sets[i];
                std::get<i>(move_stats.second.move_stats) = res.second;
                std::get<i>(move_stats.second.move_stats).move_set_used = true;
            }
            else{
                std::get<i>(move_stats.second.move_stats).move_set_used = false;
            }
        });

        static_for<std::size_t, 0, std::tuple_size<my_tuple_t>::value>( [&]( auto i)
        {
            if( i != choice){
                if(proba_move_sets[i] > 0)
                    move_stats.first += proba_move_sets[i] * std::get<i>(move_sets).get_move_probability(startingConf,newConformation,
                                                                                                       std::get<i>(move_params.move_params),physical_system);
            }
        });

        return move_stats;
    }

    double get_move_probability(Conformation* const start, Conformation* const end,Move_Params params, auto* physical_system){

        Move_Set_Selector selector;
        auto proba_move_sets = selector(start,end,params,physical_system,move_sets);

        double proba = 0;

        static_for<std::size_t, 0, std::tuple_size<my_tuple_t>::value>( [&]( auto i)
        {
            if(proba_move_sets[i] > 0){
                //std::cout << "pm " << proba_move_sets[i] << " ";

                proba += proba_move_sets[i] * std::get<i>(move_sets).get_move_probability(start,end,std::get<i>(params.move_params),physical_system);
            }
        });

        return proba;
    }

//private:
    typedef std::tuple<typename Move_Set_Traits::template Move_Set<Conformation> ...> my_tuple_t;
    std::tuple<typename Move_Set_Traits::template Move_Set<Conformation> ...> move_sets;

    std::mt19937 rng;

};


template<template<class Base_Data_Interface,int i> class Composition_Move_Set_Data_Interface,class Move_Set_Selector, class ... Move_Set_Traits>
class Composition_Move_Set_Traits{
public:

    //using Move_Params = Composition_Move_Params<Move_Set_Traits ...>;

    template <class Conformation>
    using Move_Set = Composition_Move_Set<Conformation, Move_Set_Selector, Move_Set_Traits ...>;

    //using Move_Stats = Composition_Move_Stats<Move_Set_Traits...>;
    template <class Conformation>
    using Controller = Composition_Move_Set_Controller<Composition_Move_Set_Data_Interface,Conformation,Move_Set_Traits...>;

    //using Data_Updater = Composition_Move_Set_Data_Updater<Composition_Move_Set_Data_Interface,Move_Set_Traits...>;

};

template<class Move_Set_Selector, class ... Move_Set_Traits>
using Composition_Move_Set_Traits_WL = Composition_Move_Set_Traits<Composition_WL_Move_Set_Data_Interface, Move_Set_Selector,Move_Set_Traits...>;

#endif
