#ifndef WL_XML_SERIALIZER
#define WL_XML_SERIALIZER


#include <boost/multiprecision/mpfi.hpp>
#include <boost/multiprecision/mpfr.hpp>

#include <boost/property_tree/ptree.hpp>
#include <boost/property_tree/xml_parser.hpp>


// #include "WL_DS.hpp"
// #include "WL_v2.hpp"
#include <SBL/CSB/WL_v2.hpp>
#include <SBL/CSB/WL_XML_Serializer.hpp>



template <class WL>
class Result_Serializer_XML{
public:


    virtual void serialize(std::string filename, const WL& wl){
        boost::property_tree::ptree root;

        boost::property_tree::ptree pt;

        const std::shared_ptr<typename WL::Initial_Parameters> paramsPtr = std::static_pointer_cast<typename WL::Initial_Parameters>(wl.get_parameters());
        boost::property_tree::ptree paramPt = serialize_parameters(paramsPtr,wl.get_data_structure().get_params());
        pt.add_child("intial_parameters",paramPt);

        //boost::property_tree::ptree gen_paramPt = serialize_generators_parameters(paramsPtr);
        //pt.add_child("intial_generators_parameters",gen_paramPt);
        //boost::property_tree::ptree initialParams = serialize_parameters(wl->get_parameters);
        //pt.add_child("wl->get_parameters",initialParams);

        for(auto& snapshot : wl.get_snapshots()){
            //Snapshot snapshot = res.first;
            //T_Wang_Landau<SampleGenerator,BinBuilder,EstimatedDensityUpdater,NumCores>::T_WL_Parameters params = res.second;


            boost::property_tree::ptree snapshotPt;

            boost::property_tree::ptree stepPt;
            stepPt.put("<xmlattr>.uint64_t", std::to_string(snapshot.ds_snapshot.num_steps));

            boost::property_tree::ptree incrementPt;
            incrementPt.put("<xmlattr>.double", std::to_string(snapshot.ds_snapshot.increment));

            boost::property_tree::ptree gammaIndexPt;
            gammaIndexPt.put("<xmlattr>.unsigned_int", std::to_string(snapshot.ds_snapshot.gamma_index));

            boost::property_tree::ptree binsPt = serialize_bins(snapshot);

            snapshotPt.add_child("step",stepPt);
            snapshotPt.add_child("increment",incrementPt);
            snapshotPt.add_child("gamma_index",gammaIndexPt);
            snapshotPt.add_child("bin_vector",binsPt);

            pt.add_child("snapshot",snapshotPt);
        }

        root.add_child("WL_run",pt);
        boost::property_tree::xml_writer_settings<std::string> settings('\t', 1);
        write_xml(filename + ".xml", root, std::locale(),settings);
    }

    virtual boost::property_tree::ptree serialize_parameters(const std::shared_ptr<typename WL::Initial_Parameters> params,const typename WL::WL_DS_Initial_Parameters& ds_params){
        boost::property_tree::ptree paramsPt;


        //TODO:save initial bins.... should we?
        //std::list<Bin_energy_range> initial_bins;

        boost::property_tree::ptree continuousPt;
        continuousPt.put("<xmlattr>.bool",ds_params.energy_levels_continuous);
        paramsPt.add_child("energy_levels_continuous",continuousPt);

        boost::property_tree::ptree accept_new_binsPt;
        accept_new_binsPt.put("<xmlattr>.bool",ds_params.accept_new_bins);
        paramsPt.add_child("accept_new_bins",accept_new_binsPt);

        boost::property_tree::ptree new_bins_sizePt;
        new_bins_sizePt.put("<xmlattr>.double",ds_params.new_bins_size);
        paramsPt.add_child("new_bins_size",new_bins_sizePt);

        boost::property_tree::ptree density_updater_typePt;
        density_updater_typePt.put("<xmlattr>.int",ds_params.density_updater_type);
        paramsPt.add_child("density_updater_type",density_updater_typePt);

        boost::property_tree::ptree learning_ratePt;
        learning_ratePt.put("<xmlattr>.double",ds_params.learning_rate);
        paramsPt.add_child("learning_rate",learning_ratePt);

        boost::property_tree::ptree gamma_0Pt;
        gamma_0Pt.put("<xmlattr>.double",ds_params.gamma_0);
        paramsPt.add_child("gamma_0",gamma_0Pt);

        boost::property_tree::ptree flat_histogram_thresholdPt;
        flat_histogram_thresholdPt.put("<xmlattr>.double",ds_params.flat_histogram_threshold);
        paramsPt.add_child("flat_histogram_threshold",flat_histogram_thresholdPt);

        boost::property_tree::ptree histo_check_frequencyPt;
        histo_check_frequencyPt.put("<xmlattr>.int",ds_params.histo_check_frequency);
        paramsPt.add_child("fhisto_check_frequency",histo_check_frequencyPt);

        boost::property_tree::ptree save_typePt;
        if(params->save_type == DoS_save_frequency_type::Log_scale){
            save_typePt.put("<xmlattr>.string","log_scale");
        }
        else {
            if(params->save_type == DoS_save_frequency_type::Normal_scale){
                save_typePt.put("<xmlattr>.string","normal_scale");
            }
            else{
                save_typePt.put("<xmlattr>.string","unknown_scale");
            }

        }
        paramsPt.add_child("save_type",save_typePt);

        boost::property_tree::ptree save_eventsPt;
        save_eventsPt.put("<xmlattr>.bool",ds_params.save_events);
        paramsPt.add_child("save_events",save_eventsPt);

        boost::property_tree::ptree save_frequencyPt;
        save_frequencyPt.put("<xmlattr>.int",params->save_frequency);
        paramsPt.add_child("save_frequency",save_frequencyPt);

        return paramsPt;
        //TODO fill this!
    }

    /*virtual boost::property_tree::ptree serialize_generators_parameters(const std::shared_ptr<typename WL::Initial_Parameters> params){
        boost::property_tree::ptree paramsPt;
        return paramsPt;
    }*/

    virtual boost::property_tree::ptree serialize_bins(const typename WL::Snapshot& snap){

        boost::property_tree::ptree binsPt;

        boost::multiprecision::mpfr_float max = 0;
        std::vector<boost::multiprecision::mpfr_float> log_theta(snap.ds_snapshot.bin_properties.size());
        for(int i = 0; i < snap.ds_snapshot.bin_properties.size(); i++){
            log_theta[i] = boost::multiprecision::mpfr_float(snap.ds_snapshot.bin_properties[i].density);
        }

        //final_density_estimate.resize(log_estimated_density.size());
        //rescaling so that we don't get infinity
        for (int i = 0; i < snap.ds_snapshot.bin_properties.size(); i++){
            if(max < log_theta[i]) max = log_theta[i];
        }
        //avg = avg / (double)log_estimated_density.size();
        boost::multiprecision::mpfr_float tot = 0;
        for (int i = 0; i < snap.ds_snapshot.bin_properties.size(); i++){
            tot = tot + boost::multiprecision::exp(log_theta[i] - max);
        }

        std::cerr << "bins " << std::endl;
        for (unsigned int i = 0; i < snap.ds_snapshot.bin_properties.size(); i++){

            boost::property_tree::ptree binPt;

            boost::property_tree::ptree minPt;
            minPt.put("<xmlattr>.double", snap.ds_snapshot.bin_ranges[i].first);

            boost::property_tree::ptree maxPt;
            maxPt.put("<xmlattr>.double", snap.ds_snapshot.bin_ranges[i].second);

            boost::property_tree::ptree densityPt;
            densityPt.put("<xmlattr>.multiprecision", boost::multiprecision::exp(log_theta[i] - max) / tot);

            binPt.add_child("min", minPt);
            binPt.add_child("max", maxPt);
            binPt.add_child("density", densityPt);

            binsPt.add_child("bin",binPt);
        }
        return binsPt;
    }
};






#endif
