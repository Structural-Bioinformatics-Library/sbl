This experiment scripts aim at performing replicable experiments easily

It uses the following components :
- Spectrus_experiments : a file containing multiple experiments with specific parameters and a CLI to run all, or a subsets of those experiments
- Experiment : are a set of Runs that must be considered together to compute experiment-wide statistics. One experiment can be instanced multiple time
with different parameters. Those parameters can be specified in Spectrus_experiments.py
- Run : a run is the interface between python and the sbl-spectrus executable. It creates the command to launch the run and is responsible for keeping track
of output paths and for parsing of output file
- Dataset : a dataset is just a data object holding the paths to all the files needed to use spectrus on a dataset
- constants : file containing all the constants needed across all experiments and that are not likely to be changed across experiments :
  - datasets
  - executable name

# old
* Experiment_spec: class containing the specs of this experiments, which also handles the names of output directories and filenames

* script sbl-sesc-clustering.py : lauchnes 1 experiment;
uses the class Experiment_spec to setup the file and directory names; passes these names to the executable


* sbl-sesc-experiments.py : launches 1 series of experiments, like the previous script. also has a "stats"  mode which 
collects data in all the suitable directories


