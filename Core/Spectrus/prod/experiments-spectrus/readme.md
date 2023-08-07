

* Experiment_spec: class containing the specs of this experiments, which also handles the names of output directories and filenames

* script sbl-sesc-clustering.py : lauchnes 1 experiment;
uses the class Experiment_spec to setup the file and directory names; passes these names to the executable


* sbl-sesc-experiments.py : launches 1 series of experiments, like the previous script. also has a "stats"  mode which 
collects data in all the suitable directories


