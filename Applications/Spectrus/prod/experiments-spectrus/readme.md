

queyras23-fcazals> ./Spectrus_exp_compare_DM_ENM_DMDSSP.py --datasets gluco
/home/fcazals/projects/proj-soft/sbl/Applications/Spectrus/prod/experiments-spectrus/Spectrus_stats_utils.py:7: SyntaxWarning: assertion is always true, perhaps remove parentheses?
  assert(len(clust1) == len(clust2), "the two clusters must be clusterings of the same dataset")
['/user/fcazals/home/projects/proj-soft/sbl/Applications/Spectrus/src/Spectrus/build/sbl-spectrus.exe', '--result_dir', 'compare_DM_ENM_DMDSSP/gluco/results_gluco_ENM', '--pdb_file', '/user/fcazals/home/projects/proj-soft/sbl/Applications/Spectrus/data/datasets/glucosamine_kinase/AF-Q9UJ70-F1-model_v4.pdb', '--chain', 'A', '--ncov_max_dist', '10', '--mode', 'ENM']



Spectrus_exp_compare_DM_ENM_DMDSSP.py : uses constants and pass Spectrus_dataset_spec to Spectrus_run




This experiment scripts aim at performing replicable experiments easily

It uses the following 3-fold hierarchy components :

- Spectrus_experiments : a file containing multiple experiments with specific parameters and a CLI to run all, or a subsets of those experiments
  basically, this script could have been replaced by a MakeFile, but it's written in python for consistency

- Experiment : are a set of Runs that must be considered together to compute experiment-wide statistics. One experiment can be instanced multiple time
with different parameters. Those parameters can be specified in Spectrus_experiments.py

- Run : a run is the interface between python and the sbl-spectrus executable. It creates the command to launch the run and is responsible for keeping track
of output paths and for parsing of output file

To sum up :    Run $\in$ Experiment $\in$ Spectrus_experiments.py

Then we have other components of the system :

- Dataset : a dataset is just a data object holding the paths to all the files needed to use spectrus on a dataset

- constants : file containing all the constants needed across all experiments and that are not likely to be changed across experiments :
  - Datasets : a dictionnary that associate a dataset name to its Dataset
  - executable name
  - other input paths
