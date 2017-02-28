#!/usr/bin/python

from SBL.Batch_manager import *

####---- data generation
batch = BM_Batch()
batch.load_run_specification("batch-generate-points-2.spec")
batches_d = batch.split_per_selected_option("N")
odirs_data = []
for b in batches_d:
    if self.options.run_data:
        b.run()
    odirs_data.append(b.get_output_directory())

####---- clustering
odirs_clust = []
for directory in odirs_data:
    batch = BM_Batch()
    batch.load_dataset(directory, ".*.txt", False)
    batch.load_run_specification("batch-cluster.spec")
    batch.run()
    odirs_clust.append(batch.get_output_directory())

####---- visualizing
for directory in odirs_clust:
    batch = BM_Batch()
    batch.load_dataset(directory, ".*.txt", False)
    batch.load_run_specification("batch-cluster-visu.spec")
    batch.run()

####---- comparison
for directory in odirs_clust:
    batch = BM_Batch()
    batch.load_dataset(directory, ".*.txt", False)
    batch.load_run_specification("batch-compare-clusters.spec")
    batch.run()

