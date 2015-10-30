set nokey
set terminal pdf
set output '/dev/null'
plot "results/sbl-transition-graph-builder-from-sampled-energy-landscape-lrmsd__points_file_bln69_sampling__f_bln69_sampling_energies__number_neighbors_20__persistence_diagram.txt"using 2:3 notitle
minr = GPVAL_DATA_X_MIN
if(GPVAL_DATA_X_MIN > GPVAL_DATA_Y_MIN) minr = GPVAL_DATA_Y_MIN
maxr = GPVAL_DATA_X_MAX
if(GPVAL_DATA_X_MAX < GPVAL_DATA_Y_MAX) maxr = GPVAL_DATA_Y_MAX
set xrange [minr : maxr]
set yrange [minr : maxr]
set terminal pdf
set output "results/sbl-transition-graph-builder-from-sampled-energy-landscape-lrmsd__points_file_bln69_sampling__f_bln69_sampling_energies__number_neighbors_20__persistence_diagram.pdf"
replot x with lines notitle
