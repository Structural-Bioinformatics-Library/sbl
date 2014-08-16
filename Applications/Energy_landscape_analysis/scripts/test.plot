set terminal pdf
set output "./sbl-energy-landscape-analysis__f_bln69_10000samples_delta_0_5_lambda_1_001_start_gmin_extend_g__transition_graph__landmarks___persistence_diagram.pdf"
plot "./sbl-energy-landscape-analysis__f_bln69_10000samples_delta_0_5_lambda_1_001_start_gmin_extend_g__transition_graph__landmarks___persistence_diagram.txt" 
minr = GPVAL_DATA_X_MIN
maxr = GPVAL_DATA_X_MAX
if(GPVAL_DATA_X_MIN > GPVAL_DATA_Y_MIN) minr = GPVAL_DATA_Y_MIN;
if(GPVAL_DATA_X_MAX < GPVAL_DATA_X_MAX) maxr = GPVAL_DATA_Y_MAX;
set xrange [minr - 1 : maxr + 1]
set yrange [minr - 1 : maxr + 1]
replot
replot x with lines
