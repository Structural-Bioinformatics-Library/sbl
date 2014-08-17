set terminal pdf
set output '/dev/null'
plot "./sbl-energy-landscape-analysis__f_bln69_10000samples_delta_0_5_lambda_1_001_start_min5_extend_g_p_700__transition_graph__landmarks___persistence_diagram.txt"
minr = GPVAL_DATA_X_MIN
if(GPVAL_DATA_X_MIN > GPVAL_DATA_Y_MIN) minr = GPVAL_DATA_Y_MIN
maxr = GPVAL_DATA_X_MAX
if(GPVAL_DATA_X_MAX < GPVAL_DATA_Y_MAX) maxr = GPVAL_DATA_Y_MAX
set xrange [minr : maxr]
set yrange [minr : maxr]
set output "./sbl-energy-landscape-analysis__f_bln69_10000samples_delta_0_5_lambda_1_001_start_min5_extend_g_p_700__transition_graph__landmarks___persistence_diagram.pdf"
replot x with lines
