set nokey
set terminal pdf
set output '/dev/null'
plot "./sbl-energy-landscape-analysis__f_all_transition_graph__landmarks___persistence_diagram.txt" notitle
minr = GPVAL_DATA_X_MIN
if(GPVAL_DATA_X_MIN > GPVAL_DATA_Y_MIN) minr = GPVAL_DATA_Y_MIN
maxr = GPVAL_DATA_X_MAX
if(GPVAL_DATA_X_MAX < GPVAL_DATA_Y_MAX) maxr = GPVAL_DATA_Y_MAX
set xrange [minr - 10 : maxr + 10]
set yrange [minr - 10 : maxr + 10]
set terminal pdf
set output "./sbl-energy-landscape-analysis__f_all_transition_graph__landmarks___persistence_diagram.pdf"
replot x with lines notitle
