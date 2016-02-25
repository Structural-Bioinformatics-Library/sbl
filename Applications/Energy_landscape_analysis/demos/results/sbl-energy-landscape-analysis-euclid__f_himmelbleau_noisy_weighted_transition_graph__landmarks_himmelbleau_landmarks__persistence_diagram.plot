set nokey
set terminal pdf
set output '/dev/null'
plot "results/sbl-energy-landscape-analysis-euclid__f_himmelbleau_noisy_weighted_transition_graph__landmarks_himmelbleau_landmarks__persistence_diagram.txt"using 2:3 notitle
minr = GPVAL_DATA_X_MIN
if(GPVAL_DATA_X_MIN > GPVAL_DATA_Y_MIN) minr = GPVAL_DATA_Y_MIN
maxr = GPVAL_DATA_X_MAX
if(GPVAL_DATA_X_MAX < GPVAL_DATA_Y_MAX) maxr = GPVAL_DATA_Y_MAX
set xrange [minr : maxr]
set yrange [minr : maxr]
set terminal pdf
set output "results/sbl-energy-landscape-analysis-euclid__f_himmelbleau_noisy_weighted_transition_graph__landmarks_himmelbleau_landmarks__persistence_diagram.pdf"
replot x with lines notitle
