set terminal pdf
set output '/dev/null'
plot "test.txt" 
minr = GPVAL_DATA_X_MIN
maxr = GPVAL_DATA_X_MAX
if(GPVAL_DATA_X_MIN > GPVAL_DATA_Y_MIN) minr = GPVAL_DATA_Y_MIN;
if(GPVAL_DATA_X_MAX < GPVAL_DATA_Y_MAX) maxr = GPVAL_DATA_Y_MAX;
set xrange [minr : maxr]
set yrange [minr : maxr]
set output "test.pdf"
replot x with lines
