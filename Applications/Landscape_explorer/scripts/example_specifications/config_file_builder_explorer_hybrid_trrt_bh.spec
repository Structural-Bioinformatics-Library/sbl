#The executable.
EXECUTABLE /user/tdreyfus/home/projects/sbl/Applications/Landscape_explorer/scripts/config_file_builder.py

#There is no Input File Option.
IFO-ASSOC-RULE none

NFO model "bln69"
NFO number 10000
NFO delta 0.2
NFO Boltzmann 1
NFO temp-init 2
NFO fails-temp 30
NFO lambda-temp 0.95
NFO tau-delta 0.95
NFO fails-delta 5
NFO points-file "/user/tdreyfus/home/projects/sbl/Applications/Landscape_explorer/scripts/bln69_global_minimum.txt"
NFO num-point 1
NFO e "atomic"
NFO reinit 100
