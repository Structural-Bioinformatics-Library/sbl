# the executable
EXECUTABLE generate-random-spheres.py

# there is no Input File Option
IFO-ASSOC-RULE none

# the S and s parameters are specified by pairs of values: five pairs here
NFO (number, max-radius) (100, 1) (200, 2) (500, 3) (1000, 4) (10000, 5)

# the centers of the spheres are generated in [0,10] x [0,10] x [0,10]
NFO box-size 10
