EXECUTABLE sbl-vorlume-pdb.exe
IFO f "\.pdb$"

# xfc: mandatory of nothing happens
IFO-ASSOC-RULE unary

NFO log

# xfc bug -> requires an argument ... contradicst the doc
# xfc only remove from the batch spec if # at beg of line
NFO output-prefix 

NFO verbose
#NFO water # bug -> no-water
NFO radius-water 0 1.35 1.4

NFO occupancy-policy 1
