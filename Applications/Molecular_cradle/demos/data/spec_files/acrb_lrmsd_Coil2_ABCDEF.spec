#the first line starts the template and give it a name
domains-template-begin AcrB

#the following lines contain: the name of the label, then the ranges
#of residues corresponding to this label (including the bounds)
#for the 3rd portion of the TM domain, initially, it started at 874, but since TM8 elongate itself at E state, i decided to start it at 866 (after looking at the structure, thanks to Sennhauser article comment about this helix)
#The new labels have -1aa if the coil was big enough to not generate an lrmsd of -1.000 and -2aa if lrmsd = -1.000
Coil2 132-137

#the star denotes the complementary, i.e all residues not
#mentionned before in the template
# Coil is not taken into account here to maximize interest of flexible RMSD
#COIL    **

#terminates the template
end

#enumerates the chains and possibly associates template to them
chains-enumeration-begin
ABCDEF like AcrB
end

#groups hierarchically the chains 
chains-hierarchy-begin
M1 A
M2 B
M3 C
M4 D
M5 E
M6 F
end
