#the first line starts the template and give it a name
domains-template-begin AcrB

#the following lines contain: the name of the label, then the ranges
#of residues corresponding to this label (including the bounds)
Whole 1-1044


#the star denotes the complementary, i.e all residues not
#mentionned before in the template
# Coil is not taken into account here to maximize interest of flexible RMSD
#COIL    **

#terminates the template
end

#enumerates the chains and possibly associates template to them
chains-enumeration-begin
A like AcrB
end

#groups hierarchically the chains 
chains-hierarchy-begin
M1 A
end

