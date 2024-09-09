#the first line starts the template and give it a name
domains-template-begin AcrB

#the following lines contain: the name of the label, then the ranges
#of residues corresponding to this label (including the bounds)
#for the 3rd portion of the TM domain, initially, it started at 874, but since TM8 elongate itself at E state, i decided to start it at 866 (after looking at the structure, thanks to Sennhauser article comment about this helix)
TM 1-28 331-494 540-558 876-1044
aHelix 503-539
PN1 43-131
PN2 138-177 279-325
PC1 573-668
PC2 680-717 816-859
DN 183-271
DC 726-811
Loop1 29-42
Loop2 132-137
Loop3 178-182
Loop4 272-278
Loop5 326-330
Loop6 495-502
Loop7 559-572
Loop8 669-679
Loop9 718-725
Loop10 812-815
Loop11 860-875


#the star denotes the complementary, i.e all residues not
#mentionned before in the template
# Coil is not taken into account here to maximize interest of flexible RMSD
#COIL    *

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
