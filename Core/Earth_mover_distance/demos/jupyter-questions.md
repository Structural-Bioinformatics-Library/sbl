
# Three classes of programs, right, for:

we have 3 types of programs, namely for
* weighted points
* graphs 
* transition graphs

thus: sbl-emd-sequences.exe  -> sbl-emd-wp-sequences???

TOM: Remind that we name the executables as a function of the input, not of the DS. Inputs are sequences

# Example : Comparing weighted points : 

## call:
  compareSamples("data/bln69_minima_1.txt","data/bln69_energies_1.txt",\
               "data/bln69_minima_2.txt","data/bln69_energies_2.txt") 

question: comment le poids est-il calcule???


question: sbl-emd-wp-euclid.exe ... n'a-t'on pas sbl-emd-wp-lrmsd.exe?
ce serait plus logique pour l'appel

  compareSamples("data/bln69_minima_1.txt","data/bln69_energies_1.txt",\
               "data/bln69_minima_2.txt","data/bln69_energies_2.txt") 

## ./sbl-emd-wp-euclid.exe --help

Earth Mover Distance (EMD):
  --with-connectivity-constraints [=arg(=1)] (=0)
                                        Run EMD-CC instead of EMD.


question: est-il logique d'avoir --with-cc alors que c'est sbl-emd-wp ... ie on traite
des weighted points et pas un graphe???

nb: res le meme car pas de contrainte ... a verifier res le meme

# Example : Comparing graphs

print("Marker : Calculation Started")
compareGraphs("data/bln69_minima_1.txt","data/bln69_energies_1.txt", "data/bln69_edges_1.txt",\
              "data/bln69_minima_2.txt","data/bln69_energies_2.txt", "data/bln69_edges_2.txt", True)      
print("Marker : Calculation Ended")

cumulative mass source: -9373.71124229750239464920
cumulative mass demand: -9388.33313279270078055561

question: nombres negatifs??? how are the default weights  set???
