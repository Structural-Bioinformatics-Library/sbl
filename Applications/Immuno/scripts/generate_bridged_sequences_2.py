#!/usr/bin/python

import random
import sys
import os

""" 
File names nomenclature:
mpr: masks proportions, i.e. proba that a mask is going to be used for a sequence
nbs: number of base sequences, i.e. sequences to be mutated
nes: number of mutated variants to be generated from one base sequence
mup: mutation probability i.e. probability to mutate one position independently of the mask (noise)
map: probability that a sequence is muatated using a mask
shp: probability to add one random position at the beginning or at the end of the sequence
"""

## functions
#i################################################################################

# From a weight vector {w_0, w_1, ..., w_{n-1}} whose sum is 1,
# returns i \in {0, .., n-1} with probability wi.  
# Usefull to get the index of an item in a set of items with
# associated proportions
def weighted_choice(weights):
   # r \in [0,1)
   r = random.random()
   indx = 0
   for w in weights:
      if r <= w:
         return indx
      r -= w
      indx += 1

#i################################################################################


alphabet = ('A','C','D','E','F','G','H','I','K','L','M','N','P','Q','R','S','T','V','W','Y')


# Command line stuff
#ii#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#

if len(sys.argv) != 8:
    print("Usage: %s mask1,maks2,...,maskn prop1,prop2,...,propn \\" % os.path.basename(sys.argv[0]))
    print("                                nb_base_seq nb_each_seq mut_proba masked_proba shift_proba")
    print("   - All masks must have the same length")
    print("   - Masks proportions must sum to one")
    print("   - There must be as many proportions as masks")
    print("   - Proportion and probabilities must be in [0,1] except shift proba which must be < 1")
    print(" - Example: %s 001,010,011 0.2,0.3,0.5 50 100 0.2 0.8 0.2" % os.path.basename(sys.argv[0]))
    sys.exit()

# retrieve masks. Convert from "010001,010100" to [(0,1,0,0,0,1),(0,1,0,1,0,0)]
masks_str = sys.argv[1].split(",")
masks_char = map(tuple, masks_str)
masks = []
last_mask_len = -1
for m in masks_char:
    cur_mask = []
    for e in m:
        cur_mask.append(int(e))
    masks.append(tuple(cur_mask))
    if (len(cur_mask) != last_mask_len) and last_mask_len != -1:
        sys.exit("Error: all masks must have the same length")
    last_mask_len = len(cur_mask)

# retrieve proportions
masks_proportions = map(float, sys.argv[2].split(","))
if not sum(masks_proportions) == 1:
    sys.exit("Error: masks_proportions must sum to 1")

if len(masks) != len(masks_proportions):
    sys.exit("Error: number of masks and number of proportions do not match")

nb_base_seq = int(sys.argv[3])
nb_each_seq = int(sys.argv[4])
mut_proba = float(sys.argv[5])
masked_proba = float(sys.argv[6])
shift_proba =  float(sys.argv[7])

if (shift_proba >= 1):
    sys.exit("error: shift_proba must be strictly smaller than one (< 1)")

nb_masks = len(masks)
base_seq_len = len(masks[0])
nb_seq = nb_base_seq * nb_each_seq

params = []
params.append("masks-%s" % "-".join(masks_str))
params.append("mpr-%s" % "-".join(map(str, masks_proportions)))
params.append("nbs-%s" % nb_base_seq)
params.append("nes-%s" % nb_each_seq)
params.append("mup-%s" % mut_proba)
params.append("map-%s" % masked_proba)
params.append("shp-%s" % shift_proba)
filename = "sequences_" + "_".join(params) + ".seq"
outfile = open(filename, "w")

#ii#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#

# prepare base sequence
base_seqs = []
for i in range(nb_base_seq):
    base_seqs.append(tuple(random.choice(alphabet) for x in range(base_seq_len)))
    
# mutate and apply masks
for i in range(nb_seq):
    # base sequence chosen uniformly at random
    base_seq = base_seqs[random.randint(0, nb_base_seq - 1)]
    # random mask chosen at random considering the proportions
    mask = masks[weighted_choice(masks_proportions)]
    # result
    end_seq = list(base_seq)

    # DEBUG
    #print("".join(base_seq))
    #print("".join(map(str, mask)))

    # random positions before, chosen uniformly at random
    prefix = []
    while (random.random() < shift_proba): 
        prefix.append(random.choice(alphabet))

    # add noise, chosen uniformly at random
    for j in range(base_seq_len):
        if random.random() < mut_proba:
            end_seq[j] = random.choice(alphabet)

    # decide if this sequence will be masked
    is_masked = random.random() < masked_proba
    if is_masked:
        # record masked positions (with a 1 in the mask)
        masked_pos = []
        for j in range(base_seq_len):
            if mask[j] == 1:
                masked_pos.append(j)

        # mutate masked positions:
        # choose a symbol uniformly at random in the masked positions
        masked_value = end_seq[random.choice(masked_pos)]
        # and apply it to all the others
        for j in masked_pos:
            end_seq[j] = masked_value

    while (random.random() < shift_proba): # random positions after
        end_seq.append(random.choice(alphabet))

    prefix.extend(end_seq)
    end_seq = prefix
    end_seq_str = "".join(end_seq)
    
    outfile.write(end_seq_str)
    outfile.write("\n")

outfile.close()
