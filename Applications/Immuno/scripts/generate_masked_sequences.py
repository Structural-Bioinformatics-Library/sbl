#!/usr/bin/python

import random
import sys
import os
import argparse

""" 
Output file name nomenclature:
  mpr: masks proportions, i.e. proba that a mask is going to be used for a sequence
  nbs: number of base sequences, i.e. sequences to be mutated
  nes: number of mutated variants to be generated from one base sequence
  mup: mutation probability i.e. probability to mutate one position independently of the mask (noise)
  map: probability that a sequence is muatated using a mask
  shp: probability to add one random position at the beginning or at the end of the sequence
Values are separated by dashes, section by underscores
"""

## functions
#i################################################################################

# From a weight vector {w_0, w_1, ..., w_{n-1}} whose sum is 1,
# returns i \in {0, .., n-1} with probability w_i.  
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

description_list = ["Generate sequences with commons positional amino-acid patterns given by masks. "]
description_list.append("Conditions: ")
description_list.append("All masks must have the same length; ")
description_list.append("Masks proportions must sum to one; ")
description_list.append("There must be as many proportions as there are masks; ")
description_list.append("Proportion and probabilities must be in [0,1] except shift-proba which must be < 1")
description_str = "".join(description_list)

parser = argparse.ArgumentParser(description=description_str)
parser.add_argument("-m", "--masks", help="List of masks, separated by underscores, e.g. 10110_10010", default="101010")
parser.add_argument("-p", "--props", help="List of masks proportions, separated by semicolons, e.g. 0.1_0.9", default="1")
parser.add_argument("-b", "--nb-base-seq", help="Number of base sequences", default=1)
parser.add_argument("-e", "--nb-each-seq", help="Number of sequences to be generated through mutation from one base sequence", default=100)
parser.add_argument("-u", "--mutation-proba", help="Probability to mutate any position independently of the masks (noise)", default=0.1)
parser.add_argument("-a", "--apply-mask-proba", help="Probability to apply a mask to a given sequence", default=0.8)
parser.add_argument("-s", "--shift-proba", help="Probability to add random postition at the beginning or the end of a sequence", default=0.1)
args = parser.parse_args()

# retrieve masks. Convert from "010001_010100" to [(0,1,0,0,0,1),(0,1,0,1,0,0)]
masks_str = args.masks.split("_")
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
masks_proportions = map(float, args.props.split("_"))
if not sum(masks_proportions) == 1:
    sys.exit("Error: masks_proportions must sum to 1")

if len(masks) != len(masks_proportions):
    sys.exit("Error: number of masks and number of proportions do not match")

# other parameters
nb_base_seq = int(args.nb_base_seq)
nb_each_seq = int(args.nb_each_seq)
mut_proba = float(args.mutation_proba)
masked_proba = float(args.apply_mask_proba)
shift_proba =  float(args.shift_proba)

if (mut_proba > 1 or mut_proba < 0 or 
    masked_proba > 1 or masked_proba < 0):
    sys.exit("Error: mutaiton_proba and apply_mask_proba must be in [0,1]")

if (shift_proba >= 1 or shift_proba < 0):
    sys.exit("Error: shift_proba must be in [0,1)")



#ii#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#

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
    # print("".join(base_seq))
    # print("".join(map(str, mask)))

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
        # and assign it to all the others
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
