#!/usr/bin/python

import random

values = ('A','C','D','E','F','G','H','I','K','L','M','N','P','Q','R','S','T','V','W','Y')
#masks = [(1,0,0,1,0,0,1,0,0,1)] # l = len(masks[i]) # ms = len(masks)
masks = [(0,0,0,0,1,1,0,1,0,0)] # l = len(masks[i]) # ms = len(masks)

abundances = [1] # ab: abundances must sum to 1
nb_base_seq = 50#bs: number of starting sequences
nb_each_seq = 500 #es: number of variations for a starting sequence
mut_proba = 0.8#mup: probability to mutate a position
masked_proba = 0.0 #map: probability that a sequence will "wear" the mask
shift_proba =  0.2 #sp: probability to add one random position at the beginning or the end

for mask in masks:
    #for k in range(nb_base_seq):
    for k in range(int(round(nb_base_seq * len(masks) * abundances[masks.index(mask)]))):
        # random base sequence
        # base_seq = "".join([random.choice(values) for x in range(len(mask))])
        base_seq = tuple(random.choice(values) for x in range(len(mask)))
        for i in range(nb_each_seq):
            prefix = []
            while (random.random() < shift_proba): # random positions before
                prefix.append(random.choice(values))
            res = [] 
            res.extend(list(base_seq))
            # decides if this noisy sequence will be masked
            seq_is_masked = random.random() < masked_proba
            # positions with a "1"
            masked_pos = []
            for j in range(len(mask)):
                if (mask[j] == 1 and seq_is_masked):
                    masked_pos.append(j)
                # add noise
                if random.random() < mut_proba:
                    res[j] = random.choice(values)
            if seq_is_masked:
                # choose a symbol at random in the "1" positions
                masked_value = res[random.choice(masked_pos)]
                # and apply it to all the others
                for j in masked_pos:
                    res[j] = masked_value
            while (random.random() < shift_proba): # random positions after
                res.append(random.choice(values))

            prefix.extend(res)
            print "> seq"
            print "".join(prefix)
