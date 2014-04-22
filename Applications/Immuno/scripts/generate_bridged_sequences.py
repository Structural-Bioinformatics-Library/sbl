#!/usr/bin/python


import random
values = ('A','C','D','E','F','G','H','I','K','L','M','N','P','Q','R','S','T','V','W','Y')
masks = [(1,0,0,1,0,0,1,0,0,1)] # l = len(masks[i]) # ms = len(masks)
abundances = [1] # ab: abundances must sum to 1
nb_base_seq = 50#bs: number of starting sequences
nb_each_seq = 500 #es: number of variations for a starting sequence
mut_proba_low = 0.5#pl: probability to mutate a "1" position
mut_proba_high = 0.5 #ph: probability to mutate a "0" position
shift_proba =  0 #sp: probability to add one random position at the beginning or the end

for mask in masks:
    #for k in range(nb_base_seq):
    for k in range(int(round(nb_base_seq * len(masks) * abundances[masks.index(mask)]))):
        base_seq = "".join([random.choice(values) for x in range(len(mask))])
        for i in range(nb_each_seq):
            res = []
            while (random.random() < shift_proba): # random positions before
                res.append(random.choice(values))
            for j in range(len(mask)):
                if mask[j] == 0:
                    if random.random() < mut_proba_high:
                        res.append(random.choice(values))
                    else:
                        res.append(base_seq[j])
                else:
                    if random.random() < mut_proba_low:
                        res.append(random.choice(values))
                    else:
                        res.append(base_seq[j])
                while (random.random() < shift_proba): # random positions after
                    res.append(random.choice(values))

            print "> seq"
            print "".join(res)
