

# current

* "Executing step 1.": -> "Executing step: generation of  Markov chains"

* Generating Markov chains...
100% [||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||]

-> Generating one Markov chain for each source

* upon termination: mention the directory containing the matrices

* "Executing step 2." -> "Executing step: computing hit probabilities"

* refactoring of code into SBL_PPIN_simulation / SBL_PPIN_application

NB: if SBL_PPIN_application handles several values of r: then, define as man instances
of SBL_PPIN_input+ SBL_PPIN_simulation_result


# old
* shutil.which() : added a second call with the path of the package. to be generalized

* python/sbl*.py: 9 scripts -> too many : we need to select

* in python:
   * block of code duplicated: keep the second one only ... but print the command line to see the command executed ... very useful to debug. I did it.
  * list the files generated to see that something happened
  * show some radar plots
