#The executable.
EXECUTABLE build_and_run.py

#There is no Input File Option.
IFO-ASSOC-RULE common-regex "explorer_[^_]+"

IFO c "config[^/]+\.spec$"
IFO e "run[^/]+\.spec$"

NFO g
NFO r
NFO print

