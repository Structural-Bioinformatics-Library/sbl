#The executable.
EXECUTABLE $SBL_DIR/Applications/Landscape_explorer/scripts/build_and_run.py

#There is no Input File Option.
IFO-ASSOC-RULE common-regex "explorer_[^_]+"

IFO c "config[^/]+\.spec$"
IFO e "run[^/]+\.spec$"

NFO g
NFO r
NFO password "Offenbach(13)"
NFO machines  "mouflage;ascot;pecheur;cabestan"
NFO num_repeat  5
