set dir "./"
set files [glob -nocomplain -directory $dir *.pdb]

foreach file $files {
    mol new $file type pdb
}
