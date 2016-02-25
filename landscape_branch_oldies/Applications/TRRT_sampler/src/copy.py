#! /usr/bin/python

import os.path

def getenv_or_die(name):
    if not(name in os.environ.keys()):
        sys.exit(("The env. %s must be defined. exiting." % name))
    else:
        return os.environ.get(name)    



source_dir = "%s/projects/proj-soft/abs-soft-suite" % getenv_or_die("HOME")
dest_dir   = "%s/projects/proj-research/andrea-papers/cpp/BLN" % getenv_or_die("HOME")

# list of files to be copied, with directories
#i################################################################################
files = []
files.append("ABS-applications/TRRT_sampler/src/trrt-sampler-2D.cpp")
files.append("ABS-applications/TRRT_sampler/src/trrt-sampler-BLN.cpp")
files.append("ABS-applications/TRRT_sampler/src/TRRT_sampler_manager.hpp")
files.append("ABS-applications/TRRT_sampler/src/TRRT_sampler_traits.hpp")
files.append("ABS-applications/TRRT_sampler/src/CMakeLists.txt")
files.append("ABS-core/TRRTSampler/include/ABS-core/CSB/TRRT_sampler.hpp")
files.append("ABS-core/Nearest_neighbour_graph/include/ABS-core/CADS/Nearest_neighbour_query_with_LAESA.hpp")
files.append("ABS-applications/TRRT_sampler/src/lrmsd.h")
files.append("ABS-applications/TRRT_sampler/src/BLN_cfortran/MC_toolbox.hpp")
files.append("ABS-applications/TRRT_sampler/src/BLN_cfortran/BLN_toolbox.hpp")
files.append("ABS-models/SampleRepresentation/include/ABS-models/BLN_conformation.hpp")
files.append("ABS-models/ApplicationTemplate/include/ABS-models/Default_application.hpp")
files.append("ABS-applications/TRRT_sampler/src/Eps_graph_displayer.hpp")
files.append("ABS-applications/TRRT_sampler/src/Forest_embedder.hpp")



# Go !
#i################################################################################

for  filename in files:
    words = os.path.split(filename)
    print "<%s,%s>" % (words[0],words[1])

    # check that the target dir exists
    if words[0] != "":
        tdir = "%s/%s" % (dest_dir,words[0])
        if not os.path.exists(tdir):
            cmd_mkdir = "mkdir -p %s" % tdir
            print "Creating %s" % tdir
            os.system(cmd_mkdir)

    # now: we can copy the file        
    cmd = "cp %s/%s %s/%s" % (source_dir,filename,dest_dir, filename)
    os.system(cmd)




