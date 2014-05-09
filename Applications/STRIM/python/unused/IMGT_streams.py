# file IMGT.py

import re
import sys
import os.path


#i###############################################################################

## Class IMGT_streams: various outpout streams for specific pieces of information

#i###############################################################################
class IMGT_streams:
    
    """
    OBSOLTETE BY THE TIME OF THE arc SUBMISSION

    This class contains output streams--one stream corresponds to one output file:
    - one for the main log_file
    - one for each HLL type (heavy chain, light chain, ligand type)
    """
    
    # the following are static variables    
        
    # map a string to a stream to write into
    HLL_key__to__stream = dict()
    run_name = ""
    log_fp = "" #xfc-todo: type for a null stream???
    hll_stream = ""

    @staticmethod    
    def initialize_from(fname_or_lfiles):        
        # grab the file name and prepare it to create the output filenames
        run_name = os.path.split(fname_or_lfiles)[1]
        run_name = re.sub("\.\w{3}", "", run_name)#remove suffix
        run_name = re.sub("^IMGT-", "", run_name) #remove prefix

        if not os.path.isdir("IMGT_results/logs"):
            os.makedirs("IMGT_results/logs")
            
        log_fn = "IMGT_results/logs/%s_log.txt" % run_name
        print ("Creating %s for run name <%s>" % (log_fn, run_name))

        # main log file
        log_fp = open(log_fn, "w")
        if not log_fp:
            sys.exit("Could not open log file")

        # the stream we dump the statistics into: hll_stream is set to one of the values in HLL_key__to__stream
        # for now, we set it to the main log_file too
        hll_stream = log_fp


    # the destructor closes the streams        
    @staticmethod 
    def close_streams():
        log_fp.close()
        for (u,v) in HLL_key__to__stream.iteritems():
            v.close()
            
    # make sure we have a stream to write into; if not, create it
    @staticmethod 
    def manage_outut_streams_open(hll_key):

        if not HLL_key__to__stream.has_key(hll_key):
            #print hll_key, "here"
            hll_key_fn = "logs/%s_%s.txt" % (run_name,hll_key)
            #sys.exit( ("HHL-about to create %s" % hll_key_fn) )
            hll_key_fp = open(hll_key+".txt", "w")
            # record the file pointer
            HLL_key__to__stream[hll_key] = hll_key_fp
            hll_stream = hll_key_fp
        else:
            #print hll_key, "here"
            hll_stream = HLL_key__to__stream[hll_key]
            print hll_stream
            
    # all outputs so far should be printed with this funciton now
    @staticmethod 
    def dump_gen_info(str):
        log_fp.write(str)

    # specific to our tables    
    @staticmethod 
    def dump_HLL_info(hll_key,str):
        print "about to dump <%s> into <%s> dictionary" % (str,hll_key)
        manage_outut_streams_open(hll_key)
        hll_stream.write(str)
