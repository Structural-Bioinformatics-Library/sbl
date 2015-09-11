#! /usr/bin/python

import pdb
import re  #regular expressions 
import sys #misc system
import os
from optparse import OptionParser
import subprocess

## Accessing environment variable
#i################################################################################
def getenv_or_die(name):
    if not(name in os.environ.keys()):
        sys.exit(("The env. %s must be defined. exiting." % name))
    else:
        return os.environ.get(name)    

# Project
#i################################################################################
class Project:

    def __init__(self, options):
        self.options = options

        self.my_home = getenv_or_die("HOME")
        
    def run(self):
        if self.options.check:
            self.check_links()
            
        if self.options.prod:
            self.production()
        elif self.options.dev:
            self.dev()


    def check_links(self):
            
        cmd = "linkchecker http://localhost:4000/"
        os.system(cmd)

        
    def production(self):

        cmd = ""
        
        #sys.exit("=========Disabled for now=========")
        cmd += "scp -oStrictHostKeyChecking=no -r feeling-responsive sbl.inria.fr:\"~\";"
        
        cmd += "ssh -t -oStrictHostKeyChecking=no sbl.inria.fr '"

        #some sleep for the process to be really killed
        cmd += "sudo killall ruby-mri; sudo sleep 5;"        
        cmd += "sudo rm -f /srv/www/feeling-responsive;"
        cmd += "sudo ln -s ~/feeling-responsive /srv/www/feeling-responsive;"
        cmd += "sudo nohup /srv/www/feeling-responsive/_run_jekyll < /dev/null > ~/jekyll_out 2> ~/jekyll_err;"

        #update symbolic links
        cmd += "sudo ln -s /srv/www/bugzilla ~/feeling-responsive/bugzilla;"
        cmd += "sudo ln -s /srv/www/doc ~/feeling-responsive/doc;"
        cmd += "sudo ln -s /srv/www/demos ~/feeling-responsive/demos;"
        cmd += "sudo ln -s /srv/www/fig ~/feeling-responsive/fig;"
        
        cmd += "'"
        os.system(cmd)

    # jekyll serve
    # fcazals   9495     1  0 10:45 pts/18   00:00:00 /usr/bin/ruby-mri /usr/local/bin/jekyll serve
    def find_kill_pid(self):
        
        cmd = "ps -ef | grep \"jekyll serve\""
        for line in os.popen(cmd).readlines():
            line = line[:-1]                       # strip

            if not re.search("ruby-mri", line):
                continue
            print "----",line

            words = re.split("\s+", line)
            pid = int(words[1])
            cmd = "kill -9 %s" % pid
            os.system(cmd)
            
    def dev(self):
        self.find_kill_pid()

        cmd = "jekyll serve --detach --config $SBL_DIR/website/feeling-responsive/_config.yml,$SBL_DIR/website/feeling-responsive/_config_dev.yml --destination /tmp/_site --source $SBL_DIR/website/feeling-responsive"
        os.system(cmd)

##================================================================================
#options

parser = OptionParser()

# fetch one file
#parser.add_option("-f", "--file", dest="filename", metavar="FILE", help="Process one file")

# actions
parser.add_option("-p", "--prod", action="store_true", dest="prod", default=False, help="Send in production")
parser.add_option("-d", "--dev", action="store_true", dest="dev", default=False, help="Local devpt text")
parser.add_option("-c", "--check", action="store_true", dest="check", default=False, help="Check links")


(options, args) = parser.parse_args()
proj = Project(options)
proj.run()


