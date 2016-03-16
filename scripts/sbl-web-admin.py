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
        

    def check_links(self):
            
        cmd = "linkchecker http://localhost:4000/"
        os.system(cmd)

        
    def check_online_doc(self):

        cmd = "ssh -t -oStrictHostKeyChecking=no sbl.inria.fr '"
        
        color = ""
        if self.options.color:
            color = "--color=auto"
        cmd += "sudo grep %s -r -i --include \\*.dox todo /home/tdreyfus/html/share/doc/SBL;" % color
        cmd += "sudo grep %s -r -i --include \\*.dox \\\\\\\\toblue /home/tdreyfus/html/share/doc/SBL;" % color
        cmd += "sudo grep %s -r -i --include \\*.dox \"sbl_begin{blue}\" /home/tdreyfus/html/share/doc/SBL;" % color
        cmd += "sudo grep %s -r -i --include \\*.dox \\\\\\\\tored /home/tdreyfus/html/share/doc/SBL;" % color
        cmd += "sudo grep %s -r -i --include \\*.dox \"sbl_begin{red}\" /home/tdreyfus/html/share/doc/SBL;" % color
        
        cmd += "'"
        os.system(cmd)

    def start_production_server(self):

        cmd = ""
        
        #sys.exit("=========Disabled for now=========")
        cmd += "scp -oStrictHostKeyChecking=no -r %s/website/feeling-responsive sbl.inria.fr:\"~\";" % getenv_or_die("SBL_DIR")
        
        cmd += "ssh -t -oStrictHostKeyChecking=no sbl.inria.fr '"

        #some sleep for the process to be really killed
        cmd += "sudo killall ruby-mri; sudo sleep 10;"        
        cmd += "sudo rm -rf /srv/www/feeling-responsive /srv/www/_site;"
        cmd += "sudo mv ~/feeling-responsive /srv/www/feeling-responsive;"
        cmd += "sudo nohup /srv/www/feeling-responsive/_run_jekyll < /dev/null > ~/jekyll_out 2> ~/jekyll_err;"

        #update symbolic links
        cmd += "sudo ln -s /srv/www/bugzilla /srv/www/_site/bugzilla;"
        cmd += "sudo ln -s /srv/www/doc /srv/www/_site/doc;"
        cmd += "sudo ln -s /srv/www/demos /srv/www/_site/demos;"
        cmd += "sudo ln -s /srv/www/fig /srv/www/_site/fig;"
        cmd += "sudo ln -s /srv/www/git /srv/www/_site/git;"   
        cmd += "sudo ln -s /var/www/cgi-bin/doxysearch.cgi /srv/www/_site/doxysearch.cgi;"
        cmd += "sudo ln -s /srv/www/_site/doc/doxysearch.db /srv/www/_site/doxysearch.db;"

        cmd += "'"
        os.system(cmd)

    def start_local_server(self):
        os.chdir("%s/website/feeling-responsive" % getenv_or_die("SBL_DIR"))
        cmd = "jekyll serve --detach --config %s/website/feeling-responsive/_config.yml,%s/website/feeling-responsive/_config_dev.yml --destination /tmp/_site;" % (getenv_or_die("SBL_DIR"), getenv_or_die("SBL_DIR"))

        if os.path.isfile("/var/www/cgi-bin/doxysearch.cgi"):
            cmd += "ln -s /var/www/cgi-bin/doxysearch.cgi /tmp/_site/doxysearch.cgi;"
        else:
            print("Warning: /var/www/cgi-bin/doxysearch.cgi does not exist")
        if os.path.isdir("%s/share/doc/SBL/html/doxysearch.db" % getenv_or_die("SBL_DIR_DOC")):
            cmd += "ln -s %s/share/doc/SBL/html/doxysearch.db /tmp/_site/doxysearch.db;" % getenv_or_die("SBL_DIR_DOC")
        else:
            print("Warning:  %s/share/doc/SBL/html/doxysearch.db does not exist" % getenv_or_die("SBL_DIR_DOC"))
        print(cmd)
        os.system(cmd)


    # jekyll serve
    # fcazals   9495     1  0 10:45 pts/18   00:00:00 /usr/bin/ruby-mri /usr/local/bin/jekyll serve
    def find_pid(self):
        
        cmd = "ps -ef | grep \"jekyll serve\""
        for line in os.popen(cmd).readlines():
            line = line[:-1]                       # strip

            if not re.search("ruby-mri", line):
                continue
            print "----",line

            words = re.split("\s+", line)
            pid = int(words[1])
            print "Process id of the server: %s" % pid
            return pid
        return 0

    def exists(self):
        print "Seeking pid of the server: %s" % self.find_pid()

    def find_pid_stop_server(self):
 
        pid = self.find_pid()
        if pid>0:
            print "Killing %s" % pid
            cmd = "kill -9 %s" % pid
            os.system(cmd)

    def run(self):

        if self.options.local_server:
            if  self.options.local_server == "check-links":
                self.check_links()                

            elif  self.options.local_server == "exists":
                self.exists()
 
            elif self.options.local_server == "start":
                pid =  self.find_pid()
                if pid == 0:
                    self.start_local_server()
                else:
                    print "Process already running as %s" % pid

            elif self.options.local_server == "stop":
                self.find_pid_stop_server()

            elif self.options.local_server == "restart":
                self.find_pid_stop_server()
                self.start_local_server()
                


        if self.options.prod:
            self.start_production_server()
        if self.options.check:
            self.check_online_doc()




##================================================================================
#options

parser = OptionParser()

# fetch one file
#parser.add_option("-f", "--file", dest="filename", metavar="FILE", help="Process one file")

# actions
parser.add_option("-p", "--prod", action="store_true", dest="prod", default=False, help="Send in production")
parser.add_option("-c", dest="check", action="store_true", help="Check online documentation for unfinished works.")
parser.add_option("-C", "--color", dest="color", action="store_true", help="Use grep with color mode")

parser.add_option("-l", "--local", dest="local_server", help="Tasks on the local server: check-links | exists | start | stop | restart")



(options, args) = parser.parse_args()
proj = Project(options)
proj.run()


