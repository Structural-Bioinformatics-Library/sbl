#!/usr/bin/env python3

import SBL
import re  #regular expressions 
import sys #misc system
import os
from optparse import OptionParser
import pdb


"""SBL_VMD_plugin_maker Documentation.

    This script aims to generate automatically VMD plugins from the
    SBL applications. Given a SBL executable from Applications, and a
    configuration file listing the options of this executable, this
    script generates the Tcl directory to be added to VMD. More
    precisely, two files are generated:

    -- the pkgIndex.tcl file indicates how to setup the main procedure of the package.

    -- the other file has a name specific to the executable it
       represents and contains the VMD Gui and the call of the
       executable. 

    This second file is the main file of the plugin. To be generated,
    it requires the following information:

    -- option -A, name of the application : it allows the script to write the
       plugin directly in a directory where it will be added to the
       git repository of the SBL. Note that it requires the definition
       of the environment variable SBL_DIR

    -- option -a, short name of the application : it defines a Tcl
       namespace that will be used for grouping all VMD plugins
       corresponding to the same application (remind that one plugin
       == one executable)

    -- option -p, name of the executable without extension : it
       identifies the plugin within VMD

    -- option -o, path to the configuration file listing the options
       to be added to the Gui of the plugin; it is the same format as
       configuraiton files used for executables using the Boost
       Program Options Library, and those configuration files can be
       used as input of corresponding executable. However, there are
       three differences :

       * comment lines starting with the keyword "#hidden" correspond to
         options that will not appear in the VMD Gui but that will be
         used when running the executable.

       * comments after an option definition are used as labels for
         the corresponding option in the VMD Gui

       * when the option refers to an undefined path (file or
         directory), the option value is represented by the keyword
         "/path/"

    -- option -H, helper displayed on the VMD Gui when pressing the
       help button. 

    -- option -i, interactive mode activation : special mode allowing
       to run the executable in background when runing the plugin. In
       particular, it checks constantly updates of VMD files generated
       by the executable, and read them each time it is updated. This
       is useful when the execution of a program is not immediate but
       output may be rendered during the execution (e.g, the landscape
       explorers).


    Known bugs : in interactive mode, the tcl channel closes
    unexpectidely, making zombie process or unreachable process. In
    such a case, VMD plugin terminates unexpectidely.

    Known bugs : the order of the options in the configuration file is
    not same as the options in the VMD Gui.

    Example of run:

    sbl-vmd-plugin-maker.py -A Landscape_explorer -a Landexp -p sbl-landexp-BH-BLN -o demos/sbl-landexp-BH-BLN_config_plugin_vmd.txt -H "Exploration of the energy landscape of BLN69 using Bassins Hoping" -i

"""

class SBL_VMD_plugin_maker:

    #i################################################################################
    def __init__(self, application_name, short_application_name, program_name, options_filename, helper, interactive):

        self.application_name          = application_name
        self.short_application_name    = short_application_name
        self.program_name              = program_name
        self.program_name_formated     = program_name.replace("-", "_")
        
        #options.keys() = names, options[key][i][0] = value, options[key][i][1] = help, options[key][i][2] = type
        self.options          =  {}
        #options.keys() = names, options[key][i] = value
        self.hidden_options   =  {}
        self.parse_options(options_filename)
        self.helper           =  helper

        self.interactive = interactive


    #i################################################################################
    #Parse options from configuration file
    #i################################################################################

    def parse_options(self, options_filename):

        if not os.path.isfile(options_filename):
            return

        fp = open(options_filename, "r")
        for line in fp:
            rem_hidden = re.search(r'^\#hidden\s+(\S+)\s*=\s*(.*)\#(.*)', line)
            if rem_hidden:
                option_name = rem_hidden.group(1)
                option_value = rem_hidden.group(2)
                
                if option_name not in self.hidden_options.keys():
                    self.hidden_options[option_name] = []
                self.hidden_options[option_name].append(option_value)
            else:
                rem_option = re.search(r'\s*(\S+)\s*=\s*(.*)\#(.*)', line)
                if rem_option:
                    option_name = rem_option.group(1)
                    option_value = rem_option.group(2)
                    option_help = rem_option.group(3)
                    rem_path = re.match(r'/path/', option_value)
                    rem_bool_true = re.match(r'true', option_value)
                    rem_bool_false = re.match(r'false', option_value)
                
                    if option_name not in self.options.keys():
                        self.options[option_name] = []
                    if rem_path:
                        self.options[option_name].append(["", option_help, "file"])
                    elif rem_bool_true:
                        self.options[option_name].append([1, option_help, "bool"])
                    elif rem_bool_false:
                        self.options[option_name].append([0, option_help, "bool"])
                    else:
                        self.options[option_name].append([option_value, option_help, "other"])
        fp.close()


    def get_formated_option_name(self, option_name):
        return option_name.replace("-", "_")
    
    #i################################################################################
    #Write the header of the file
    #i################################################################################

    #Make the header of the tcl plugin
    def make_header(self, fp):

        fp.write("##vmd_install_extension %s %s \"SBL/%s/%s\"\n" % (self.program_name_formated, self.program_name_formated, self.short_application_name, self.program_name_formated))
        fp.write("##\n")
        fp.write("##This file has been automatically generated by the script sbl-vmd-plugin-maker.py\n")
        fp.write("##Use the option -DSBL_VMD_PLUGINS=ON of cmake when installing the library for an auto-install of this plugin\n")
        fp.write("##For a manual installation, copy the current directory into the target directory $VMDDIR/lib/plugins/noarch/tcl/\n")
        fp.write("##Then append the first line of this file to the end of the file  $VMDDIR/lib/.vmdrc\n")
        fp.write("##\n")
        fp.write("##Add the corresponding executable to your path is mandatory !!!\n\n")


    #i################################################################################
    #Declare all the necessary variables
    #i################################################################################

    #Open the namespace
    def __open_namespace__(self, fp):

        fp.write("##Tell Tcl that this is a package\n")
        fp.write("package provide %s 1.0\n\n" % self.program_name_formated)
        fp.write("namespace eval ::%s:: {\n" % self.short_application_name)
        fp.write("  namespace export %s\n\n" % self.program_name_formated)
                    
    #Close the namespace
    def __close_namespace__(self, fp):
        
        fp.write("}\n\n")
        
    #Declare the variables
    def __declare_variables__(self, fp):

        fp.write("  global env\n\n")
        fp.write("  global tcl_platform\n\n")

        fp.write("  #Window handles\n")
        fp.write("  variable w  ;\n\n")

        for option_name in self.options.keys() :
            for i in range(len(self.options[option_name])):
                if self.options[option_name][i][1] in "PDB entry":
                    fp.write("  variable %s_%d  [if {[molinfo top] >= 0} {molinfo top get filename}];\n" % (self.get_formated_option_name(option_name), i+1))
                else:
                    fp.write("  variable %s_%d   %s;\n" % (self.get_formated_option_name(option_name), i+1, self.options[option_name][i][0]))
            
        fp.write("  variable info      \"\";\n")
        fp.write("  variable helpmessage   \"%s\";\n\n" % self.helper)

        if self.interactive:
            fp.write("  variable refresh_rate 200;\n")
            fp.write("  variable pidc;\n")
            fp.write("  variable chan;\n\n")

    def declare_variables(self, fp):

        self.__open_namespace__(fp)
        self.__declare_variables__(fp)
        self.__close_namespace__(fp)

    #i################################################################################
    #Make the main routine, that creates the pop-up window
    #i################################################################################
        
    def __open_main_routine__(self, fp):

        fp.write("##Main routine\n")
        fp.write("##Create the window and initialize data structures\n")
        fp.write("##\n")
        fp.write("proc ::%s::%s {} {\n\n" % (self.short_application_name, self.program_name_formated))
        
    def __close_main_routine__(self, fp):

        fp.write("}\n\n")
        
    def __make_window__(self, fp):
        
        fp.write("  variable w \n\n")
        
        fp.write("  #If already initialized, just turn on\n")
        fp.write("  if { [winfo exists .%s] } {\n" % self.program_name_formated)
        fp.write("    wm deiconify $w\n")
        fp.write("    return\n")
        fp.write("  }\n\n")

        fp.write("  set w [toplevel \".%s\"]\n" % self.program_name_formated)
        fp.write("  wm title $w \"%s plugin\" \n" % self.short_application_name)
        fp.write("  wm resizable $w 0 0\n\n")

        fp.write("  ## make the menu bar\n")
        fp.write("  ##\n")
        fp.write("  frame $w.menubar -relief raised -bd 2 ;# frame for menubar\n")
        fp.write("  pack $w.menubar -padx 1 -fill x\n\n")

        fp.write("  menubutton $w.menubar.help -text Help -underline 0 -menu $w.menubar.help.menu\n\n")

        fp.write("  ## help menu\n")
        fp.write("  ##\n")
        fp.write("  menu $w.menubar.help.menu -tearoff no\n")
        fp.write(" $w.menubar.help.menu add command -label \"Help...\" -command \"vmd_open_url [string trimright [vmdinfo www] /]/plugins/%s\"\n\n" % self.program_name_formated)
        
    def __make_bool_option__(self, fp, option_name, option_help):
        
        fp.write("  frame $w.%s\n" % self.get_formated_option_name(option_name))
        fp.write("  checkbutton $w.%s.check -text \"%s\" -variable ::%s::%s -indicatoron 1\n" % (self.get_formated_option_name(option_name), option_help, self.short_application_name, self.get_formated_option_name(option_name)))
        fp.write("  entry $w.%s.entry -width 10 -bg \"white\" -textvariable ::%s::%s\n" % (self.get_formated_option_name(option_name), self.short_application_name, self.get_formated_option_name(option_name)))
        fp.write("  pack $w.%s.check -side left -anchor w\n\n" % (self.get_formated_option_name(option_name)))
        
    def __make_file_option__(self, fp, option_name, option_help):
        
        fp.write("  frame $w.%s\n" % self.get_formated_option_name(option_name))
        fp.write("  label $w.%s.label -text \"%s\"\n" % (self.get_formated_option_name(option_name), option_help))
        fp.write("  entry $w.%s.entry -width 100 -bg \"white\" -textvariable ::%s::%s\n" % (self.get_formated_option_name(option_name), self.short_application_name, self.get_formated_option_name(option_name)))
        fp.write("  button $w.%s.browse -text \"Browse\" -command {\n" % self.get_formated_option_name(option_name))
        fp.write("    set tempfile [tk_getOpenFile -filetypes { {\"All files\"            *}  } -parent . -title \"Choose file\" ]\n")
        fp.write("    if {![string equal $tempfile \"\"]} { set ::%s::%s $tempfile }\n" % (self.short_application_name, self.get_formated_option_name(option_name)))
        fp.write("  }\n")
        fp.write("  pack $w.%s.label $w.%s.entry $w.%s.browse -side left -anchor w\n\n" % (self.get_formated_option_name(option_name), self.get_formated_option_name(option_name), self.get_formated_option_name(option_name)))
                
    def __make_other_type_option__(self, fp, option_name, option_help):
        
        fp.write("  frame $w.%s\n" % self.get_formated_option_name(option_name))
        fp.write("  label $w.%s.label -text \"%s\"\n" % (self.get_formated_option_name(option_name), option_help))
        fp.write("  entry $w.%s.entry -width 10 -bg \"white\" -textvariable ::%s::%s\n" % (self.get_formated_option_name(option_name), self.short_application_name, self.get_formated_option_name(option_name)))
        fp.write("  pack $w.%s.label $w.%s.entry -side left -anchor w\n\n" % (self.get_formated_option_name(option_name), self.get_formated_option_name(option_name)))
                
    def __make_option__(self, fp, option_name, option_help, option_type):
        
        if option_type in "file":
            self.__make_file_option__(fp, option_name, option_help)
        elif option_type in  "bool":
            self.__make_bool_option__(fp, option_name, option_help)
        else:
            self.__make_other_type_option__(fp, option_name, option_help)
        
    def __make_other_options__(self, fp):
        
        fp.write("  frame $w.otheroptions\n")
        fp.write("  label $w.otheroptions.label -text \"Additional options\"\n")
        fp.write("  entry $w.otheroptions.entry -width 50 -bg \"white\" -textvariable ::%s::otheroptions\n" % self.short_application_name)
        fp.write("  pack $w.otheroptions.label $w.otheroptions.entry -side left -anchor w\n\n")
        if self.interactive:
            fp.write("  frame $w.refresh_rate\n")
            fp.write("  label $w.refresh_rate.label -text \"Refresh rate (high numbers for low refresh but less consuming job)\"\n")
            fp.write("  entry $w.refresh_rate.entry -width 10 -bg \"white\" -textvariable ::%s::refresh_rate\n" % self.short_application_name)
            fp.write("  pack $w.refresh_rate.label $w.refresh_rate.entry -side left -anchor w\n\n")
                
                        
    def __make_run_option__(self, fp):
        
        fp.write("   ##Run calculation\n")
        fp.write("   ##\n")
        fp.write("   frame $w.run\n")
        fp.write("   button $w.run.button -text \"Run calculation\" -command ::%s::run_%s\n" % (self.short_application_name, self.program_name_formated))
        if self.interactive:
            fp.write("   frame $w.stop\n")
            fp.write("   button $w.stop.button -text \"Stop\" -command ::%s::stop\n" % (self.short_application_name))
            fp.write("   pack $w.run.button $w.stop.button -anchor c\n\n")
        else:
            fp.write("   pack $w.run.button -anchor c\n\n")
        
    def __make_helper_option__(self, fp):
        
        fp.write("  ##Help\n")
        fp.write("  ##\n")
        fp.write("  frame $w.info\n")
        fp.write("  button $w.info.aboutbutton -text \"About\" -command {tk_messageBox -title \"About the SBL\" -message \"Copyright INRIA - ABS Info: http://sbl.inria.fr\" -type ok}\n")
        fp.write("  button $w.info.helpbutton -text \"Help\" -command {tk_messageBox -title \"%s help\" -message \"$::%s::helpmessage\" -type ok}\n" % (self.program_name_formated, self.short_application_name))
        fp.write("   pack $w.info.helpbutton -side left\n")
        fp.write("   pack $w.info.aboutbutton -side right\n\n")
        
    def __pack_options__(self, fp):
        
        fp.write("  ##pack up the main frame\n")
        fp.write("  ##\n")
        fp.write("  pack")
        for option_name in self.options.keys():
            for i in range(len(self.options[option_name])):
                fp.write(" $w.%s_%d" % (self.get_formated_option_name(option_name), i+1))
        if self.interactive:
            fp.write(" $w.otheroptions $w.refresh_rate $w.run $w.stop $w.info -side top -fill x -anchor w\n\n")
        else:
            fp.write(" $w.otheroptions $w.run $w.info -side top -fill x -anchor w\n\n")
                            
    #Main routine, create the window and initialize data structures
    def make_main_routine(self, fp):
        
        self.__open_main_routine__(fp)
        
        self.__make_window__(fp)

        for option_name in self.options.keys():
            for i in range(len(self.options[option_name])):
                self.__make_option__(fp, "%s_%d" % (option_name, i+1), self.options[option_name][i][1], self.options[option_name][i][2])
        self.__make_other_options__(fp)
        self.__make_run_option__(fp)
        self.__make_helper_option__(fp)

        self.__pack_options__(fp)
        
        self.__close_main_routine__(fp)

    #i################################################################################
    #Make the function for running the program
    #i################################################################################

    def __open_run_function__(self, fp):

        fp.write("##Run function\n")
        fp.write("##\n")
        fp.write("proc ::%s::run_%s {} {\n" % (self.short_application_name, self.program_name_formated))
        
    def __close_run_function__(self, fp):

        fp.write("}\n\n")

    def __make_command_line__(self, fp):

        fp.write("  set commandline \"%s.exe -v1 -l -d /tmp $::%s::otheroptions\"\n" % (self.program_name, self.short_application_name))
        for option_name in self.options.keys():
            for i in range(len(self.options[option_name])):
                if self.options[option_name][i][2] not in "bool":
                    fp.write(" if {[string compare $::%s::%s_%d \"\"] != 0} {set commandline \"$commandline --%s $::%s::%s_%d\"}\n" % (self.short_application_name, self.get_formated_option_name(option_name), i+1, option_name, self.short_application_name, self.get_formated_option_name(option_name), i+1))
        for option_name in self.hidden_options.keys():
            for i in range(len(self.hidden_options[option_name])):
                fp.write("  set commandline \"$commandline --%s %s\"\n" % (option_name, self.hidden_options[option_name][i]))
        fp.write("\n")
        
        for option_name in self.options.keys():
            for i in range(len(self.options[option_name])):
                if self.options[option_name][i][2] in "bool":
                    fp.write("  if {$::%s::%s_%d == 1} {set commandline \"$commandline --%s\"}\n" % (self.short_application_name, self.get_formated_option_name(option_name), i+1, option_name))

        fp.write("\n")   

    def __make_interactive__(self, fp):
        
        fp.write(" proc ::bgexec {callback args} {\n")
        fp.write("    set ::Landexp::chan [open \"| $args\" r]\n")
        fp.write("    fconfigure $::Landexp::chan -blocking false\n")
        fp.write("    set ::Landexp::pidc [pid $::Landexp::chan]\n")
        fp.write("    set pspid [exec ps -fp $::Landexp::pidc]\n")
        fp.write("    set terminated [string match *defunct* $pspid]\n\n")
        
        fp.write("    while {!$terminated} {\n")
        fp.write("        if {[catch {set pspid [exec ps -fp $::Landexp::pidc]}] } {\n")
        fp.write("            set terminated 1\n")
        fp.write("            continue\n")
        fp.write("        } else {\n")
        fp.write("             set terminated [string match *defunct* $pspid]\n")
        fp.write("        }\n")
        fp.write("        $callback\n")
	fp.write("        for { set i 0 } { $i < $::Landexp::refresh_rate } { incr i 1 } {eval \"display update ui\"}\n")
        fp.write("        eval \"display update\"\n")
        fp.write("        eval \"display update ui\"\n")
        fp.write("    }\n\n")

        fp.write("    puts \"Job terminated !\"\n")
        fp.write("    $::Landexp::stop\n")
        fp.write("    return\n")
        fp.write(" }\n\n")
        
        fp.write(" proc ::job_done {} {\n")
        fp.write("     if {[catch {set vmd_files [glob -directory /tmp %s*.vmd]}]} {\n" % self.program_name)
        fp.write("     } else {\n")
        fp.write("         foreach vmd_file $vmd_files {\n")
        fp.write("             catch {\n")
        fp.write(" 	           set dataFile [open $vmd_file r]\n")
        fp.write(" 	           while {! [eof $dataFile] } {\n")
        fp.write(" 	               gets $dataFile curLine\n")
        fp.write(" 	               eval $curLine\n")
        fp.write(" 	           }\n")
        fp.write(" 	       }\n")
        fp.write(" 	   }\n")
        fp.write("     }\n")
        fp.write("     if {[catch {set log_files [glob -directory /tmp %s*log.txt]}]} {\n" % self.program_name)
        fp.write("     } else {\n")
        fp.write("         foreach log_file $log_files {\n")
        fp.write("             catch {\n")
        fp.write(" 	           set logFile [open $log_file r]\n")
        fp.write(" 	           set lastLine \"None\"\n")
        fp.write(" 	           set beforeLastLine \"None\"\n")
        fp.write(" 	           while {! [eof $logFile] } {\n")
        fp.write(" 	               set beforeLastLine $lastLine\n")
        fp.write(" 	               gets $logFile lastLine\n")
        fp.write(" 	           }\n")
        fp.write(" 	        puts $beforeLastLine\n")
        fp.write(" 	       }\n")
        fp.write(" 	   }\n")
        fp.write("     }\n")
        fp.write("     return\n")
        fp.write(" }\n")

        fp.write(" proc ::Landexp::stop {} {\n")
        fp.write(" catch { [exec kill $::Landexp::pidc] }\n")
        fp.write(" set end 0\n")
        fp.write(" after 100 set end 1\n")
        fp.write(" vwait end\n")
        fp.write(" catch { [chan close $::Landexp::chan] }\n")
        fp.write(" return\n")
        fp.write(" }\n")

    def __run_command_line__(self, fp):

        fp.write("    if {[catch {set files [glob -directory /tmp %s*]}]} {\n" % self.program_name)
        fp.write("    } else {\n")
        fp.write("        file delete {*}[glob -nocomplain -directory /tmp %s*]\n" % self.program_name)
        fp.write("    }\n\n")
        
        fp.write("  puts \"Running $commandline\"\n")
        #Add option interactive that checks for new VMD files and load them
        if self.interactive:
            fp.write("  if {[string match \"windows\" $::tcl_platform(platform)]} {set error [catch { exec [eval $commandline] &}]} else {set error [catch { ::bgexec job_done  /bin/bash -c $commandline }]}\n")
        else:
            fp.write("  if {[string match \"windows\" $::tcl_platform(platform)]} {set error [catch { exec [eval $commandline]}]} else {set error [catch { exec /bin/bash -c $commandline}]}\n")
        #fp.write("  if {$error != 0} {tk_messageBox -title \"%s - Error\" -message \"Error while running $commandline\" -type ok -icon error ; return}\n" % self.program_name_formated)

    def __load_VMD_files__(self, fp):
        
        #If not loaded, load the PDB file in VMD
        for option_name in self.options.keys() :
            for i in range(len(self.options[option_name])):
                if self.options[option_name][i][1] in "PDB entry":
                    fp.write("  if {[molinfo top] < 0 || [string compare [molinfo top get filename] $::%s::%s_%d] != 0} {mol new $::%s::%s_%d};\n" % (self.short_application_name, self.get_formated_option_name(option_name), i+1, self.short_application_name, self.get_formated_option_name(option_name), i+1))
        
        fp.write("  set vmd_files [glob -directory /tmp %s*.vmd]\n" % (self.program_name))
        fp.write("  foreach vmd_file $vmd_files {\n")
        fp.write("    set dataFile [open $vmd_file r]\n")
        fp.write("    while {! [eof $dataFile] } {\n")
        fp.write("      gets $dataFile curLine\n")
        fp.write("      eval $curLine\n")
        fp.write("    }\n")
        fp.write("  }\n\n")
                
    def make_run_function(self, fp):

        self.__open_run_function__(fp)
        self.__make_command_line__(fp)
        self.__run_command_line__(fp)
        if not self.interactive:
            self.__load_VMD_files__(fp)
        self.__close_run_function__(fp)
          
#i################################################################################
#Main method building the directory, the files and the archive
#i################################################################################
                
    def __make_plugin_file__(self):

        fp = open("%s/Applications/%s/plugins/vmd/%s1.0/%s.tcl" % (SBL.get_env_or_die("SBL_DIR"), self.application_name, self.program_name_formated, self.program_name_formated), "w")
        self.make_header(fp)
        self.declare_variables(fp)
        self.make_main_routine(fp)
        if self.interactive:
            self.__make_interactive__(fp)
        self.make_run_function(fp)
        
        fp.write("proc %s {} {\n" % self.program_name_formated)
        fp.write("  namespace eval ::%s {\n" % self.short_application_name)
	fp.write("    %s\n" % self.program_name_formated)
        fp.write("    return $w\n")
        fp.write("  }\n")
        fp.write("}\n\n")

        fp.close()
                
    def __make_package_index_file__(self):

        fp = open("%s/Applications/%s/plugins/vmd/%s1.0/pkgIndex.tcl" % (SBL.get_env_or_die("SBL_DIR"), self.application_name, self.program_name_formated), "w")
        fp.write("##vmd_install_extension %s %s \"SBL/%s/%s\"\n" % (self.program_name_formated, self.program_name_formated, self.short_application_name, self.program_name_formated))
        fp.write("package ifneeded %s 1.0 [list tclPkgSetup $dir %s 1.0 {{%s.tcl source %s}}]\n" % (self.program_name_formated, self.program_name_formated, self.program_name_formated, self.program_name_formated))
        fp.close()
                
    def __make_plugin_directory__(self):

        os.system("rm -rf %s/Applications/%s/plugins/vmd/%s1.0" % (SBL.get_env_or_die("SBL_DIR"), self.application_name, self.program_name_formated))
        os.system("mkdir %s/Applications/%s/plugins/vmd/%s1.0" % (SBL.get_env_or_die("SBL_DIR"), self.application_name, self.program_name_formated))
                
    def make_plugin(self):

        self.__make_plugin_directory__()
        self.__make_package_index_file__()
        self.__make_plugin_file__()

        os.system("rm -rf %s/Applications/%s/plugins/vmd/%s1.0.tgz" % (SBL.get_env_or_die("SBL_DIR"), self.application_name, self.program_name_formated))
        os.chdir("%s/Applications/%s/plugins/vmd" % (SBL.get_env_or_die("SBL_DIR"), self.application_name))
        os.system("tar -czf %s1.0.tgz %s1.0" % (self.program_name_formated, self.program_name_formated))
        

# main
#i################################################################################
parser = OptionParser()

parser.add_option("-A", dest="application_name", help="Long name of the application")
parser.add_option("-a", dest="short_application_name", help="Short name of the application")
parser.add_option("-p", dest="program_name", help="Name of the program")

parser.add_option("-o", dest="options", default = "", help="Configuration file listing main options of the program")

parser.add_option("-i", dest="interactive", action="store_true", help="Run the executable in an interactive way, meaning that VMD will check regularly output of the executable while running")

parser.add_option("-H", dest="helper", default = "", help="Helper for the plugin")

(options, args) = parser.parse_args()

plugin_maker = SBL_VMD_plugin_maker(options.application_name, options.short_application_name, options.program_name, options.options, options.helper, options.interactive)

plugin_maker.make_plugin()

