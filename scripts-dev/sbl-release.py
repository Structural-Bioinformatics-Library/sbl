#!/usr/bin/python

import re  #regular expressions 
import sys #misc system
import os
from optparse import OptionParser
import pdb
import getpass
import platform
import shutil
import py_compile
py_compile.compile("%s/sbl-doc-manager.py" % os.path.dirname(os.path.abspath(__file__)), "/tmp/sbl_doc_manager.pyc")
import imp
sbl_doc_manager = imp.load_compiled("sbl_doc_manager", "/tmp/sbl_doc_manager.pyc")

"""This script updates the online library by performing a major release
(adding a new group of applications), a minor release (adding new
packages) or a patch (modifying the current version). The different updates are :

-- the source code, i.e the online git repository,

-- the static executables and library archives,

-- the documentation.

Note that the web-site it-self is not updated by this manipulation
since it should be more static than the library it-self. Note also
that the compilation of executables and archives being heavy, an
option -L can skip their compilation.

This script works as follows:

-- 1) make a new local git repository to have a clean version. It will
   have the master and develop branches.

-- 2) if it is a patch, just update all existing files in the master
   branch from the develop branch; if it is a release, an input file
   has to list all new packages to add from the develop branch to the
   master branch

-- 3) if not lazy mode, compile the whole
   library in static mode. Check that there is no error, build the archives and renice the workflows.

-- 4) check that the documentation has no unfinished work and that is clean (check option of sbl_doc_manager and no warning on documentation compilation)

-- 5) If no error until now, push the master branch online, push the
   documentation online and push (if any) the executables and archives
   online.

Note that the version number of the library is automatically
incremented at each release or patch. The option -n specifies that
this number should not be incremented and will act exactly as it was
the current version number.

"""

#example of run: ./sbl-release.py --print -M <path/to/file> , will just compute the dependencies and print the commands for a new release

#example of run: ./sbl-release.py -M <path/to/file> -v, will compute the dependencies of applications listed in input file and run the new release

#example of run: ./sbl-release.py -m <path/to/file> -v, will add the new packages listed in input file to the release

#example of run: ./sbl-release.py -p -v, will update all the base files and existing packages


class New_release_maker:

    def __init__(self, options):

        self.printing     = options.printing 
        self.verbose      = options.verbose
        self.directory    = options.directory

        self.mode     = ''
        self.filename = None
        if options.Major:
            self.mode = 'M'
            self.filename = options.Major
        elif options.minor:
            self.mode = 'm'
            self.filename = options.minor
        elif options.patch:
            self.mode = 'p'
          
        
        self.sbl_release_dir_root = self.directory + "/sbl_release"  
        self.sbl_dir_git          = self.sbl_release_dir_root + "/git" 
        self.sbl_dir_build        = self.sbl_release_dir_root + "/build" 
        self.sbl_dir_doc          = self.sbl_release_dir_root + "/doc"  
        self.sbl_dir              = self.sbl_dir_git + "/sbl"       

        self.lazy         = options.lazy
        self.force        = options.force 
        self.no_increment = options.no_increment
        self.skip_doc    = options.skip_doc
        self.skip_clone   = options.skip_clone
        self.skip_push    = options.skip_push
        self.just_push    = options.just_push
        
        if options.login:
            self.login       = options.login
        else:
            self.login       = getpass.getuser()
                    
    def execute(self, cmd):
        if not self.printing:
            if self.verbose:
                print cmd
            os.system(cmd)
        else:
            print cmd
            
    def get_sbl_dir(self):
        return self.sbl_dir
    
    """
    1) Create a new local git repository that is totally clean.
    """

    def __create_local_architecture__(self):

        shutil.rmtree(self.sbl_release_dir_root, True)
        os.mkdir(self.sbl_release_dir_root)
        os.mkdir(self.sbl_dir_git)
        os.mkdir(self.sbl_dir_build)
        os.mkdir(self.sbl_dir_doc)
        
    def pull_local_repository(self):
                
        os.chdir(self.sbl_dir)
        
        cmd = "git checkout develop"
        self.execute(cmd)
        
        cmd = "git pull"
        self.execute(cmd)
        
        cmd = "git checkout master"
        self.execute(cmd)
        
    def create_local_repository(self):
        
        self.__create_local_architecture__()
        
        os.chdir(self.sbl_dir_git)
        
        cmd = "git clone git+ssh://%s@scm.gforge.inria.fr/gitroot/sbl/sbl.git" % self.login
        self.execute(cmd)
        
        os.chdir(self.sbl_dir)
        
        cmd = "git checkout --track origin/develop"
        self.execute(cmd)   
        
        cmd = "git checkout master"
        self.execute(cmd)

        cmd = "git remote add sbl.inria.fr ssh+git://%s@sbl.inria.fr/git/sbl.git" % self.login
        self.execute(cmd)
            
    """
    2) Update Master branch.
    """

    #Returns the list of files and directories to update that are not packages.
    def __get_base_update__(self):
        items = []
        items.append("python")
        items.append("doc")
        items.append("scripts")
        items.append("cmake")
        items.append("CMakeLists.txt")
        items.append("SBLConfig.cmake")
        items.append("LICENSE.txt")
        items.append("README.txt")
        items.append("VERSION")
        return items

    #Returns the list of packages to update in the master.
    def __get_all_current_packages__(self):
        
        packages = []

        for d in os.listdir(self.sbl_dir + "/Applications"):
            if os.path.isdir(self.sbl_dir + "/Applications/" + d):
                packages.append("Applications/%s" % d)
        for d in os.listdir(self.sbl_dir + "/Core"):
            if os.path.isdir(self.sbl_dir + "/Core/" + d):
                packages.append("Core/%s" % d)
        for d in os.listdir(self.sbl_dir + "/Models"):
            if os.path.isdir(self.sbl_dir + "/Models/" + d):
                packages.append("Models/%s" % d)
        for d in os.listdir(self.sbl_dir + "/Third_party_libraries"):
            if os.path.isdir(self.sbl_dir + "/Third_party_libraries/" + d):
                packages.append("Third_party_libraries/%s" % d)
        
        return packages

    #Returns the path to a package from the SBL root dir.
    def __get_relative_path__(self, package):
        
        path = ""    
        if os.path.isdir("%s/Applications/%s" % (self.sbl_dir, package)):
            path = "Applications/%s" % package
        if os.path.isdir("%s/Core/%s" % (self.sbl_dir, package)):
            path = "Core/%s" % package
        if os.path.isdir("%s/Models/%s" % (self.sbl_dir, package)):
            path = "Models/%s" % package
        if os.path.isdir("%s/Third_party_libraries/%s" % (self.sbl_dir, package)):
            path = "Third_party_libraries/%s" % package

        return path

    #Returns the list of path to packages from the SBL root dir.
    def __get_relative_packages__(self, packages):
        relative_packages = []
        for package in packages:
            relative_packages.append(self.__get_relative_path__(package))
        return sorted(set(relative_packages))

    #Returns the list of dependencies of a given package.
    def __get_dependencies__(self, package):
        dependencies = []
        
        if os.path.isfile("%s/%s/dependencies.txt" % (self.sbl_dir, package)):
            if self.verbose:
                print "Looking for  dependencies of %s..." % package
            dependencies_file = open("%s/%s/dependencies.txt" % (self.sbl_dir, package), 'r')              
            for line in dependencies_file:
                rem_core   = re.search(r'(Core/.+)$', line)
                rem_models = re.search(r'(Models/.+)$', line)
                if rem_core:
                    dependencies.append(rem_core.group(1))
                elif rem_models:
                    dependencies.append(rem_models.group(1))
                    
        return sorted(set(dependencies))
        
    def get_version_number(self):

        first  = 0
        second = 0
        third  = 0
        if os.path.isfile("%s/VERSION" % self.sbl_dir):
            fp = open("%s/VERSION" % self.sbl_dir, "r")
            for line in fp:
                rem_version = re.search(r'(\d+)\.(\d+)\.(\d+)', line)
                if rem_version:
                    first  = int(rem_version.group(1))
                    second = int(rem_version.group(2))
                    third  = int(rem_version.group(3))
            fp.close()
            
        return "%d.%d.%d" % (first, second, third)
        
    def __make_new_version_number__(self, mode):

        first  = 0
        second = 0
        third  = 0
        if os.path.isfile("%s/VERSION" % self.sbl_dir):
            fp = open("%s/VERSION" % self.sbl_dir, "r")
            for line in fp:
                rem_version = re.search(r'(\d+)\.(\d+)\.(\d+)', line)
                if rem_version:
                    first  = int(rem_version.group(1))
                    second = int(rem_version.group(2))
                    third  = int(rem_version.group(3))
            fp.close()

        if not self.no_increment:
            if mode is 'M':
                first = first + 1
                second = 0
                third = 0
            elif mode is 'm':
                second = second + 1
                third = 0
            elif mode is 'p':
                third = third + 1
            else:
                sys.exit("Error: unknown mode parsed when creating the version number")

        version_number = "%d.%d.%d" % (first, second, third)
        
        if not self.no_increment:
            fp = open("%s/VERSION" % self.sbl_dir, "w")
            fp.write("%s\n" % version_number)
            fp.close()

        return version_number
        
    def __prepare_patch__(self):

        version = self.__make_new_version_number__('p')
        packages = self.__get_base_update__()
        packages.extend(self.__get_all_current_packages__())

        return [version, sorted(set(packages))]
        
    def __prepare_release__(self):

        version = self.__make_new_version_number__(self.mode)

        #Add packages listed in the input file
        packages = []
        if not self.filename:
            sys.exit("Error: you have to provide a file listing the packages to add")

        fp = open(self.filename, 'r')
        for line in fp:
            rem_package = re.search(r'(.*)\s*\n?', line)
            if rem_package:
                packages.append(rem_package.group(1))
            else:
                print("Warning: this line does not match standard package name: %s" % line)
        fp.close()
        packages = self.__get_relative_packages__(packages)

        #Get dependencies of Application packages
        for package in packages:
            if "Applications/" in package:
                packages.extend(self.__get_dependencies__(package))


        if self.verbose:
            print("All this packages will be added / updated: ", packages)
        
        #Add base updates
        packages.extend(self.__get_base_update__())
        packages.extend(self.__get_all_current_packages__())

        #Sort them to be unique
        return [version, sorted(set(packages))]

        
    def make_local_update(self):
        
        os.chdir(self.sbl_dir)

        if self.mode == 'p':
            data = self.__prepare_patch__()
        else:
            data = self.__prepare_release__()

        for package in data[1]:
            self.execute("rm -rf %s" % package)
            self.execute("git checkout develop %s" % package)
            self.execute("git add %s" % package)

        return data[0]
        
    """
    3) Build and check executables
    """
    
    def __make_workflow__(self, application, executable):

        #Find the corresponding dot file in the doc
        dotfile = ""
        re_dot = re.compile(r'.*\.dot')
        figpath = self.sbl_dir + "/Applications/" + application + "/doc/SBL/" + application + "/fig"
        for fig in os.listdir(figpath):
            if os.path.isfile(figpath + "/" + fig):
                if re_dot.match(fig):
                    dotfile = figpath + "/" + fig
                    break

        #Find the input executable path.
        exefile = self.sbl_dir_build + "/Applications/" + application + "/src/" + application + "/" + executable

        #Build the dot file and find its name
        self.execute(exefile + " --workflow")
        newdotfile = ""
        for fig in os.listdir(self.sbl_dir_build):
            if os.path.isfile(self.sbl_dir_build + "/" + fig):
                if re_dot.match(fig):
                    newdotfile = fig
                    break
        
        #Move it to the documentation
        shutil.copy(newdotfile, dotfile)    

    
    def __make_application_archives__(self):

        if not os.path.isdir(self.sbl_dir_build + "/built_applications"):
            os.mkdir(self.sbl_dir_build + "/built_applications")
        for f in os.listdir(self.sbl_dir_build + "/Applications"):
            if os.path.isdir(self.sbl_dir_build + "/Applications/" + f):
                executables = []
                path = self.sbl_dir_build + "/Applications/" + f + "/src/" + f
                print(path)
                for exe in os.listdir(path):
                    if os.path.isfile(path + "/" + exe):
                        if ".exe" in exe and "sbl-" in exe:
                            executables.append(exe)

                if len(executables) == 0:
                    continue


                self.__make_workflow__(f, executables[0])
                
                
                #find common prefix of executables
                common_prefix = ""
                for i in range(len(executables[0])):
                    letter = executables[0][i]
                    same = True
                    for j in range(len(executables)):
                        if letter != executables[j][i]:
                            same = False
                            break
                    if same:
                        common_prefix += letter
                    else:
                        break

                re_ext = re.compile(r'(.+)\.exe')
                rem_ext = re_ext.match(common_prefix)
                if rem_ext:
                    common_prefix = rem_ext.group(1) + "-"
                else:
                    index = common_prefix.rfind('-')
                    if index + 1 < len(common_prefix):
                        common_prefix = common_prefix[:index + 1]

                platform = ""
                if "linux" in sys.platform:
                    platform = "linux-64"
                elif "darwin" in sys.platform:
                    platform = "macos"

                if not os.path.isdir(self.sbl_dir_build + "/built_applications/" + common_prefix + platform):
                    os.mkdir(self.sbl_dir_build + "/built_applications/" + common_prefix + platform)
                    os.mkdir(self.sbl_dir_build + "/built_applications/" + common_prefix + platform + "/bin")
                    
                for exe in executables:
                    shutil.move(path + "/" + exe, self.sbl_dir_build + "/built_applications/" + common_prefix + platform + "/bin")
                os.chdir(self.sbl_dir_build + "/built_applications/")
                self.execute("tar -czf " + common_prefix + platform + ".tgz " + common_prefix + platform)            
                os.chdir(self.sbl_dir_build)
                
        

    def compile_executables(self, version):
        
        os.chdir(self.sbl_dir_build)
        
        #Prepare with CMake
        cmd = "cmake %s -DSBL_APPLICATIONS=ON -DBUILD_STATIC_SBL=ON 2> sbl_cmake_error.txt" % self.sbl_dir
        self.execute(cmd)

        #Check for errors in CMake
        errors = []

        fp = open("sbl_cmake_error.txt", 'r')
        for line in fp:
            if "error" in line or "Error" in line:
                errors.append(line)
        fp.close()

        if len(errors) > 0:
            print("Error : compilation failed. Found %d errors in CMake" % len(errors))
        for errors in errors:
            print(errors)

        if len(errors) > 0:
            return False
        
        #Compile
        self.execute("make 2> sbl_make_error.txt")

        errors = []

        #Check for errors in compilation 
        fp = open("sbl_make_error.txt", 'r')
        for line in fp:
            if "error" in line or "Error" in line:
                errors.append(line)
        fp.close()

        if len(errors) > 0:
            print("Error : compilation failed. Found %d errors" % len(errors))
        for errors in errors:
            print(errors)

        if len(errors) > 0:
            return False

        self.__make_application_archives__()
        

    """
    4) Check documentation
    """

    def __make_documentation__(self):

        options.browser = "NULL"
        options.package_doc = False
        options.internal_docs = False
        options.directory_output = self.sbl_dir_doc
        options.sbl = self.sbl_dir
        options.cleaning = False
        options.Bibtex = False
        options.Macros = False
        options.Check = False
        options.server_based_search = "http://sbl.inria.fr"
        
        manager = sbl_doc_manager.SBL_package_doc_manager(options)
        manager.run()

    def __check_documentation_warnings__(self):
        
        warnings = []

        fp = open(self.sbl_dir_doc + "/share/doc/SBL/doxy.err", 'r')
        for line in fp:
            if "warning" in line or "Warning" in line:
                warnings.append(line)
        fp.close()

        return warnings

    def __check_unfinished_documentation__(self):

        options.browser = "NULL"
        options.package_doc = False
        options.internal_docs = False
        options.directory_output = self.sbl_dir_doc
        options.sbl = self.sbl_dir
        options.cleaning = True
        options.Bibtex = False
        options.Macros = False
        options.Check = True
        options.server_based_search = "http://sbl.inria.fr"
        
        manager = sbl_doc_manager.SBL_package_doc_manager(options)
        manager.run()

        warnings = []
        
        fp = open(self.sbl_dir_doc + "/sbl_check_doc.txt", 'r')
        for line in fp:
            warnings.append(line)
        fp.close()

        return warnings



    def process_documentation(self):

        self.__make_documentation__()
        warnings = self.__check_documentation_warnings__()
        warnings.extend(self.__check_unfinished_documentation__())

        if len(warnings) > 0:
            print("Warning : documentation is not cleaned. Found %d warnings and unfinished works" % len(warnings))
        for warning in warnings:
            print(warning)

        return len(warnings) == 0
    
        
    """
    5) If no error, push everything
    """

    def push_release(self, version):
        
        os.chdir(self.sbl_dir)
        
        
        #Push the git repository
        if self.mode is 'M':
            self.execute("git commit -m \"major release %s\" -a" % version)
        elif self.mode is 'm':
            self.execute("git commit -m \"minor release %s\" -a" % version)
        elif self.mode is 'p':
            self.execute("git commit -m \"patch %s\" -a" % version)
        #Update the online repository
        self.execute("git push sbl.inria.fr master")
        #Update the private repository
        self.execute("git push origin master")

        #Keep back changes from master (the version number and the workflows on the documentation)
        self.execute("git checkout develop")
        self.execute("git checkout master VERSION")
        self.execute("git checkout master Applications/*/doc/SBL/*/fig/*.dot")
        self.execute("git push origin develop")
        self.execute("git checkout master")

        if not self.skip_doc:
            #Before pushing the documentation, add a warning on the online
            #documentation that it will change
            self.execute("ssh -t -oStrictHostKeyChecking=no sbl.inria.fr 'rm -rf ~/html;mkdir ~/html'")

            fp = open("sbl_warning_doc.css", "w")
            fp.write("div#titlearea:before {\n")
            fp.write("content: \"Ongoing update of the web site: visit back in 15'\";\n")
            fp.write("font-size: 150%;\n")
            fp.write("margin: 10px 10px;\n")
            fp.write("color: #FF101B;\n")
            fp.write("}\n")
            fp.close()
        
            self.execute("scp -oStrictHostKeyChecking=no sbl_warning_doc.css sbl.inria.fr:\"~/html\"")
            self.execute("ssh -t -oStrictHostKeyChecking=no sbl.inria.fr 'sudo cat ~/html/sbl_warning_doc.css >> /srv/www/git/html/share/doc/SBL/html/doxygen.css'")
            os.remove("sbl_warning_doc.css")
        
            #Push the documentation
            self.execute("scp -oStrictHostKeyChecking=no -r %s/include sbl.inria.fr:\"~/html/include\"" % self.sbl_dir_doc)
            self.execute("scp -oStrictHostKeyChecking=no -r %s/lib sbl.inria.fr:\"~/html/lib\"" % self.sbl_dir_doc)
            self.execute("scp -oStrictHostKeyChecking=no -r %s/share sbl.inria.fr:\"~/html/share\"" % self.sbl_dir_doc)
            self.execute("ssh -t -oStrictHostKeyChecking=no sbl.inria.fr 'sudo rm -rf /srv/www/git/html;'")
            self.execute("ssh -t -oStrictHostKeyChecking=no sbl.inria.fr 'sudo mv ~/html /srv/www/git/html'")
            self.execute("ssh -t -oStrictHostKeyChecking=no sbl.inria.fr 'sudo rm -rf doxysearch.db; sudo /root/doxygen/build/bin/doxyindexer /srv/www/git/html/share/doc/SBL/searchdata.xml; sudo mv doxysearch.db /srv/www/git/html/share/doc/SBL/html'")
        
        #Build the archives and push them
        os.chdir(self.sbl_dir_git)
        self.execute("tar -czf sbl-%s.tgz sbl --exclude='sbl/.git'" % version)
        self.execute("zip -r sbl-%s.zip sbl -x 'sbl/.git/*'" % version)
        os.chdir(self.sbl_dir_build)

        if os.path.isfile(self.sbl_dir_build + "/sbl-%s.tgz" % version):
            os.remove(self.sbl_dir_build + "/sbl-%s.tgz" % version)
        if os.path.isfile(self.sbl_dir_build + "/sbl-%s.zip" % version):
            os.remove(self.sbl_dir_build + "/sbl-%s.zip" % version) 
        shutil.move(self.sbl_dir_git + "/sbl-%s.tgz" % version, self.sbl_dir_build)  
        shutil.move(self.sbl_dir_git + "/sbl-%s.zip" % version, self.sbl_dir_build)
        
        self.execute("ssh -t -oStrictHostKeyChecking=no sbl.inria.fr 'sudo rm -rf ~/archives; mkdir -p ~/archives/snapshots; mkdir -p ~/archives/applications'")
        self.execute("scp -oStrictHostKeyChecking=no -r %s/sbl-%s.tgz sbl.inria.fr:\"~/archives/snapshots/sbl-%s.tgz\"" % (self.sbl_dir_build, version, version))
        self.execute("scp -oStrictHostKeyChecking=no -r %s/sbl-%s.zip sbl.inria.fr:\"~/archives/snapshots/sbl-%s.zip\"" % (self.sbl_dir_build, version, version))
        self.execute("ssh -t -oStrictHostKeyChecking=no sbl.inria.fr 'sudo cp ~/archives/snapshots/* /srv/www/_site/downloads; sudo mv ~/archives/snapshots/* /srv/www/archives/snapshots'")
       
        #If not lazy, update the archives on the website
        if not self.lazy:
            for f in os.listdir(self.sbl_dir_build + "/built_applications"):
                if os.path.isfile(self.sbl_dir_build + "/built_applications/" + f):
                    self.execute("scp -oStrictHostKeyChecking=no -r %s/built_applications/%s sbl.inria.fr:\"~/archives/applications\"" % (self.sbl_dir_build, f))
            self.execute("ssh -t -oStrictHostKeyChecking=no sbl.inria.fr 'sudo cp ~/archives/applications/* /srv/www/_site/applications; sudo mv ~/archives/applications/* /srv/www/archives/applications'")
        
            
        
    """
    Main call
    """

    def __stop_release__(self, message):
        
        sys.exit(message)

    def run(self):

        if not self.just_push:

            if self.skip_clone:
                self.pull_local_repository()
            else:
                self.create_local_repository()
                
            version = self.make_local_update()

            welldone = True
            
            if not self.lazy:
                
                welldone = self.compile_executables(version)
                                
                if not self.force and not welldone:
                    self.__stop_release__("Error while compiling, stop the release.")

            if not self.skip_doc:
                welldone = self.process_documentation()
            
                if not welldone:
                    self.__stop_release__("Documentation was not clean, stop the release.")


        if not self.skip_push:
            if self.just_push:
                version = self.get_version_number();
            self.push_release(version)       

        
# main
#i################################################################################

parser = OptionParser()
parser.add_option("--print", dest="printing", action="store_true", help="Just print the commands")
parser.add_option("-M", dest="Major", type="string", help="Run a major release (if a file is given, includes only the applications in the file)")
parser.add_option("-m", dest="minor", type="string", help="Add new packages listed in the input file to the minor release")
parser.add_option("-p", dest="patch", action="store_true", help="Update all files in the master branch with no new package")
parser.add_option("-n", dest="no_increment", action="store_true", help="Do not increment the version number")
parser.add_option("-f", dest="force", action="store_true", help="Ignore errors and warnings during compilation")
parser.add_option("-L", dest="lazy", action="store_true", help="Do not compile executables and do not update archives")
parser.add_option("-l", dest="login", type="string", help="Specify the user login for the Inria GForge repository (if not, shell login will be used)")
parser.add_option("-v", dest="verbose", action="store_true", help="Each command is also printed")
parser.add_option("-d", dest="directory", type="string", default="/tmp", help="Temporary directory that will contain all the work.")
parser.add_option("--skip-doc", dest="skip_doc", action="store_true", help="Skip the documentation update.")
parser.add_option("--skip-clone", dest="skip_clone", action="store_true", help="Skip cloning the repository, just pull.")
parser.add_option("--skip-push", dest="skip_push", action="store_true", help="Skip pushing modifications online.")
parser.add_option("--just-push", dest="just_push", action="store_true", help="Just push modifications online.")

(options, args) = parser.parse_args()
New_release_maker(options).run()
