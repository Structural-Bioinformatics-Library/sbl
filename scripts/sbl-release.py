#!/usr/bin/python3

import re  #regular expressions
import sys #misc system
import os
from optparse import OptionParser
import pdb
import getpass
import platform
import shutil

# import py_compile
# py_compile.compile("%s/sbl-doc-manager.py" % os.path.dirname(os.path.abspath(__file__)), "/tmp/sbl_doc_manager.pyc")

import subprocess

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

#example of run: ./sbl-release.py --print -M, will print the commands for a new major release

#example of run: ./sbl-release.py -M -v, will make a new major release

#example of run: ./sbl-release.py -m -v, will make a new minor release

#example of run: ./sbl-release.py -p -v, will make a new patch

#example of run: ./sbl-release.py -p -n -L -v, will make a secret quick patch (no compilation, no number incrementing, useful for fixing quickly git or doc issues)


class New_release_maker:

    def __init__(self, options):
        self.options = options

        self.printing     = options.printing
        self.verbose      = options.verbose
        self.directory    = options.directory
        self.home_sbl    =  "/home/sbl"

        self.mode     = ''
        if options.Major:
            self.mode = 'M'
        elif options.minor:
            self.mode = 'm'
        elif options.patch:
            self.mode = 'p'


        self.sbl_release_dir_root = self.directory + "/sbl_release"
        self.sbl_dir_git          = self.sbl_release_dir_root + "/git"
        self.sbl_dir_build        = self.sbl_release_dir_root + "/build"
        self.sbl_dir_doc          = self.sbl_release_dir_root + "/doc"
        self.sbl_dir              = self.sbl_dir_git + "/sbl"
        self.sbl_dir_packages     = self.sbl_release_dir_root + "/packages"

        self.applis_compilation_mode = options.applis_compilation_mode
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

        if options.env_variables:
            variables = options.env_variables.split(';')
            for var in variables:
                key_val = var.split('=')
                os.environ[key_val[0]] = key_val[1]

        # self.make_pm = options.make_pm

    def execute(self, cmd):
        if not self.printing:
            if self.verbose:
                print(cmd)
            os.system(cmd)
        else:
            print(cmd)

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
        os.mkdir(self.sbl_dir_doc+"/SBL")
        os.mkdir(self.sbl_dir)
        os.mkdir(self.sbl_dir_packages)


    def pull_local_repository(self):

        os.chdir(self.sbl_dir)

        self.execute("git checkout develop")
        self.execute("git pull")

    def create_local_repository(self):

        self.__create_local_architecture__()

        os.chdir(self.sbl_dir_git)

        # gforge
        # cmd = "git clone git+ssh://%s" % self.login
        # cmd += "@scm.gforge.inria.fr/gitroot/sbl/sbl.git"

        # gitlab
        cmd = "git clone git@gitlab.inria.fr:abs/sbl.git"
        self.execute(cmd)
        os.chdir(self.sbl_dir)
        if self.options.debug:
            print("===(Debug) pwd is " + os.getcwd())

        cmd = "git remote add sbl.inria.fr git+ssh://sbl@sbl.inria.fr/git/sbl.git"

        self.execute(cmd)

        self.execute("git checkout --track origin/develop")
        if self.options.debug:
            print("===(Debug) Done with local repo in directory " + os.getcwd())

    """
    2) Update Master branch.
    """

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
                print(("Looking for  dependencies of %s..." % package))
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
            if mode == 'M':
                first = first + 1
                second = 0
                third = 0
            elif mode == 'm':
                second = second + 1
                third = 0
            elif mode == 'p':
                third = third + 1
            else:
                sys.exit("Error: unknown mode parsed when creating the version number")

        version_number = "%d.%d.%d" % (first, second, third)

        if not self.no_increment:
            fp = open("%s/VERSION" % self.sbl_dir, "w")
            fp.write("%s\n" % version_number)
            fp.close()

        return version_number


    """
    3) Build and check executables
    Obsolete with conda based packaging
    """


    """
    4) Build and check documentation
    """

    def check_documentation(self):

        warnings_doxy_err = []

        fp = open(self.sbl_dir_doc + "/share/doc/SBL/doxy.err", 'r')
        for line in fp:
            if "warning" in line or "Warning" in line:
                warnings_doxy_err.append(line)
        fp.close()

        warnings_doc_check = []
        fp = open(self.sbl_dir_doc + "/sbl_doc_check.txt", 'r')
        for line in fp:
            warnings_doc_check.append(line)
        fp.close()

        return (warnings_doxy_err, warnings_doc_check)


    def make_documentation(self):
        # pdb.set_trace()
        exe = "/bin/sbl-doc-manager.py"
        cmd = [exe,
               "--sbl", self.sbl_dir,
               "--directory_output", self.sbl_dir_doc,
               "--clean",
               "--check-doc", # to generate sbl_doc_check.txt
               "--server_based_search", "http://sbl.inria.fr"]

        s=subprocess.check_output(cmd, encoding='UTF-8')

        if self.options.debug:
            print("===(Debug) subprocess output is " +s)

        (warnings_doxy_err, warnings_doc_check) = self.check_documentation()

        if len(warnings_doxy_err) > 0:
            print("Warning : documentation is not clean: check doxy.err")
            for warning in warnings_doxy_err:
                print(warning)

        if len(warnings_doc_check) > 0:
            print("Warning : documentation is not clean: check sbl_doc_check.txt")
            for warning in warnings_doc_check:
                print(warning)

        return len(warnings_doc_check) == 0


    """
    5) If no error, push everything
    """

    def push_release(self, version):

        os.chdir(self.sbl_dir)

        #Update the develop branch
        if self.mode == 'M':
            self.execute("git tag -a v%s -m \"major release %s\" -a" % (version, version))
            self.execute("git commit -m \"major release %s\" -a" % version)
        elif self.mode == 'm':
            self.execute("git tag -a v%s -m \"minor release %s\" -a" % (version, version))
            self.execute("git commit -m \"minor release %s\" -a" % version)
        elif self.mode == 'p':
            self.execute("git commit -m \"patch %s\" -a" % version)
        self.execute("git push origin develop")


        #Update the public and private repository
        self.execute("git checkout master")
        self.execute("git merge develop > /tmp/sbl_up_to_date.txt")

        #if already up to date, nothing to do !

        fp = open("/tmp/sbl_up_to_date.txt")
        for line in fp:
            if re.search(r'Already\sup\-to\-date\.', line):
                exit("Production is already up-to-date ! Aborting.")
        fp.close();

        if self.mode != 'p' :
            self.execute("git push sbl.inria.fr v%s" % version)
            self.execute("git push origin v%s" % version)
        self.execute("git push sbl.inria.fr master")
        self.execute("git push origin master")

        if not self.skip_doc:
            #Before pushing the documentation, add a warning on the online
            #documentation that it will change
            self.execute("ssh -t  -t -oStrictHostKeyChecking=no sbl@sbl.inria.fr 'rm -rf ~/doc;mkdir ~/doc'")

            fp = open("sbl_warning_doc.css", "w")
            fp.write("div#titlearea:before {\n")
            fp.write("content: \"Ongoing update of the web site: visit back in 15'\";\n")
            fp.write("font-size: 150%;\n")
            fp.write("margin: 10px 10px;\n")
            fp.write("color: #FF101B;\n")
            fp.write("}\n")
            fp.close()

            self.execute("scp -oStrictHostKeyChecking=no sbl_warning_doc.css sbl@sbl.inria.fr:\"~\"")
            cmd_warning = "ssh -t  -t -oStrictHostKeyChecking=no sbl@sbl.inria.fr '"
            cmd_warning += "cat ~/sbl_warning_doc.css >> ~/doc/SBL/html/doxygen.css;"
            cmd_warning += "rm ~/sbl_warning_doc.css;"
            cmd_warning += "'"
            self.execute(cmd_warning)
            os.remove("sbl_warning_doc.css")

            #Push the documentation
            self.execute("ssh -t  -t -oStrictHostKeyChecking=no sbl@sbl.inria.fr 'sudo rm -rf ~/doc'")
            self.execute("scp -oStrictHostKeyChecking=no -r %s/share/doc sbl@sbl.inria.fr:\"~/doc\"" % self.sbl_dir_doc)
            cmd_build_doc = "ssh -t  -t -oStrictHostKeyChecking=no sbl@sbl.inria.fr '"
            cmd_build_doc += "~/bin/doxyindexer ~/doc/SBL/searchdata.xml -o ~/cgi-bin;"
            cmd_build_doc += "'"
            self.execute(cmd_build_doc)

        #Build the archives and push them, if not a patch release
        os.chdir(self.sbl_dir_git)
        # if not self.mode is 'p':
        if self.mode != 'p':
            self.execute("tar -czf sbl-%s.tgz sbl --exclude='sbl/.git'" % version)
            self.execute("zip -r sbl-%s.zip sbl -x 'sbl/.git/*'" % version)
            os.chdir(self.sbl_dir_build)

            if os.path.isfile(self.sbl_dir_build + "/sbl-%s.tgz" % version):
                os.remove(self.sbl_dir_build + "/sbl-%s.tgz" % version)
            if os.path.isfile(self.sbl_dir_build + "/sbl-%s.zip" % version):
                os.remove(self.sbl_dir_build + "/sbl-%s.zip" % version)
            shutil.copy(self.sbl_dir_git + "/sbl-%s.tgz" % version, self.sbl_dir_build)
            shutil.copy(self.sbl_dir_git + "/sbl-%s.zip" % version, self.sbl_dir_build)

            self.execute("scp -oStrictHostKeyChecking=no -r %s/sbl-%s.tgz sbl@sbl.inria.fr:\"~/archives/snapshots/sbl-%s.tgz\"" % (self.sbl_dir_build, version, version))
            self.execute("scp -oStrictHostKeyChecking=no -r %s/sbl-%s.zip sbl@sbl.inria.fr:\"~/archives/snapshots/sbl-%s.zip\"" % (self.sbl_dir_build, version, version))

        #If not lazy, update the archives on the website
        if not self.lazy:
            for f in os.listdir(self.sbl_dir_build + "/built_applications"):
                if os.path.isfile(self.sbl_dir_build + "/built_applications/" + f):
                    self.execute("scp -oStrictHostKeyChecking=no -r %s/built_applications/%s sbl@sbl.inria.fr:\"~/archives/applications\"" % (self.sbl_dir_build, f))



    """
    Main call
    """

    def __stop_release__(self, message):

        sys.exit(message)

    def run(self):
        # pdb.set_trace()
        if not self.just_push:

            if self.skip_clone:
                self.pull_local_repository()
            else:
                self.create_local_repository()
            os.chdir(self.sbl_dir)

            version = self.__make_new_version_number__(self.mode)
            welldone = True

            if not self.skip_doc:
                welldone = self.make_documentation()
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
parser.add_option("-M", dest="Major", action="store_true", help="Run a major release")
parser.add_option("-m", dest="minor", action="store_true", help="Run a minor release")
parser.add_option("-p", dest="patch", action="store_true", help="Run a patch")
parser.add_option("-n", dest="no_increment", action="store_true", help="Do not increment the version number")
parser.add_option("-f", dest="force", action="store_true", help="Ignore errors and warnings during compilation")
parser.add_option("-L", dest="lazy", action="store_true", default=True, help="Do not compile executables and do not update archives")
parser.add_option("-l", dest="login", type="string", help="Specify the user login for the Inria GForge repository (if not, shell login will be used)")
parser.add_option("-v", dest="verbose", action="store_true", help="Each command is also printed")
parser.add_option("-d", dest="directory", type="string", default="/tmp", help="Temporary directory that will contain all the work.")
parser.add_option("--applis_compilation_mode", dest="applis_compilation_mode", default="static", help="Compilation mode for applis: specify static (default) or dynamic.")
parser.add_option("--skip-doc", dest="skip_doc", action="store_true", help="Skip the documentation update.")
parser.add_option("--skip-clone", dest="skip_clone", action="store_true", help="Skip cloning the repository, just pull.")
parser.add_option("--skip-push", dest="skip_push", action="store_true", help="Skip pushing modifications online.")
parser.add_option("--just-push", dest="just_push", action="store_true", help="Just push modifications online.")
#parser.add_option("--make-pm", dest="make_pm", default=[], type=str, action="append", help="List of extensions (e.g rpm, deb) of packages to build (default none).")
parser.add_option("--env", dest="env_variables", help="List of environment variables to set separated with a semi-coma")
parser.add_option("--debug", dest="debug", default=False, action="store_true", help="Debug -- verbose")


(options, args) = parser.parse_args()
New_release_maker(options).run()
