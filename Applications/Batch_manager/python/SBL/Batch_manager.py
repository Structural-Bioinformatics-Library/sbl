
# -*- coding: utf-8 -*-
"""
Copyright (c) 2008-2014 Inria Sophia Antipolis - Méditerranée (France).
All rights reserved.

This file is part of the STRUCTURAL BIOINFORMATICS LIBRARY (SBL, see http://sbl.inria.fr).
Inria freely grants, for the duration of the copyright, the worldwide non-exclusive right
to use this file for non-commercial research purposes only.
This file remains at your institution and is not published, distributed, 
or otherwise transferred or made available to other than institution employees
and students involved in research under your supervision.

NO COMMERCIAL USE, EXPLOITATION NOR DISTRIBUTION IS AUTHORIZED BY THIS LICENSE. 
PLEASE CONTACT Inria IF SUCH USE IS DESIRED (sbl-contact@inria.fr).

This file is provided "as is" and user undertakes to use the file on its own and entire liability. 
Any express or implied warranties, including, but not limited to, the implied warranties of merchantability 
and fitness for a particular purpose are disclaimed.

You should have received a copy of the license along with SBL (see LICENSE.txt). 
If not, see <http://sbl.inria.fr/license>

Author(s)     : Frederic Cazals <Frederic.Cazals@inria.fr> 
                Tom Dreyfus <Tom.Dreyfus@inria.fr>
              
"""
#regular expressions
import re

#system dependent 
import sys

#os depedent
import os

#just return the real path of a program
def which(program):
        def is_exe(fpath):
                return os.path.isfile(fpath) and os.access(fpath, os.X_OK)

        fpath, fname = os.path.split(program)
        if fpath:
                if is_exe(program):
                        return program
        else:
                if os.path.isfile(os.path.abspath(program)):
                        return os.path.abspath(program)
                for path in os.environ["PATH"].split(os.pathsep):
                        path = path.strip('"')
                        exe_file = os.path.join(path, program)
                        if is_exe(exe_file):
                                return exe_file

        return None

##\sbl_add_package_main_class{Batch_manager, SBL::Batch_manager::BM_Dataset ,
##                     Data structure representing a dataset\, i.e a collection of files.,
##                     The existence of each file added to the dataset is tested.
##                       }
class BM_Dataset:

        ## \name Built-in Methods
        ## @{

        ##Initialize an empty dataset.
        def __init__(self):

                self.file_names = []

                self.directory = None

        ##Return the number of files recorded in the dataset.
        def __len__(self):

                return len(self.file_names)

        ## @}
        ## \name Manipulating Data
        ## @{

        ##Return the directory absolute path.
        def get_directory(self):

                return self.directory
                        

        ##\brief Add a file name to this dataset. 
        ##\details The file must exist.
        def _add_data(self, file_name):

                if not os.path.isfile(file_name):
                        print("Error at BM_Datase::add_data File does not exists: " + file_name)
                        exit(1)

                self.file_names.append(os.path.abspath(file_name))

        ##Add all file names in an input directory matching the input regular expression (default is all) with a possible recursive rule (default is False).
        ##\details The directory must exist.
        def _load_from_directory_recursive(self, directory, file_name_re, recursive):
                                      
                for item in os.listdir(self.directory):
                        if os.path.isfile(os.path.join(directory, item)):
                                if re.search(file_name_re, item):
                                        self._add_data(directory + "/" + item)  
                        elif recursive and os.path.isdir(os.path.join(directory, item)):
                                self._load_from_directory_recursive(os.path.join(directory, item), file_name_re, recursive)

        ##Add all file names in an input directory matching the input regular expression (default is all) with a possible recursive rule (default is False).
        ##\details The directory must exist.
        def load_from_directory(self, directory, file_name_re = ".*", recursive = False):

                if not os.path.isdir(directory):
                        print("Error at BM_Dataset::load_from_directory Directory does not exists: " + directory)
                        exit(1)

                if not isinstance(file_name_re, str):
                        print("Error at BM_Dataset::load_from_directory Entry is not a regular expression")
                        exit(1)

                if not isinstance(recursive, bool):
                        print("Error at BM_Dataset::load_from_directory Entry is not a boolean")
                        exit(1)
                                      
                self.directory = os.path.abspath(directory)
                self._load_from_directory_recursive(self.directory, file_name_re, recursive)

        ##Remove all the file names matching the regular expression (default is all).
        def remove_data(self, file_name_re = ".*"):   

                if not isinstance(file_name_re, str):
                        print("Error at BM_Dataset::remove_data Entry is not a regular expression")
                        exit(1)  

                is_done = False
                while not is_done:
                        is_done = True
                        for file_name in self.file_names:
                                file_name_rem = re.search(file_name_re, file_name)
                                if file_name_rem:
                                        self.file_names.remove(file_name)
                                        is_done = False
                                        break

        ##Access to the list of stored file names matching the input regular expression (default is all).
        def get_data(self, file_name_re = ".*"):

                if not isinstance(file_name_re, str):
                        print("Error at BM_Dataset::get_data Entry is not a regular expression")
                        exit(1)  

                file_names = []
                for file_name in self.file_names:
                        file_name_rem = re.search(file_name_re, file_name)
                        if file_name_rem:
                                file_names.append(file_name)
  
                return file_names
        
        def get_tuple_data(self, common_regex, regexs, general_regex = None):

                #For each regex, get the candidates in the dataset
                file_names_list = []
                for i in range(len(regexs)):
                        file_names_list.append(self.get_data(regexs[i]))

                tuples = []
                #The list of files from the first regex serves as reference for the common_regex
                file_names_ref = file_names_list.pop(0)
                for file_name_ref in file_names_ref:

                        #Find the common_regex
                        file_name_ref_rem = re.search("(" + common_regex + ")", file_name_ref)
                        if general_regex != None:
                                gen_rem = re.search("(" + general_regex + ")", file_name_ref)
                        else:
                                gen_rem = None
                        if file_name_ref_rem and (not general_regex or gen_rem):
                                #Pattern to follow with this ref file
                                pattern = file_name_ref_rem.group(1)
                                if gen_rem:
                                        gen_pattern = gen_rem.group(1)
                                else:
                                        gen_pattern = None
                                file_tuple = []
                                file_tuple.append(file_name_ref)
                                #For each other list of files, find a
                                #file matching the pattern. If several
                                #files match, the regex is not enough
                                #specific, it is an error.
                                for i in range(len(file_names_list)):
                                        found_file = False
                                        for file_name in file_names_list[i]:
                                                file_name_rem = re.search("(" + common_regex + ")", file_name)
                                                if general_regex != None:
                                                        gen_rem = re.search("(" + general_regex + ")", file_name)
                                                else:
                                                        gen_rem = None
                                                if not found_file and file_name_rem and file_name_rem.group(1) == pattern and (not general_regex or (gen_rem and gen_rem.group(1) == gen_pattern)):
                                                        file_tuple.append(file_name)
                                                        found_file = True
                                                elif found_file and file_name_rem and file_name_rem.group(1) == pattern and (not general_regex or (gen_rem and gen_rem.group(1) == gen_pattern)):
                                                        print("Error at BM_Dataset::get_tuple_data: IFO value identified by common regular expression is not unique")
                                                        print("Index (0..n-1) of the IFO in the spec file",i+1)
                                                        print("Regexp",common_regex)
                                                        if general_regex:
                                                                print("General regexp",general_regex)
                                                        print("Candidate file #1:",file_tuple[-1])
                                                        print("Candidate file #2:",file_name)

                                                        exit(1)
                                        if not found_file:
                                                print("Error at BM_Dataset::get_tuple_data: cannot build a tuple with the expected arity, %d file did not match common regex" % i)
                                                        
                                tuples.append(file_tuple)

                return tuples
        
        ## @}


##\sbl_add_package_main_class{Batch_manager, SBL::Batch_manager::BM_Database ,
##                     Data structure representing a set of datasets.,
##                     The datasets can be added one by one\, or from specification file.
##                       }
class BM_Database:

        ## \name Built-in Methods
        ## @{

        ##Initialize an empty database with possibly a name.
        def __init__(self):

                self.datasets = []

        ##Return the number of datasets recorded in the database.
        def __len__(self):

                return len(self.datasets)

        ## @}
        ## \name  Manipulating Datasets
        ## @{

        ##Add a dataset to this database.
        def add_dataset(self, dataset):

                if not isinstance(dataset, BM_Dataset):
                        print("Error at BM_Database::add_dataset Entry is not a dataset")
                        exit(1)  

                self.datasets.append(dataset)

        ##Search recursively in a directory all the files matching the input regular expression, and create one dataset per directory maximally at the input recursion_level
        def add_datasets_from_directory(self, directory, file_name_re = ".*", recursion_level = 0):

                if not os.path.isdir(directory):
                        print("Error at BM_Database::add_datasets_from_directory Directory does not exists: " + directory)
                        exit(1)

                if not isinstance(file_name_re, str):
                        print("Error at BM_Database::add_datasets_from_directory Entry is not a regular expression")
                        exit(1)

                if not isinstance(recursion_level, int):
                        print("Error at M_Database::add_datasets_from_directory Entry is not an integer")
                        exit(1)
                                  
                dir_to_files = []
                for (dir_path, dir_names, file_names) in os.walk(directory):
                        i = 0
                        if dir_path == directory:
                                top_dir = directory + "/"
                                i = 1
                        else:
                                top_dir = ""
                                top_dir_rem = re.search(r'^/?([^/]+)(/?.*)', dir_path)
                                while i <= recursion_level and top_dir_rem:
                                        top_dir += top_dir_rem.group(1) + "/"
                                        top_dir_rem = re.search(r'^/?([^/]+)(/?.*)', top_dir_rem.group(2))
                                        i += 1
                                
                        if i == recursion_level + 1:
                                index = 0
                                for dir_to_file in dir_to_files:
                                        if top_dir == dir_to_file[0]: 
                                                break
                                        index += 1
                                if index == len(dir_to_files):
                                        dir_to_files.append([top_dir, []])

                                for file_name in file_names:
                                        file_name_rem = re.search(file_name_re, file_name)
                                        if file_name_rem:
                                                dir_to_files[index][1].append(dir_path + "/" + file_name)

                for dir_to_file in dir_to_files:
                        if len(dir_to_file[1]) > 0:
                                self.add_dataset(BM_Dataset())
                                for f in dir_to_file[1]:
                                        self.datasets[-1]._add_data(f)

        ##Return all the recorded datasets
        def get_datasets(self):

                return self.datasets


        ## @}


##\sbl_add_package_internal_class{Batch_manager, 
##                             \class SBL::Batch_manager::BM_Dataset_association_rules 
##                             \brief Associate a rule between files of a dataset.
##                       }
class BM_Dataset_association_rules:

        ## \name Built-in Methods
        ## @{

        ##Initialize an empty association rule.
        def __init__(self):
                
                #set of modes of associations
                self.association_mode_list = []

                #regular expressions for the common-regex rule
                self.arity = []

        ## @}
        ## \name Internal Methods
        ## @{

        #Set the association mode (unary, combinatorial, cartesian-product, args).
        def _add_association_mode(self, association_mode):

                if association_mode not in ('none', 'unary', 'combinatorial', 'cartesian-product'):
                        print("Error at BM_Dataset_association_rules::set_association_mode Unknown association mode: " + association_mode)
                        exit(1)
                        
                self.association_mode_list.append(association_mode)

        #Set the regular expressions corresponding to the association mode.
        def _add_arity(self, arity):

                self.arity.append(arity)


        ##Add a rule, that is a mode with a corresponding set of regular expressions.
        def _add_rule(self, association_mode, arity):

                self._add_association_mode(association_mode)
                self._add_arity(arity)

        #Add the null association
        def _add_none_association(self):
                
                self._add_rule("none", 0)

        #From a line of the specification file, find the regular expression corresponding to the unary mode.
        def _add_unary_association(self):
                
                self._add_rule("unary", 1)

        #From a line of the specification file, find the regular expression corresponding to the combinatorial mode.
        def _add_combinatorial_association(self, arity):
                
                self._add_rule("combinatorial", arity)

        #From a line of the specification file, find the regular expressions corresponding to the cartesian-product mode.
        def _add_cartesian_product_association(self, arity):
                self._add_rule("cartesian-product", arity)

        #From a line of the specification file, find the association mode and the list of regular expressions, and add them.
        def _add_association_from_line(self, line):

                association_rem = re.search(r'\s*(\S+)', line)
                cartesian_product_rem = re.search(r'\s*cartesian\-product\s+(\d+)', line)
                combinatorial_rem = re.search(r'\s*combinatorial\s+(\d+)', line)
                none_association_rem = re.search(r'\s*none\s*', line)
                if not association_rem and not none_association_rem and not combinatorial_rem and not cartesian_product_rem:
                        print("Error at BM_Dataset_association_rules::_add_association_from_line Line does not correspond to an association rule: "  + line)
                        exit(1)

                if none_association_rem:
                        self._add_none_association()
                elif combinatorial_rem:
                        self._add_combinatorial_association(combinatorial_rem.group(1))
                elif cartesian_product_rem:
                        self._add_cartesian_product_association(cartesian_product_rem.group(1))
                elif association_rem.group(1) in ('unary'):
                        self._add_unary_association()
                else:
                        print("Error at BM_Dataset_association_rules::_add_association_from_line Unknown association mode: "  + association_rem.group(1))
                        exit(1)
                        

        ## @}
        ## \name Building Files Tuples
        ## @{
        
        #Return the list of tuples of files in the dataset matching the unary rule.
        def _build_input_files_tuples_from_unary_rule(self, dataset, regular_expressions):

                tuples = []
                if len(regular_expressions[0]) == 1:
                        file_names = dataset.get_data(regular_expressions[0][0])
                        for file_name in file_names:
                                tuples.append([file_name])
                else:
                        tuples.extend(dataset.get_tuple_data(regular_expressions[0][0], regular_expressions[0][1:]))
                        
                return tuples
        
        #Return the list of tuples of files in the dataset matching the combinatorial rule.
        def _build_files_tuples_combinatorially(self, arity, tuples_base, tuples, index = 0, files_tuple = []):

                if len(tuples_base) > 0 and len(files_tuple) < arity:
                        #Iterate over each tuple of files
                        for i in range(len(tuples_base)):
                                if i >= index:
                                        files_tuple.extend(tuples_base[i])
                                        if len(files_tuple) == arity:
                                                obj = []
                                                for name in files_tuple:
                                                        obj.append(name)
                                                tuples.append(obj)
                                        else:
                                                self._build_files_tuples_combinatorially(arity, tuples_base, tuples, i + 1, files_tuple)
                                        for j in range(len(tuples_base[i])):
                                                files_tuple.pop()
                                
        
        #Return the list of tuples of files in the dataset matching the unary rule.
        def _build_input_files_tuples_from_combinatorial_rule(self, arity, dataset, regular_expressions):

                tuples_base = []
                if len(regular_expressions[0]) == 1:
                        file_names = dataset.get_data(regular_expressions[0][0])
                        for file_name in file_names:
                                tuples_base.append([file_name])
                else:
                        tuples_base.extend(dataset.get_tuple_data(regular_expressions[0][0], regular_expressions[0][1:]))

                tuples = []
                #build tuples of files of arity n over k options such that one tuple is (f11, ..., f1k, f21, ..., f2k, ..., fn1, ..., fnk)
                self._build_files_tuples_combinatorially(int(arity), tuples_base, tuples)
                return tuples
        
        #Return the list of tuples of files in the dataset matching the cartesian-product rule.
        def _build_files_tuples_recursively(self, arity, tuples_base, tuples, general_regex, index = 0, files_tuple = []):

                if len(tuples_base) > 0:

                        #Make the cartesian product. To do so, I need to take 
                        for i in range(len(tuples_base[index])):

                                #If the general_regex is set, try to find the general regex value
                                if general_regex:
                                        
                                        rem_gen = re.search("(" + general_regex + ")", tuples_base[index][i][0])
                                        
                                        #If none, pass this IFO
                                        if not rem_gen:
                                                continue

                                        #Otherwise keep the value
                                        value_gen = rem_gen.group(1)

                                        #If the IFO is a tuple, check
                                        #that all other elements of
                                        #the tuple has the same
                                        #value. If not, pass the IFO.
                                        valid_tuple = True
                                        if len(tuples_base[index][i]) > 1:
                                                for j in range(len(tuples_base[index][i]) - 1):
                                                        rem_value = re.search(value_gen, tuples_base[index][i][j])
                                                        if not rem_value:
                                                                valid_tuple = False
                                                                break
                                        if not valid_tuple:
                                                continue

                                                                                                
                                files_tuple.extend(tuples_base[index][i])
                                if len(files_tuple) == arity:
                                        obj = []
                                        for name in files_tuple:
                                                obj.append(name)
                                        tuples.append(obj)
                                else:
                                        #if the general_regex is set,
                                        #then we pass the value of the
                                        #regex rather than the regex
                                        #itself, ensuring the same
                                        #value amongst the whole tuple
                                        if general_regex:
                                                self._build_files_tuples_recursively(arity, tuples_base, tuples, value_gen, index + 1, files_tuple)
                                        else:
                                                self._build_files_tuples_recursively(arity, tuples_base, tuples, None, index + 1, files_tuple)
                                                
                                for j in range(len(tuples_base[index][i])):
                                        files_tuple.pop()                                    
        
        #Return the list of tuples of files in the dataset matching the cartesian-product rule.
        def _build_input_files_tuples_from_cartesian_product_rule(self, arity, dataset, regular_expressions, general_regex):

                #The structure of tuples_base : for each element of
                #the tuple to generate, there is a sublist of files
                #tuples of size > 0. When the input is a simple IFO,
                #the sublist contains tuples of size 1. When the input
                #is a k-tuple of IFO, the sublist contains tuples of
                #size k.

                #When building recursively the tuples, we have to
                #match the general regular expression for all elements
                #of the tuple. When building recursively the tuples to
                #generate, we match the first file with the general
                #regex, and then authorize only matching files to be
                #added. If not matching, we pass to the next item.
                
                tuples_base = []
                for i in range(len(regular_expressions)):
                        if len(regular_expressions[i]) == 1:
                                file_names = dataset.get_data(regular_expressions[i][0])
                                tuples_base.append([])
                                for f in file_names:
                                        tuples_base[-1].append([f])
                        else:
                                tuples_base.append(dataset.get_tuple_data(regular_expressions[i][0], regular_expressions[i][1:], general_regex))

                tuples = []
                #build tuples of files of arity n over k options such that one tuple is (f11, ..., f1k, f21, ..., f2k, ..., fn1, ..., fnk)
                self._build_files_tuples_recursively(int(arity), tuples_base, tuples, general_regex)
                return tuples                                        
                
        ##Return the list of tuples of files in the dataset matching the association rules.
        def build_input_files_tuples(self, IFO_regexs, general_regex, dataset):

                if not isinstance(dataset, BM_Dataset):
                        print("Error at BM_Dataset_association_rules::build_input_files_tuples Entry is not a dataset")
                        exit(1)

                tuples = []
                for i in range(len(self.association_mode_list)):
                        if self.association_mode_list[i] in ('none'):
                                if len(IFO_regexs) > 0:
                                        print("Error at BM_Dataset_association_rules::build_input_files_tuples none rule but arity is: %d" % len(IFO_regexs))
                                        exit(1)                               
                                tuples.append([])

                        if self.association_mode_list[i] in ('unary'):
                                if len(IFO_regexs) != 1:
                                        print("Error at BM_Dataset_association_rules::build_input_files_tuples unary rule but arity is: %d" % len(IFO_regexs))
                                        exit(1)
                                tuples.extend(self._build_input_files_tuples_from_unary_rule(dataset, IFO_regexs))

                        if self.association_mode_list[i] in ('combinatorial'):
                                if len(IFO_regexs) != 1:
                                        print("Error at BM_Dataset_association_rules::build_input_files_tuples combinatorial rule, arity is given by the rule, only one IFO is expected but have %d IFO" % len(IFO_regexs))
                                        exit(1)
                                if len(IFO_regexs[0]) == 1:
                                        ar = int(self.arity[i])
                                else:
                                        ar = int(self.arity[i])*(len(IFO_regexs[0]) - 1) 
                                tuples.extend(self._build_input_files_tuples_from_combinatorial_rule(ar, dataset, IFO_regexs))

                        elif self.association_mode_list[i] in ('cartesian-product'):
                                n = 0
                                for j in range(len(IFO_regexs)):
                                        if len(IFO_regexs[j]) > 1:
                                                n += len(IFO_regexs[j])-1
                                        else:
                                                n += 1
                                if len(IFO_regexs) != int(self.arity[i]):
                                        print("Error at BM_Dataset_association_rules::build_input_files_tuples cartesian-product rule but arity is %d and should be %d (arity is given by the rule)" % (len(IFO_regexs), int(self.arity[i])))
                                        exit(1)
                                tuples.extend(self._build_input_files_tuples_from_cartesian_product_rule(n, dataset, IFO_regexs, general_regex))

                return tuples

        ## @}


##\sbl_add_package_main_class{Batch_manager, SBL::Batch_manager::BM_Run_specification_tuple ,
##                     A list of name-value-pairs to specify one run.,
##                     A list of name-value-pairs to specify one run.
##                       }
class BM_Run_specification_tuple:

        ## \name Built-in Methods
        ## @{

        ##Initialize a run specification with possibly the executable path.
        def __init__(self, executable_path = ""):

                if not isinstance(executable_path, str):
                        print("Error at BM_Run_specification_tuple::__init__ Entry is not a string")
                        exit(1)

                self.executable_path = ""
                if executable_path != "":
                        self.set_executable_path(executable_path)
                self.nvp_list = []

        ##Return the number of options in the specification.
        def __len__(self):

                return len(self.nvp_list)

        ## @}
        ## \name Executable Path
        ## @{

        ##Return the list of nvp options corresponding to this run
        def get_run_options(self):
                return self.nvp_list

        ##Get the executable path.
        def get_executable_path(self):

                return self.executable_path

        ##Set the executable file path.
        def set_executable_path(self, executable_path):

                try:
                        p = which(executable_path)
                except:
                        print("Error at BM_Run_specification_tuple::__init__ Input executable is not a file: %s" % executable_path)
                        exit(1)
                if p == None:
                        print("Error at BM_Run_specification_tuple::__init__ Input executable is not a file: %s" % executable_path)
                        exit(1)
                self.executable_path = os.path.abspath(p)

        ## @}
        ## \name Options Management
        ## @{

        ##\brief Add the option name for an input option with a given value. 
        ##\details If no value is given, it is an implicit value (for example, a boolean). Note that the object itself is returned such that it is possible to add multiple options in one instruction.
        def add_option(self, name, value = ""):
                if value == "":
                        self.nvp_list.append([name])
                else:
                        self.nvp_list.append([name, value])

                return self

        ##\brief Add the option name for an input file option with the path to a file. 
        ##\details The path is converted to an absolute path when stored. Note that the object itself is returned such that it is possible to add multiple options in one instruction.
        def add_file_option(self, name, value = ""):
                self.nvp_list.append([name, os.path.abspath(value)])
                return self

        ##Create the command line corresponding to the specified run.
        def build_run_command(self):
                
                cmd = self.executable_path
                for nvp in self.nvp_list:
                        if len(nvp[0]) == 1:
                                cmd += " -" + nvp[0]
                                if len(nvp) > 1:
                                        cmd += nvp[1]
                        else:
                                cmd += " --"+ nvp[0]
                                if len(nvp) > 1:
                                        cmd += "=" + nvp[1]
                return cmd

        ##Starts the specified run.
        def run(self):
                print("Running : " + self.build_run_command())
                os.system(self.build_run_command())

        ## @}


##\sbl_add_package_main_class{Batch_manager, SBL::Batch_manager::BM_Run_specification_ensemble,
##                     A list of run specifications.,
##                     It manages also the start of the runs\, in particular when several instances of the same run are required.
##                       }
class BM_Run_specification_ensemble:

        ## \name Built-in Methods
        ## @{

        ##\cond INTERNAL_PUBLIC_METHODS

        ##Initialize an empty run specification ensemble.
        def __init__(self):

                self.run_specification_tuples = []

        ##\endcond

        ##Return the number of run specifications.
        def __len__(self):

                return len(self.run_specification_tuples)

        ## @}
        ## \name Runs
        ## @{

        ##Add a run specification to the list.
        def add_run_specification(self, run_specification):
                if not isinstance(run_specification, BM_Run_specification_tuple):
                        print("Error at BM_Run_specification_ensemble::add_run_specification Input is not a run specification tuple type")
                        exit(1)
                self.run_specification_tuples.append(run_specification)             


        ##Return the lists of nvp options corresponding to all runs
        def get_lists_of_run_options(self):
                nvps = []
                for run_specification in  self.run_specification_tuples:
                        nvps.append(run_specification.get_run_options())
                
                return nvps

        ##Get the executable path. If there is no run, returns an empty string.
        def get_executable_path(self):

                if len(self.run_specification_tuples) > 0:
                        return self.run_specification_tuples[0].executable_path
                else:
                        return ""
        
        ##Build all the run commands from the list of specifications, and return them as a list.
        def build_run_commands(self):
                
                cmds = []
                for run_specification in  self.run_specification_tuples:
                        cmds.append(run_specification.build_run_command())
                return cmds   

        ##\brief Start all the runs in the list.
        ##\details Each run is started in the output directory. The
        ##second options indicate the numberr of time each run has to
        ##be started. If it is started more than once, a temporary
        ##directory is created and the runs are started from this
        ##temporary directory; when a run terminates, the created
        ##output data is moved in the output directory and a tag
        ##identifying the instance number is added to the output data
        ##name.
        def run(self, output_directory, nb_instances = 1):
                
                if not os.path.isdir(output_directory):
                        os.system("mkdir -p " + output_directory)
                cwd = os.path.abspath(os.getcwd())
                os.chdir(output_directory)           
                for run_specification in  self.run_specification_tuples:
                        print("Running : " + run_specification.build_run_command() )
                        for i in range(nb_instances):
                                if nb_instances > 1:
                                        os.system("mkdir " + output_directory + "/tmp_batch")
                                        os.chdir(output_directory +  "/tmp_batch")

                                os.system(run_specification.build_run_command())

                                if nb_instances > 1:
                                        for item in os.listdir(output_directory +  "/tmp_batch"):
                                                if os.path.isdir(output_directory + "/tmp_batch/" + item):
                                                        if os.path.isdir("%s/%s_instance_%d" % (output_directory, item, i)):
                                                                os.system("mv %s/tmp_batch/%s/* %s/%s_instance_%d" %  (output_directory, item, output_directory, item, i))
                                                        else:
                                                                os.system("mv %s/tmp_batch/%s %s/%s_instance_%d" % (output_directory, item, output_directory, item, i))
                                                elif os.path.isfile(output_directory + "/tmp_batch/" + item):
                                                        file_name_with_ext_rem = re.search(r'^(.+)\.(\w+)$', item)
                                                        os.system("mv %s/%s/%s %s/%s_instance_%d.%s" % (output_directory, "tmp_batch", item, output_directory, file_name_with_ext_rem.group(1), i,  file_name_with_ext_rem.group(2)))
                                                        
                                        os.chdir(output_directory)
                                        os.system("rm -rf " + output_directory + "/tmp_batch")
                os.chdir(cwd)

        ## @}



##\sbl_add_package_internal_class{Batch_manager,
##                             \class SBL::Batch_manager::BM_NFO_set
##                             \brief Set of non-file options with multiple values.
##                     
##                             \details This data structure provides the method get_options_list allowing to return all possible combination of non-file options for a run.
##                       }
class BM_NFO_set:

        ## \name Built-in Methods
        ## @{

        ##\cond INTERNAL_PUBLIC_METHODS

        ##Initialize an empty non-file option.
        def __init__(self):

                self.option_names = []

                self.option_values = []

                self.coupled_options = []

                self.options_list = []

        ##\endcond

        ## @}
        ## \name Options Management
        ## @{

        ##If the string represents a tuple of the form (a, b, c, ...), create a list containing all the elements of the tuple
        def _get_list_from_tuple_as_string(self, string):
                L = []
                tuple_str = string
                is_tuple = True
                while is_tuple:
                        tuple_rem = re.search(r'\(\s*(\S+)\s*,\s*(.*)\s*\)', tuple_str)
                        if tuple_rem:
                                if os.path.isdir(tuple_rem.group(1)) or os.path.isfile(tuple_rem.group(1)):
                                        L.append(os.path.abspath(tuple_rem.group(1)))
                                else:
                                        L.append(tuple_rem.group(1))
                                tuple_str = "(" + tuple_rem.group(2) + ")"

                        else:
                                tuple_rem = re.search(r'\(\s*(\S+)\s*\)', tuple_str)
                                #if found it is the last element of the tuple
                                if tuple_rem:
                                        is_tuple = False
                                        if os.path.isdir(tuple_rem.group(1)) or os.path.isfile(tuple_rem.group(1)):
                                                L.append(os.path.abspath(tuple_rem.group(1)))
                                        else:
                                                L.append(tuple_rem.group(1))
                                #it is an error otherwise
                                else:
                                        print("Error at BM_NFO_set::_get_list_from_tuple_as_string String does not represent a tuple")
                                        exit(1)
                return L

        ##If the string represents an enumeration of the form a b c ..., create a list containing all the elements of the enumeration. The optional regex matches the elements of the enumeration.
        def _get_list_from_enumeration_as_string(self, string, regex = "\S+"):
                L = []
                enum_str = string
                is_enum = True
                while is_enum:
                        if re.match(r'^\s*\n?$', enum_str):
                                is_enum = False
                        else:
                                enum_rem = re.search(r'(%s)\s+(.*)' % regex, enum_str)
                                if enum_rem:
                                        L.append(enum_rem.group(1))
                                        enum_str = enum_rem.group(2)
                                        
                                else:
                                        enum_rem = re.search(r'(%s)' % regex, enum_str)
                                        #if found it is the last element of the enumeration
                                        if enum_rem:
                                                is_enum = False
                                                L.append(enum_rem.group(1))
                                        #it is an error otherwise
                                        else:
                                                print("Error at BM_NFO_set::_get_list_from_enumeration_as_string String does not represent an enumeration")
                                                exit(1)
                return L

        ##Parse a string for determining the name of the option and its values
        def _add_option_from_string(self, string):
                name_rem = re.search(r'^\s*([\-\w]+)\s*$', string)
                nvp_rem = re.search(r'^\s*([^\(\)\s]+)\s+(.*)', string)
                coupled_nvp_rem = re.search(r'^\s*\(([^\(\)]+)\)\s+(.*)', string)
                if name_rem:
                        self.option_names.append(name_rem.group(1))
                        self.option_values.append([""])
                elif nvp_rem:
                        L = self._get_list_from_enumeration_as_string(string)
                        self.option_names.append(L[0])
                        self.option_values.append([])
                        for i in range(len(L)):
                                if i > 0:
                                        self.option_values[-1].append(L[i])
                elif coupled_nvp_rem:
                        self.coupled_options.append([])
                        L = self._get_list_from_enumeration_as_string(string, "\([^\(\)]+\)")
                        names =  self._get_list_from_tuple_as_string(L[0])
                        for i in range(len(L)):
                                if i > 0:
                                        self.coupled_options[-1].append([])
                                        values =  self._get_list_from_tuple_as_string(L[i])
                                        for j in range(len(values)):
                                                self.coupled_options[-1][-1].append([names[j], values[j]])
                else:
                        print("Error at BM_NFO_set::_add_option_from_string Bad NFO syntax : %s" % string)
                        exit(1)
                        
                                

        ##\cond INTERNAL_PUBLIC_METHODS

        ##Recursive method for creating all possible tuples involving all the options. 
        def _get_options_list_recursive(self, options_list, index_options, index_couple, options = []):

                if index_options == len(self.option_names) and index_couple == len(self.coupled_options):
                        opt = []
                        for option in options:
                                opt.append(option)
                        options_list.append(opt)
                elif index_options < len(self.option_names):
                        for option_value in self.option_values[index_options]:
                                options.append([self.option_names[index_options], option_value])
                                self._get_options_list_recursive(options_list, index_options + 1, index_couple, options)
                                options.pop()
                elif index_couple < len(self.coupled_options):
                        for coupled_option in self.coupled_options[index_couple]:

                                n = 0
                                for nvp in coupled_option:
                                        options.append(nvp)
                                        n += 1
                                self._get_options_list_recursive(options_list, index_options, index_couple + 1, options)

                                for i in range(n):
                                        options.pop()

        ##\endcond


        ##Creates all the possible tuples of options for a run.
        def add_option_from_nvp_list(self, nvp_list):
                self.options_list.append([])
                for nvp in nvp_list:
                       self.options_list[-1].append([nvp[0], nvp[1]])


        ##Creates all the possible tuples of options for a run.
        def build_options_list(self):

                self.options_list = []
                self._get_options_list_recursive(self.options_list, 0, 0)

        ##Return the list of possible combinations of NFO
        def get_options_list(self):

                return self.options_list

        ## @}


##\sbl_add_package_internal_class{Batch_manager,
##                     \class SBL::Batch_manager::BM_IFO_set
##                     \brief Set of input file options with multiple values.
##                     \details This data structure provides the method get_options_list allowing to return all possible tuples of input files for a run.
##                       }
class BM_IFO_set:

        ## \name Built-in Methods
        ## @{

        ##\cond INTERNAL_PUBLIC_METHODS

        ##Initialize an empty input file option set.
        def __init__(self):

                self.option_names = []

                self.option_regexs = []
                
                self.options_list = []

                self.general_regex = None
       
        ##\endcond

        ## @}
        ## \name Options Management
        ## @{
        
        def _set_regular_expression(self, regex):

                self.general_regex = regex
                
        ##Add the name of an option into the list and the regex represented the list of files (default is all files).
        def _add_tuple_option(self, names, common_regex, regexs):

                names = names.split(",")
                all_regexs = [common_regex]
                all_regexs.extend(regexs.split(","))
                self.option_names.append(names)
                self.option_regexs.append(all_regexs)
                self.option_regexs[-1][0] = self.option_regexs[-1][0].replace(" ", "")
                self.option_regexs[-1][0] = self.option_regexs[-1][0].replace("\"", "")
                for i in range(len(self.option_regexs[-1]) - 1):
                        self.option_names[-1][i] = self.option_names[-1][i].replace(" ", "")
                        self.option_regexs[-1][i+1] = self.option_regexs[-1][i+1].replace(" ", "")
                        self.option_regexs[-1][i+1] = self.option_regexs[-1][i+1].replace("\"", "")

        ##Add the name of an option into the list and the regex represented the list of files (default is all files).
        def _add_option(self, name, regex = ".*"):

                self.option_names.append([name])
                self.option_regexs.append([regex])

        ##Add a nvp to the options list
        def add_option_from_nvp_list(self, nvp_list):
                self.options_list.append([])
                for nvp in nvp_list:
                       self.options_list[-1].append([nvp[0], nvp[1]])

        ##\brief From the input dataset and association rules, create the tuples of files.
        ##\details Note that the number of option names determine the arity, i.e the size of a tuple of input files.
        def build_options_list(self, dataset, association_rules):
                
                self.options_list = []
                files_tuples = association_rules.build_input_files_tuples(self.option_regexs, self.general_regex, dataset)
                if len(files_tuples) == 0 or len(files_tuples[0]) == 0:
                        return

                #change the option_names depending on the arity
                option_names = []
                total_arity = len(files_tuples[0])
                nb_options = int(0)
                for i in range(len(self.option_names)):
                        nb_options += len(self.option_names[i])
                for i in range(int(total_arity/nb_options)):
                        for j in range(len(self.option_names)):
                                option_names.extend(self.option_names[j])
                self.option_names = option_names
                for files_tuple in files_tuples:
                        ifo = []
                        i = 0
                        for file_name in files_tuple:
                                ifo.append([self.option_names[i], file_name])
                                i += 1
                        self.options_list.append(ifo)


        ##\brief Return the list of possible combinations of IFO
        def get_options_list(self):

                return self.options_list

        ## @}


##\sbl_add_package_main_class{Batch_manager, SBL::Batch_manager::BM_Batch,
##                     Definition of a batch with a data set\, and specification of runs.,
##                     The functionnality are :
##                     \li loading the batch from a couple (dataset\, specification_file)\,
##
##                     \li printing the commands to run\, or running them directly\,
##
##                     \li splitting the batch onto several smaller batches where the IFO or NFO are identical.
##                       }
class BM_Batch:

        ## \name Built-in Methods
        ## @{

        ##\cond INTERNAL_PUBLIC_METHODS

        ##Initialize an empty batch.
        def __init__(self) :

                self.dataset = BM_Dataset()

                self.executable_path = ""

                self.association_rules = BM_Dataset_association_rules()

                self.IFO = BM_IFO_set()

                self.NFO = BM_NFO_set()

                self.run_specifications = BM_Run_specification_ensemble()

                self.is_built = False

                self.output_directory_prefix = "%s" % (os.getcwd())

                self.output_directory = ""


        ##\endcond

        ## @}
        ## \name Loading
        ## @{

        ##Set the current dataset from an existing dataset.
        def set_dataset(self, dataset):

                if not isinstance(dataset, BM_Dataset):
                        print("Error at BM_Batch::set_dataset Entry is not a dataset")
                        exit(1)

                self.dataset = dataset

        ##Add a simple run specification to the batch.
        def add_run_specification(self, run_specification):

                if not isinstance(run_specification, BM_Run_specification_tuple):
                        print("Error at BM_Batch::add_run_specification Entry is not a run specification")
                        exit(1)

                self.run_specifications.add_run_specification(run_specification)

        ##\brief Load the dataset from a directory.
        ##\details Only the files for which the regular expression
        ##file_name_re is found are loaded (all files are loaded by
        ##default). The recursive tag checks that the subdirectories
        ##of this directory are also included in the dataset (default
        ##is False).
        def load_dataset(self, directory, file_name_re = ".*", recursive = False):

                self.dataset.load_from_directory(directory, file_name_re, recursive)

        ##\brief Check that the loaded specification is correct.
        ##\details In particular, it checks that the IFO and the IFO assoc rule match. 
        def check_specification(self):

                nb_ifo = len(self.IFO.option_names)
                nb_ass = len(self.association_rules.association_mode_list)

                if nb_ass > 1:
                        print("Warning at BM_Batch::check_specification : more than one IFO association rule !")
                        return False

                if nb_ass == 0:
                        print("Warning at BM_Batch::check_specification : no IFO association rule found ! If no IFO, please provide the none rule as : IFO-ASSOC-RULE none")
                        return False

                rule = self.association_rules.association_mode_list[0]
                
                if rule == "none" and nb_ifo > 0:
                        print("Warning at BM_Batch::check_specification : none IFO association rule specified but %d input IFO provided !" % nb_ifo)
                        return False
                
                if rule == "unary" and nb_ifo != 1:
                        print("Warning at BM_Batch::check_specification : unary IFO association rule specified but %d input IFO provided !" % nb_ifo)
                        return False
                        
                return True
                

        ##\brief Load the specification of the runs from a specification file.
        ##\details The specification file is parsed and four keywords
        ##are recognized:
        ##
        ## \li EXECUTABLE \<executable-path\> : determines the path to the executable to run,
        ##
        ## \li IFO-ASSOC-RULE : determines how to associate the input files of the dataset for each run (see BM_Dataset_association_rules),
        ##
        ## \li IFO \<option-name\>: option corresponding to an input
        ## file. The argument is the name of the option without the
        ## dash at the beginning. The arity of the input files is
        ## determined by the number of times IFO appears (see BM_IFO_set).
        ##
        ## \li NFO \<option-name\> \<argument\> [, \<argument\>] [...]:
        ## option not corresponding to an input file. The first
        ## argument is the name of the option without the dash, the
        ## other arguments separated separated by a comma are the
        ## possible values of the option.
        def load_run_specification(self, file_name):

                print("Loading the run specification from %s" % os.path.basename(file_name))
                self.output_directory = ""
                self.executable_path = ""
                self.NFO = BM_NFO_set()
                self.IFO = BM_IFO_set()

                if not os.path.isfile(file_name):
                        print("Error at BM_Batch::load_run_specification File does not exists: " + file_name)
                        exit(1)

                f = open(file_name, 'r')
                #get first the executable name, then the options
                for line in f:
                        #skip empty lines and skip comments
                        if re.search(r'[^\s\n]', line) and not re.search(r'\s*\#', line):

                                #look for key words and treat each case
                                EXECUTABLE_rem = re.search(r'\s*EXECUTABLE\s+(.+)\s*\n', line)
                                IFO_RULE_rem = re.search(r'\s*IFO-ASSOC-RULE\s+(.+)\s*\n', line)
                                IFO_REGEX_rem = re.search(r'\s*IFO-REGEX\s+\"(.+)\"\s*\n', line)
                                IFO_with_tuple_rem = re.search(r'\s*IFO\s+\((.+)\)\s+\"(.*)\"\s+\((.+)\)\s*\n', line)
                                IFO_with_regex_rem = re.search(r'\s*IFO\s+(\S+)\s+\"(.*)\"\s*\n', line)
                                IFO_rem = re.search(r'\s*IFO\s+(\S+)\s*\n', line)
                                NFO_rem = re.search(r'\s*NFO\s+(.+)\s*\n', line)
                                if EXECUTABLE_rem:
                                        self.executable_path = which(EXECUTABLE_rem.group(1))
                                        if self.executable_path == None:
                                                print("Error at BM_Batch::load_run_specification Executable not found: " + EXECUTABLE_rem.group(1))
                                                exit(1)
                                        short_name_rem = re.search(r'/([^/]+)\.', self.executable_path)
                                        if self.dataset.get_directory() != None:
                                                short_dir_rem = re.search(r'/([^/]+)$', self.dataset.get_directory())
                                                if short_dir_rem:
                                                        self.output_directory = "%s-%s" % (short_name_rem.group(1), short_dir_rem.group(1))
                                                else:
                                                        self.output_directory = "%s-%s" % (self.dataset.get_directory(), short_dir_rem.group(1))
                                        else:
                                                self.output_directory = "%s" % short_name_rem.group(1)
                                elif IFO_RULE_rem:
                                        self.association_rules._add_association_from_line(IFO_RULE_rem.group(1))
                                elif IFO_REGEX_rem:
                                        self.IFO._set_regular_expression(IFO_REGEX_rem.group(1))
                                elif IFO_with_tuple_rem:
                                        self.IFO._add_tuple_option(IFO_with_tuple_rem.group(1), IFO_with_tuple_rem.group(2), IFO_with_tuple_rem.group(3))
                                elif IFO_with_regex_rem:
                                        self.IFO._add_option(IFO_with_regex_rem.group(1), IFO_with_regex_rem.group(2))
                                elif IFO_rem:
                                        self.IFO._add_option(IFO_rem.group(1))
                                elif NFO_rem:
                                        self.NFO._add_option_from_string(NFO_rem.group(1))

                f.close()

                return self.check_specification()


        ## @}
        ## \name Building the Runs
        ## @{

        ##Builds the run specifications of each run of the batch, and return them.
        def build_run_commands(self):

                if not self.is_built:
                        
                        print("Building the batch for %s..." % os.path.basename(self.executable_path))

                        if len(self.IFO.get_options_list()) == 0:
                                self.IFO.build_options_list(self.dataset, self.association_rules)
                        if len(self.NFO.get_options_list()) == 0:
                                self.NFO.build_options_list()

                        if len(self.IFO.get_options_list()) == 0:
                                self.IFO.options_list.append([])
                                
                        for IFO_options in self.IFO.get_options_list():
                                for NFO_options in self.NFO.get_options_list():
                                        run_spec_tuple = BM_Run_specification_tuple()
                                        run_spec_tuple.set_executable_path(self.executable_path)
                                        for nvp in IFO_options:
                                                run_spec_tuple.add_option(nvp[0], nvp[1])
                                        for nvp in NFO_options:
                                                run_spec_tuple.add_option(nvp[0], nvp[1])
                                        self.run_specifications.add_run_specification(run_spec_tuple)
                        self.is_built = True

                return self.run_specifications.build_run_commands()

        ##\brief Split the batch such that each new batch is invariant w.r.t the IFO. 
        ##\details Note that it builds also the run specifications of
        ##the new batches. Note also that the run specifications
        ##manually added to the batch will remain in the current
        ##batch, but will not be included in the splitted batches.
        def split_per_IFO(self):

                print("Building one batch per IFO tuple...")
                batches = []

                if len(self.IFO.get_options_list()) == 0:
                        self.IFO.build_options_list(self.dataset, self.association_rules)
                if len(self.NFO.get_options_list()) == 0:
                        self.NFO.build_options_list()

                for IFO_options in self.IFO.get_options_list():
                        batches.append(BM_Batch())
                        batches[-1].dataset = self.dataset
                        batches[-1].executable_path = self.executable_path
                        batches[-1].association_rules = self.association_rules
                        batches[-1].IFO.add_option_from_nvp_list(IFO_options)
                        batches[-1].output_directory_prefix = "%s" % self.output_directory_prefix
                        batches[-1].output_directory = "%s" % self.output_directory
                        for nvp in IFO_options:
                                short_file_rem = re.search(r'/([^\./]+)\.?[^\./]*$', nvp[1])
                                batches[-1].output_directory += "-%s%s" % (nvp[0], short_file_rem.group(1))

                        for NFO_options in self.NFO.get_options_list():
                                batches[-1].NFO.add_option_from_nvp_list(NFO_options)

                        batches[-1].build_run_commands()

                return batches

        ##\brief Split the batch such that each new batch is invariant w.r.t the NFO. 
        ##\details Note that it builds also the run specifications of
        ##the new batches. Note also that the run specifications
        ##manually added to the batch will remain in the current
        ##batch, but will not be included in the splitted batches.
        def split_per_NFO(self):

                print("Building one batch per NFO tuple...")
                batches = []

                if len(self.IFO.get_options_list()) == 0:
                        self.IFO.build_options_list(self.dataset, self.association_rules)
                if len(self.NFO.get_options_list()) == 0:
                        self.NFO.build_options_list()

                for NFO_options in self.NFO.get_options_list():
                        batches.append(BM_Batch())
                        batches[-1].dataset = self.dataset
                        batches[-1].executable_path = self.executable_path
                        batches[-1].association_rules = self.association_rules
                        batches[-1].output_directory_prefix = "%s" % self.output_directory_prefix
                        batches[-1].output_directory = "%s" % self.output_directory
                        batches[-1].NFO.add_option_from_nvp_list(NFO_options)
                        for nvp in NFO_options:

                                if self.NFO.option_names.count(nvp[0]) > 0:
                                        i = self.NFO.option_names.index(nvp[0])
                                        if len(self.NFO.option_values[i]) > 1:
                                                if os.path.isdir(nvp[1]) or os.path.isfile(nvp[1]):
                                                        batches[-1].output_directory += "-%s%s" % (nvp[0], os.path.splitext(os.path.basename(nvp[1]))[0])
                                                else:
                                                        batches[-1].output_directory += "-%s%s" % (nvp[0], nvp[1])
                                #otherwise, it is a coupled option, so we can add it freely
                                else:
                                        if os.path.isdir(nvp[1]) or os.path.isfile(nvp[1]):
                                                batches[-1].output_directory += "-%s%s" % (nvp[0], os.path.splitext(os.path.basename(nvp[1]))[0])
                                        else:
                                                batches[-1].output_directory += "-%s%s" % (nvp[0], nvp[1])

                        for IFO_options in self.IFO.get_options_list():
                                batches[-1].IFO.add_option_from_nvp_list(IFO_options)


                        batches[-1].build_run_commands()

                return batches

        ##\brief Split the batch such that the new batch is invariant w.r.t the input NFO name. 
        ##\details Note that it builds also the run specifications of
        ##the new batches. Note also that the run specifications
        ##manually added to the batch will remain in the current
        ##batch, but will not be included in the splitted batches.
        def split_per_selected_NFO_option(self, option_name):

                if len(self.IFO.get_options_list()) == 0:
                        self.IFO.build_options_list(self.dataset, self.association_rules)
                if len(self.NFO.get_options_list()) == 0:
                        self.NFO.build_options_list()

                batches_dict = dict()
                for NFO_options in self.NFO.get_options_list():
                        #first find the option_name in the list, and
                        #look for an existing batch with the
                        #corresponding value. If no one, add a new
                        #batch
                        for nvp in NFO_options:
                                if nvp[0] in option_name and option_name in nvp[0] :
                                        key = nvp[1]
                                        if key not in batches_dict.keys():
                                                batches_dict[key] = BM_Batch()
                                                batches_dict[key].dataset = self.dataset
                                                batches_dict[key].executable_path = self.executable_path
                                                batches_dict[key].association_rules = self.association_rules
                                                batches_dict[key].output_directory_prefix = "%s" % self.output_directory_prefix
                                                batches_dict[key].output_directory = "%s-%s%s" % (self.output_directory, option_name, key)
                                                for IFO_options in self.IFO.get_options_list():
                                                        batches_dict[key].IFO.add_option_from_nvp_list(IFO_options)
                                        batches_dict[key].NFO.add_option_from_nvp_list(NFO_options)
                        
                batches = []
                for key in batches_dict.keys():
                        batches.append(batches_dict[key])
                        batches[-1].build_run_commands()
                return batches

        ##\brief Split the batch such that the new batch is invariant w.r.t the input IFO name. 
        ##\details Note that it builds also the run specifications of
        ##the new batches. Note also that the run specifications
        ##manually added to the batch will remain in the current
        ##batch, but will not be included in the splitted batches.
        def split_per_selected_IFO_option(self, option_name):

                batches_dict = dict()

                if len(self.IFO.get_options_list()) == 0:
                        self.IFO.build_options_list(self.dataset, self.association_rules)
                if len(self.NFO.get_options_list()) == 0:
                        self.NFO.build_options_list()

                i = self.IFO.option_names.index(option_name)
                for IFO_options in self.IFO.get_options_list():
                        key = IFO_options[i][1]
                        if key not in batches_dict.keys():
                                batches_dict[key] = BM_Batch()
                                batches_dict[key].dataset = self.dataset
                                batches_dict[key].executable_path = self.executable_path
                                batches_dict[key].association_rules = self.association_rules
                                short_file_rem = re.search(r'/(\w+)\.?\w*$', key)
                                batches_dict[key].output_directory_prefix = "%s" % self.output_directory_prefix
                                batches_dict[key].output_directory = "%s-%s%s" % (self.output_directory, option_name, short_file_rem.group(1))
                                for NFO_options in self.NFO.get_options_list():
                                        batches_dict[key].NFO.add_option_from_nvp_list(NFO_options)
                        
                        batches_dict[key].IFO.add_option_from_nvp_list(IFO_options)

                batches = []
                for key in batches_dict.keys():
                        batches.append(batches_dict[key])
                        batches[-1].build_run_commands()
                return batches

        ##\brief Split the batch such that the new batch is invariant w.r.t the input option. 
        ##\details Note that it builds also the run specifications of
        ##the new batches. Note also that the run specifications
        ##manually added to the batch will remain in the current
        ##batch, but will not be included in the splitted batches.
        def split_per_selected_option(self, option_name):

                print("Building one batch per input option...")
                if self.IFO.option_names.count(option_name) > 0:
                        return self.split_per_selected_IFO_option(option_name)
                else:
                        return self.split_per_selected_NFO_option(option_name)

        ## Same as previous but do it recursively over a list of option names.
        def split_per_selected_options(self, option_names):
                if len(option_names) == 1:
                        return self.split_per_selected_option(option_names[0])
                elif len(option_names) > 1:
                        batches = []
                        name = option_names.pop()
                        for batch in self.split_per_selected_option(name):   
                                batches.extend(batch.split_per_selected_options(option_names))
                        option_names.append(name)
                        return batches
                        
                else:
                        return [self]


        ## @}
        ## \name Accessing the Runs
        ## @{

        ##\brief Simple access to the directory where the runs of the batch are run.
        ##\details Note that if an option of the executable modifies
        ##the output directory from the current directory, the output
        ##will not be dumped into the batch output directory
        def get_output_directory(self):

                return self.output_directory_prefix + "/" + self.output_directory

        ##\brief Sets a prefix for the output directory where the runs of the batch are run.
        ##\details Useful if the user wishes that the batch directories are created in a different
        ##directory than the current one. 
        def set_output_directory_prefix(self, prefix):

                self.output_directory_prefix = prefix

        ##\brief Sets the output directory, where the runs of the batch are run.
        ##\details As a result, all the outputs from the executable should be written
        ##in the specified directory. Use set_output_directory_prefix for running batches in different
        ##directories but from a different root than the current directory. 
        def set_output_directory(self, output_directory):

                self.output_directory = output_directory

        ##\brief Simple access to the run specification of each run.
        def get_run_commands(self):

                return self.run_specifications

        ## @}
        ## \name Starting the Runs
        ## @{

        ##Print all the run commands from the list of specifications.
        def print_batch(self):

                if not self.is_built:
                        self.build_run_commands()
                        
                for cmd in self.run_specifications.build_run_commands():
                        print(cmd)
                print("")

        ##Return a list of run options for each run in the batch.
        def get_lists_of_run_options(self):

                if not self.is_built:
                        self.build_run_commands()
                        
                return self.run_specifications.get_lists_of_run_options()

        ##\brief Does the runs nb_instances times
        def run(self, nb_instances = 1):

                if not self.is_built:
                        self.build_run_commands()

                self.run_specifications.run(self.output_directory_prefix + "/" + self.output_directory, nb_instances)       

        ##\brief Synonym of run, but the number of instances has no default value.
        def repeat(self, nb_instances):
                self.run(nb_instances)
        

        ##\brief Make one file per execution instead of runnning them.
        ##\details Usefull when using another system for executing all the run.
        def make_scripts(self):

                if not self.is_built:
                        self.build_run_commands()

                short_dir_rem = re.search("([^/]+)$", self.output_directory)
                i = 0
                for cmd in self.run_specifications.build_run_commands():
                        os.system("mkdir -p %s/%s" % (self.output_directory_prefix, self.output_directory))
                        f = open("%s/%s/run_%s_%d.py" % (self.output_directory_prefix, self.output_directory, short_dir_rem.group(1), i), "w")
                        f.write("#!/usr/bin/python\n")
                        f.write("import os\n")
                        f.write("os.system(\"%s\")\n" % cmd)
                        f.close()
                        os.system("chmod u+x %s/%s/run_%s_%d.py" % (self.output_directory_prefix, self.output_directory, short_dir_rem.group(1), i))
                        i += 1

        ## @}
