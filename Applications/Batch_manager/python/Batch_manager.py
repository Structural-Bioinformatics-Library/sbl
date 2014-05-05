#regular expressions
import re

#system dependent 
import sys

#os depedent
import os

##\addPackageComponent{Batch_manager, BM_Dataset ,
##                     Data structure representing a dataset of a batch\, i.e a collection of files to associate to a given run specification.,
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

        def get_directory(self):

                return self.directory
                        

        ##\brief Add a file name to this dataset. 
        ##\details The file must exist.
        def add_data(self, file_name):

                if not os.path.isfile(file_name):
                        print "Error at BM_Datase::add_data File does not exists: " + file_name
                        exit(1)

                self.file_names.append(os.path.abspath(file_name))

        ##Add all file names in the list to this dataset.
        def add_data_from_list(self, file_name_list):

                if not isinstance(file_name_list, list):
                        print "Error at BM_Dataset::add_data_from_list Entry is not a list"
                        exit(1)

                if len(file_name_list) == 0:
                        print "Error at BM_Dataset::add_data_from_list Input list is empty"
                        exit(1)

                if not isinstance(file_name_list[0], str):
                        print "Error at BM_Dataset::add_data_from_list Entry is not a list of strings"
                        exit(1)

                for file_name in file_name_list:
                        self.add_data(file_name)

        ##Add all file names in an input directory matching the input regular expression (default is all) with a possible recursive rule (default is False).
        ##\details The directory must exist.
        def add_data_from_directory(self, directory, file_name_re = ".*", recursive = False):

                if not os.path.isdir(directory):
                        print "Error at BM_Dataset::add_data_from_directory Directory does not exists: " + directory
                        exit(1)

                if not isinstance(file_name_re, str):
                        print "Error at BM_Dataset::add_data_from_directory Entry is not a regular expression"
                        exit(1)

                if not isinstance(recursive, bool):
                        print "Error at BM_Dataset::add_data_from_directory Entry is not a boolean"
                        exit(1)
                                      
                self.directory = os.path.abspath(directory)
                for item in os.listdir(self.directory):
                        if os.path.isfile(os.path.join(directory, item)):
                                if re.search(file_name_re, item):
                                        self.add_data(directory + "/" + item)  
                        elif recursive and os.path.isdir(os.path.join(directory, item)):
                                self.add_data_from_directory(os.path.join(directory, item), file_name_re, recursive)

        ##Remove all the file names matching the regular expression (default is all).
        def remove_data(self, file_name_re = ".*"):   

                if not isinstance(file_name_re, str):
                        print "Error at BM_Dataset::remove_data Entry is not a regular expression"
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
                        print "Error at BM_Dataset::get_data Entry is not a regular expression"
                        exit(1)  

                file_names = []
                for file_name in self.file_names:
                        file_name_rem = re.search(file_name_re, file_name)
                        if file_name_rem:
                                file_names.append(file_name)

                return file_names
        
        ## @}


##\addPackageComponent{Batch_manager, BM_Database ,
##                     Data structure representing a set of datasets of a batch.,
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
                        print "Error at BM_Database::add_dataset Entry is not a dataset"
                        exit(1)  

                self.datasets.append(dataset)

        ##Add all datasets in the list to this database.
        def add_datasets_from_list(self, dataset_list):

                if not isinstance(dataset_list, list):
                        print "Error at BM_Database::add_datasets_from_list Entry is not a list"
                        exit(1)

                if len(dataset_list) == 0:
                        print "Error at BM_Database::add_datasets_from_list Input list is empty"
                        exit(1)

                if not isinstance(dataset_list[0], BM_Dataset):
                        print "Error at BM_Database::add_datasets_from_list Entry is not a list of datasets"
                        exit(1)

                for dataset in dataset_list:
                        self.add_dataset(dataset)

        ##Search recursively in a directory all the files matching the input regular expression, and create one dataset per directory maximally at the input recursion_level
        def add_datasets_from_directory(self, directory, file_name_re = ".*", recursion_level = 0):

                if not os.path.isdir(directory):
                        print "Error at BM_Database::add_datasets_from_directory Directory does not exists: " + directory
                        exit(1)

                if not isinstance(file_name_re, str):
                        print "Error at BM_Database::add_datasets_from_directory Entry is not a regular expression"
                        exit(1)

                if not isinstance(recursion_level, int):
                        print "Error at M_Database::add_datasets_from_directory Entry is not an integer"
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
                                        self.datasets[-1].add_data(f)

        ##Return all the recorded datasets
        def get_datasets(self):

                return self.datasets


        ## @}


##\addPackageComponent{Batch_manager, BM_Dataset_association_rules ,
##                     Associate rule between files of a dataset.,
##                     Associate rule between files of a dataset.
##                       }
class BM_Dataset_association_rules:

        ## \name Built-in Methods
        ## @{

	##Initialize an empty association rule.
	def __init__(self):
                
                #set of modes of associations
                self.association_mode_list = []
                #for each mode, set of regular expressions matching the input files
                self.regular_expressions_list = []

        ## @}
        ## \name Internal Methods
        ## @{

	#Get the association mode.
        def get_association_mode_list(self):

                return self.association_mode_list

	#Get the regular expressions.
        def get_regular_expressions_list(self):

                return self.regular_expressions_list

	#Set the association mode (unary, combinatorial, cartesian-product, common-regex, args).
        def add_association_mode(self, association_mode):

                if association_mode not in ('none', 'unary', 'combinatorial', 'cartesian-product', 'common-regex'):
                        print "Error at BM_Dataset_association_rules::set_association_mode Unknown association mode: " + association_mode
                        exit(1)
                        
                self.association_mode_list.append(association_mode)

	#Set the regular expressions corresponding to the association mode.
        def add_regular_expressions(self, regular_expressions):

                if len(self.association_mode_list) != len(self.regular_expressions_list) + 1:
                        print "Error at BM_Dataset_association_rules::set_regular_expressions No matching association modes corresponding to the input regular expressions"
                        exit(1)

                if self.association_mode_list[-1] in ('none') and len(regular_expressions) != 0:
                        print "Error at BM_Dataset_association_rules::set_regular_expressions none mode but input regular expressions: %d" % len(regular_expressions)
                        exit(1)

                if self.association_mode_list[-1] in ('unary') and len(regular_expressions) != 1:
                        print "Error at BM_Dataset_association_rules::set_regular_expressions unary mode but more than one input regular expression: %d" % len(regular_expressions)
                        exit(1)

                if self.association_mode_list[-1] in ('combinatorial') and len(regular_expressions) != 1:
                        print "Error at BM_Dataset_association_rules::set_regular_expressions combinatorial mode but more than one input regular expression: %d" % len(regular_expressions)
                        exit(1)

                self.regular_expressions_list.append(regular_expressions)


	#Add the null association
        def add_none_association(self):
                
                self.add_rule("none", [])

	#From a line of the specification file, find the regular expression corresponding to the unary mode.
        def add_unary_association(self, line):

                unary_rem = re.search(r'\s*\"(.+)\"\s*', line)
                if not unary_rem:
                        print "Error at BM_Dataset_association_rules::add_unary_association regular expression not found: "  + line
                        exit(1)
                
                self.add_rule("unary", [unary_rem.group(1)])

	#From a line of the specification file, find the regular expression corresponding to the combinatorial mode.
        def add_combinatorial_association(self, line):

                combinatorial_rem = re.search(r'\s*\"(.+)\"\s*', line)
                if not combinatorial_rem:
                        print "Error at BM_Dataset_association_rules::add_combinatorial_association regular expression not found: "  + line
                        exit(1)
                
                self.add_rule("combinatorial", [combinatorial_rem.group(1)])

	#From a line of the specification file, find the regular expressions corresponding to the cartesian-product mode.
        def add_cartesian_product_association(self, line, regular_expressions = []):
                cartesian_product_rem = re.search(r'^\s*\"([^\"]+)\"(.*)', line)
                if not cartesian_product_rem:
                        self.add_rule("cartesian-product", regular_expressions)
                else:
                        regular_expressions.append(cartesian_product_rem.group(1))
                        self.add_cartesian_product_association(cartesian_product_rem.group(2), regular_expressions)

	#From a line of the specification file, find the regular expressions corresponding to the common-regex mode.
        def add_common_regex_association(self, line, regular_expressions = []):
                common_regex_rem = re.search(r'^\s*\"([^\"]+)\"(.*)', line)
                if not common_regex_rem:
                        self.add_rule("common-regex", regular_expressions)
                else:
                        regular_expressions.append(common_regex_rem.group(1))
                        self.add_common_regex_association(common_regex_rem.group(2), regular_expressions)

	#From a line of the specification file, find the association mode and the list of regular expressions, and add them.
        def add_association_from_line(self, line):

                association_rem = re.search(r'\s*(\S)\s+(.+)', line)
                none_association_rem = re.search(r'\s*none\s*', line)
                if not association_rem and not none_association_rem:
                        print "Error at BM_Dataset_association_rules::add_association_from_line Line does not correspond to an association rule: "  + line
                        exit(1)

                if none_association_rem:
                        self.add_none_association()
                if not none_association_rem and association_rem.group(1) in ('unary'):
                        self.add_unary_association(association_rem.group(2))
                elif not none_association_rem and association_rem.group(1) in ('combinatorial'):
                        self.add_combinatorial_association(association_rem.group(2))
                elif not none_association_rem and association_rem.group(1) in ('cartesian-product'):
                        self.add_cartesian_product_association(association_rem.group(2))
                elif not none_association_rem and association_rem.group(1) in ('common-regex'):
                        self.add_common_regex_association(association_rem.group(2))
                elif not none_association_rem:
                        print "Error at BM_Dataset_association_rules::add_association_from_line Unkown association mode: "  + association_rem.group(1)
                        exit(1)

        ## @}
        ## \name Building
        ## @{

	##Add a rule, that is a mode with a corresponding set of regular expressions.
        def add_rule(self, association_mode, regular_expressions):

                self.add_association_mode(association_mode)
                self.add_regular_expressions(regular_expressions)
                        

        ## @}
        ## \name Building Files Tuples
        ## @{
        
	#Return the list of tuples of files in the dataset matching the unary rule.
        def build_input_files_tuples_from_unary_rule(self, dataset, regular_expressions):

                file_names = dataset.get_data(regular_expressions[0])
                tuples = []
                for file_name in file_names:
                        tuples.append([file_name])
                return tuples
        
	#Return the list of tuples of files in the dataset matching the combinatorial rule.
        def build_files_tuples_combinatorially(self, arity, file_names, tuples, index = 0, files_tuple = []):
                
                if len(file_names) > 0 and len(files_tuple) < arity:

                        for i in range(len(file_names)):
                                if i >= index:
                                        files_tuple.append(file_names[i])
                                        if len(files_tuple) == arity:
                                                obj = []
                                                for name in files_tuple:
                                                        obj.append(name)
                                                tuples.append(obj)
                                        else:
                                                self.build_files_tuples_combinatorially(arity, file_names, tuples, i + 1, files_tuple)
                                        files_tuple.pop()
                                
        
	#Return the list of tuples of files in the dataset matching the unary rule.
        def build_input_files_tuples_from_combinatorial_rule(self, arity, dataset, regular_expressions):


                file_names = dataset.get_data(regular_expressions[0])
                tuples = []
                self.build_files_tuples_combinatorially(arity, file_names, tuples)
                return tuples
        
	#Return the list of tuples of files in the dataset matching the cartesian-product rule.
        def build_files_tuples_recursively(self, file_names_list, tuples, files_tuple = []):
                
                if len(file_names_list) > 0:
                        file_names = file_names_list.pop(0)
                        for file_name in file_names:
                                files_tuple.append(file_name)
                                if len(file_names_list) == 0:
                                        obj = []
                                        for file_name in files_tuple:
                                                obj.append(file_name)
                                        tuples.append(obj)
                                else:
                                        self.build_files_tuples_recursively(file_names_list, tuples, files_tuple)
                                files_tuple.pop()
                        file_names_list.insert(0, file_names)
                                        
        
	#Return the list of tuples of files in the dataset matching the cartesian-product rule.
        def build_input_files_tuples_from_cartesian_product_rule(self, dataset, regular_expressions):

                file_names_list = []
                for regex in regular_expressions:
                        file_names_list.append(dataset.get_data(regex))

                tuples = []
                self.build_files_tuples_recursively(file_names_list, tuples)
                return tuples
        
	#Return the list of tuples of files in the dataset matching the cartesian-product rule.
        def build_files_tuples_recursively_with_pattern(self, file_names_list, tuples, pattern, files_tuple = []):
                
                if len(file_names_list) > 0:
                        file_names = file_names_list.pop(0)
                        for file_name in file_names:
                                if re.search(pattern, file_name):
                                        files_tuple.append(file_name)
                                        if len(file_names_list) == 0:
                                                obj = []
                                                for file_name in files_tuple:
                                                        obj.append(file_name)
                                                tuples.append(obj)
                                        else:
                                                self.build_files_tuples_recursively(file_names_list, tuples, files_tuple)
                                        files_tuple.pop()
                        file_names_list.insert(0, file_names)
                                        
        
	#Return the list of tuples of files in the dataset matching the common-regex rule.
        def build_input_files_tuples_from_common_regex_rule(self, dataset, regular_expressions):

                file_names_list = []
                for i in range(len(regular_expressions) - 1):
                        file_names_list.append(dataset.get_data(regular_expressions[i]))

                tuples = []
                file_names_ref = file_names_list.pop(0)
                for file_name_ref in file_names_ref:
                        file_name_ref_rem = re.search(regular_expressions[-1], file_name_ref)
                        if file_name_ref_rem:
                                pattern = file_name_ref_rem.group(1)
                                file_tuple = []
                                file_tuple.append(file_name_ref)
                                for i in range(len(file_names_list)):
                                        found_file = False
                                        for file_name in file_names_list[i]:
                                                file_name_rem = re.search(pattern, file_name)
                                                if not found_file and file_name_rem:
                                                        file_tuple.append(file_name)
                                                        found_file = True
                                                elif found_file and file_name_rem:
                                                        print "Error at BM_Dataset_association_rules::build_input_files_tuples_from_common_regex_rule: not unique file matching common regular expression"
                                                        exit(1)
                                tuples.append(file_tuple)
                                                
                                        
                return tuples
        
	##Return the list of tuples of files in the dataset matching the association rules.
        def build_input_files_tuples(self, arity, dataset):

                if not isinstance(dataset, BM_Dataset):
                        print "Error at BM_Dataset_association_rules::build_input_files_tuples Entry is not a dataset"
                        exit(1)

                tuples = []
                for i in range(len(self.association_mode_list)):
                        if self.association_mode_list[i] in ('none'):
                                tuples.append([])
                        if self.association_mode_list[i] in ('unary'):
                                tuples.extend(self.build_input_files_tuples_from_unary_rule(dataset, self.regular_expressions_list[i]))
                        if self.association_mode_list[i] in ('combinatorial'):
                                tuples.extend(self.build_input_files_tuples_from_combinatorial_rule(arity, dataset, self.regular_expressions_list[i]))
                        elif self.association_mode_list[i] in ('cartesian-product'):
                                tuples.extend(self.build_input_files_tuples_from_cartesian_product_rule(dataset, self.regular_expressions_list[i]))
                        elif self.association_mode_list[i] in ('common-regex'):
                                tuples.extend(self.build_input_files_tuples_from_common_regex_rule(dataset, self.regular_expressions_list[i]))
                        
                return tuples

        ## @}


##\addPackageComponent{Batch_manager, BM_Run_specification_tuple ,
##                     A list of name-value-pairs to specify one run.,
##                     A list of name-value-pairs to specify one run.
##                       }
class BM_Run_specification_tuple:

        ## \name Built-in Methods
        ## @{

	##Initialize an empty run specification.
	def __init__(self, executable_name = ""):

                if not isinstance(executable_name, str):
                        print "Error at BM_Run_specification_tuple::__init__ Entry is not a string"
                        exit(1)

                if executable_name != "" and not os.path.isfile(executable_name):
                        print "Error at BM_Run_specification_tuple::__init__ Input executable is not a file"
                        exit(1)

                self.executable_name = os.path.abspath(executable_name)
                self.nvp_list = []

	##Return the number of specifications.
        def __len__(self):

                return len(self.nvp_list)

        ## @}
        ## \name Parameters
        ## @{

        ##Get the executable file name.
        def get_executable_name(self):

                return self.executable_name

        ##Set the executable file name.
        def set_executable_name(self, executable_name):

                if not os.path.isfile(executable_name):
                        print "Error at BM_Run_specification_tuple::set_executable_name File does not exists: " + executable_name
                        exit(1)

                self.executable_name = os.path.abspath(executable_name)

        ## @}
        ## \name Options
        ## @{

        ##Add the option name for an input option with a given value. If no value is given, it is an implicit value (for example, a boolean)
        def add_option(self, name, value = ""):
                if value == "":
                        self.nvp_list.append([name])
                else:
                        self.nvp_list.append([name, value])

                return self

        ##Add the option name for an input file option with a given value. If no value is given, it is an implicit value (for example, a boolean)
        def add_file_option(self, name, value = ""):
                self.nvp_list.append([name, os.path.abspath(value)])
                return self

        ##Add the option name for an input file.
        def build_run_command(self):
                
                cmd = self.executable_name
                for nvp in self.nvp_list:
                        if len(nvp[0]) == 1:
                                cmd += " -" + nvp[0]
                        else:
                                cmd += " --"+ nvp[0]
                        if len(nvp) > 1:
                                cmd += " " + nvp[1]
                return cmd

        ##Run the specified command.
        def run(self):
                print "Running : " + self.build_run_command()                
                os.system(self.build_run_command())

        ## @}


##\addPackageComponent{Batch_manager, BM_Run_specification_ensemble ,
##                     A list of run specifications.,
##                     A list of run specifications.
##                       }
class BM_Run_specification_ensemble:

        ## \name Built-in Methods
        ## @{

	##Initialize an empty run specification ensemble.
	def __init__(self):

                self.run_specification_tuples = []

	##Return the number of specifications.
        def __len__(self):

                return len(self.run_specification_tuples)

        ## @}
        ## \name Runs
        ## @{

        ##Add the option name for an input option with a given value. If no value is given, it is an implicit value (for example, a boolean)
        def add_run_specification(self, run_specification):
                if not isinstance(run_specification, BM_Run_specification_tuple):
                        print "Error at BM_Run_specification_ensemble::add_run_specification Input is not a run specification tuple type"
                        exit(1)
                self.run_specification_tuples.append(run_specification)             

        ##Build all the run commands of the run specifications and return a list containing them
        def build_run_commands(self):
                
                cmds = []
                for run_specification in  self.run_specification_tuples:
                        cmds.append(run_specification.build_run_command())
                return cmds      

        ##Run all the specifications
        def run(self, output_directory, nb_instances = 1):
                
                if not os.path.isdir(output_directory):
                        os.system("mkdir -p " + output_directory)
                cwd = os.path.abspath(os.getcwd())
                os.chdir(output_directory)                        
                for run_specification in  self.run_specification_tuples:
                        print "Running : " + run_specification.build_run_command() 
                        for i in range(nb_instances):
                                if nb_instances > 1:
                                        os.system("mkdir " + output_directory + "/tmp_batch")
                                        os.chdir(output_directory +  "/tmp_batch")

                                os.system(run_specification.build_run_command())

                                if nb_instances > 1:
                                        for item in os.listdir(output_directory +  "/tmp_batch"):
                                                if os.path.isdir(output_directory + "/tmp_batch/" + item):
                                                        os.system("mv " + output_directory +  "/tmp_batch/" + item + " " + output_directory)
                                                elif os.path.isfile(output_directory + "/tmp_batch/" + item):
                                                        file_name_with_ext_rem = re.search(r'^(.+)\.(\w+)$', item)
                                                        os.system("mv %s/%s/%s %s/%s_instance_%d.%s" % (output_directory, "tmp_batch", item, output_directory, file_name_with_ext_rem.group(1), i,  file_name_with_ext_rem.group(2)))
                                                        
                                        os.chdir(output_directory)
                                        os.system("rm -rf " + output_directory + "/tmp_batch")
                os.chdir(cwd)

        ## @}



##\addPackageComponent{Batch_manager, BM_NFO_set,
##                     Group a set of non file option values under one option name.,
##                     Group a set of non file option values under one option name.
##                       }
class BM_NFO_set:

        ## \name Built-in Methods
        ## @{

	##Initialize an empty option.
	def __init__(self):

                self.option_names = []

                self.option_values = []

        ## @}
        ## \name Making the options
        ## @{

        def add_option_from_value(self, name, value):

                self.option_names.append(name)
                self.option_values.append([value])


        def add_option_from_list(self, name, values):

                self.option_names.append(name)
                self.option_values.append(values)

        def add_option_from_string(self, string):
                name_rem = re.search(r'^\s*(\w+)\s*$', string)
                nvp_rem = re.search(r'^\s*(\w+)\s+(.*)', string)
                if name_rem:
                        self.option_names.append(name_rem.group(1))
                        self.option_values.append([""])
                elif nvp_rem:
                        self.option_names.append(nvp_rem.group(1))
                        self.option_values.append([])
                        is_value = True
                        values = nvp_rem.group(2)
                        while is_value:
                                value_rem = re.search(r'(\S+)\s*,(.*)', values)
                                if not value_rem:
                                        value_rem = re.search(r'(\S+)', values)
                                        if value_rem:
                                                is_value = False
                                                self.option_values[-1].append(value_rem.group(1))
                                else:
                                        self.option_values[-1].append(value_rem.group(1))
                                        values = value_rem.group(2)


        def get_options_list_recursive(self, options_list, index, options = []):

                if index == len(self.option_names):
                        opt = []
                        for option in options:
                                opt.append(option)
                        options_list.append(opt)
                else:
                        for option_value in self.option_values[index]:
                                options.append([self.option_names[index], option_value])
                                self.get_options_list_recursive(options_list, index + 1, options)
                                options.pop()

        def get_options_list(self):

                options_list = []
                self.get_options_list_recursive(options_list, 0)
                return options_list

        ## @}


##\addPackageComponent{Batch_manager, BM_IFO_set,
##                     Set of input file options with multiple values.,
##                     This data structure provides the method get_options_list allowing to return all possible tuples of input files for a run.
##                       }
class BM_IFO_set:

        ## \name Built-in Methods
        ## @{

	##Initialize an empty option.
	def __init__(self):

                self.option_names = []

        ## @}
        ## \name Making the options
        ## @{

        def add_option_name(self, option_name):

                self.option_names.append(option_name)

        def get_options_list(self, dataset, association_rules):

                files_tuples = association_rules.build_input_files_tuples(len(self.option_names), dataset)
                options_list = []
                for files_tuple in files_tuples:
                        ifo = []
                        i = 0
                        for file_name in files_tuple:
                                ifo.append([self.option_names[i], file_name])
                                i += 1
                        options_list.append(ifo)
                return options_list

        ## @}


##\addPackageComponent{Batch_manager, BM_Batch,
##                     Definition of a batch with a daset\, and a run specification.,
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
	def __init__(self):

                self.association_rule = BM_Dataset_association_rules()

                self.dataset = BM_Dataset()

                self.executable_name = ""

                self.IFO = BM_IFO_set()

                self.NFO = BM_NFO_set()

                self.run_specifications = BM_Run_specification_ensemble()

                self.is_built = False

                self.output_directory = "%s" % (os.getcwd())


        ##\endcond

        ## @}
        ## \name Loading
        ## @{

	##Set the current dataset from an existing dataset.
        def set_dataset(self, dataset):

                if not isinstance(dataset, BM_Dataset):
                        print "Error at BM_Batch::set_dataset Entry is not a dataset"
                        exit(1)

                self.dataset = dataset

	##Add a simple run specification to the batch.
        def add_run_specification(self, run_specification):

                if not isinstance(run_specification, BM_Run_specification_tuple):
                        print "Error at BM_Batch::add_run_specification Entry is not a run specification"
                        exit(1)

                self.run_specifications.add_run_specification(run_specification)

	##\brief Load the dataset from a directory.
        ##\details Only the files for which the regular expression
        ##file_name_re is found are loaded (all files are loaded by
        ##default). The recursive tag checks that the subdirectories
        ##of this directory are also included in the dataset (default
        ##is False).
        def load_dataset(self, directory, file_name_re = ".*", recursive = False):

                self.dataset.add_data_from_directory(directory, file_name_re, recursive)

	##\brief Load the specification of the runs from a specification file.
        ##\details The specification file is parsed and four keywords
        ##are recognized:
        ##
        ## \li EXECUTABLE \<executable-path\> : determines the path to the executable to run,
        ##
        ## \li IFO-REGEX : determines how to associate the input files of the dataset for each run (see BM_Dataset_association_rules),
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

                print "Loading the run specification..."
                self.output_directory = ""
                self.executable_name = ""
                self.NFO = BM_NFO_set()
                self.IFO = BM_IFO_set()

                if not os.path.isfile(file_name):
                        print "Error at BM_Batch::load_run_specification File does not exists: " + file_name
                        exit(1)

                f = open(file_name, 'r')
                #get first the executable name, then the options
                for line in f:
                        if re.search(r'[^\s\n]', line):
                                executable_name_rem = re.search(r'\s*EXECUTABLE\s+(.+)\n', line)
                                rule_rem = re.search(r'\s*IFO-REGEX\s+(.+)\n', line)
                                IFO_rem = re.search(r'\s*IFO\s+(.+)\n', line)
                                NFO_rem = re.search(r'\s*NFO\s+(.+)\n', line)
                                EXO_rem = re.search(r'\s*EXO\s+(.+)\n', line)
                                if executable_name_rem:
                                        self.executable_name = executable_name_rem.group(1)
                                        short_name_rem = re.search(r'/([^/]+)\.', self.executable_name)
                                        short_dir_rem = re.search(r'/(\w+)$', self.dataset.get_directory())
                                        self.output_directory = "%s/%s-%s" % (os.getcwd(), short_name_rem.group(1), short_dir_rem.group(1))
                                elif rule_rem:
                                        self.association_rule.add_association_from_line(rule_rem.group(1))
                                elif IFO_rem:
                                        self.IFO.add_option_name(IFO_rem.group(1))
                                elif NFO_rem:
                                        self.NFO.add_option_from_string(NFO_rem.group(1))

                f.close()


        ## @}
        ## \name Building the Runs
        ## @{

        ##Builds the run specifications of each run of the batch, and return them.
        def build_run_commands(self):

                if not self.is_built:
                        
                        print "Building the batch from the whole..."
                        for IFO_options in self.IFO.get_options_list(self.dataset, self.association_rule):
                                for NFO_options in self.NFO.get_options_list():
                                        run_spec_tuple = BM_Run_specification_tuple()
                                        run_spec_tuple.set_executable_name(self.executable_name)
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

                print "Building one batch per IFO tuple..."
                batches = []
                for IFO_options in self.IFO.get_options_list(self.dataset, self.association_rule):
                        batches.append(BM_Batch())
                        batches[-1].output_directory = "%s" % self.output_directory
                        for nvp in IFO_options:
                                short_file_rem = re.search(r'/(\w+)\.?\w*$', nvp[1])
                                batches[-1].output_directory += "-%s%s" % (nvp[0], short_file_rem.group(1))

                        for NFO_options in self.NFO.get_options_list():
                                run_spec_tuple = BM_Run_specification_tuple()
                                run_spec_tuple.set_executable_name(self.executable_name)
                                for nvp in IFO_options:
                                        run_spec_tuple.add_option(nvp[0], nvp[1])
                                for nvp in NFO_options:
                                        run_spec_tuple.add_option(nvp[0], nvp[1])
                                batches[-1].run_specifications.add_run_specification(run_spec_tuple)
                        batches[-1].is_built = True

                return batches

        ##\brief Split the batch such that each new batch is invariant w.r.t the NFO. 
        ##\details Note that it builds also the run specifications of
        ##the new batches. Note also that the run specifications
        ##manually added to the batch will remain in the current
        ##batch, but will not be included in the splitted batches.
        def split_per_NFO(self):

                print "Building one batch per NFO tuple..."
                batches = []
                for NFO_options in self.NFO.get_options_list():
                        batches.append(BM_Batch())
                        batches[-1].output_directory = "%s" % self.output_directory
                        for nvp in NFO_options:
                                i = self.NFO.option_names.index(nvp[0])
                                if len(self.NFO.option_values[i]) > 1:
                                        batches[-1].output_directory += "-%s%s" % (nvp[0], nvp[1])           
                        for IFO_options in self.IFO.get_options_list(self.dataset, self.association_rule):
                                run_spec_tuple = BM_Run_specification_tuple()
                                run_spec_tuple.set_executable_name(self.executable_name)
                                for nvp in IFO_options:
                                        run_spec_tuple.add_option(nvp[0], nvp[1])
                                for nvp in NFO_options:
                                        run_spec_tuple.add_option(nvp[0], nvp[1])
                                batches[-1].run_specifications.add_run_specification(run_spec_tuple)
                        batches[-1].is_built = True

                return batches


        ## @}
        ## \name Accessing the Runs
        ## @{

        ##\brief Simple access to the directory where the runs of the batch are run.
        ##\details Note that if an option of the executable modifies
        ##the output directory from the current directory, the output
        ##will not be dumped into the batch output directory
        def get_output_directory(self):

                return self.output_directory

        ##\brief Simple access to the run specification of each run.
        def get_run_commands(self):

                return self.run_specifications

        ## @}
        ## \name Starting the Runs
        ## @{

        def run(self, nb_instances = 1):

                if not self.is_built:
                        self.build_run_commands()

                self.run_specifications.run(self.output_directory, nb_instances)
        

        ## @}
