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

	##Initialize an empty dataset with possibly a name.
	def __init__(self, dataset_name = "dataset"):

                self.dataset_name = dataset_name
                self.file_names = []

	##Return the number of files recorded in the dataset.
	def __len__(self):

                return len(self.file_names)

        ## @}
        ## \name Parameters
        ## @{

        ##Name of this dataset.
        def get_dataset_name(self):

                return self.dataset_name

        ##Set this dataset name.
        def set_dataset_name(self, dataset_name):

                self.dataset_name = dataset_name

        ## @}
        ## \name Manipulating Data
        ## @{

        ##\brief Add a file name to this dataset. 
        ##\details The file must exist.
        def add_data(self, file_name):

                if not os.path.isfile(file_name):
                        print "Error at BM_Datase::add_data File does not exists: " + file_name
                        exit(1)

                self.file_names.append(os.path.abspath(file_name))

        ##Add all file names in the list to this dataset.
        def add_data_from_list(self, file_name_list):

                for file_name in file_name_list:
                        self.add_data(file_name)

        ##Add all file names in an input directory matching the input regular expression (default is all) with a possible recursive rule (default is False).
        ##\details The directory must exist.
        def add_data_from_directory(self, directory, file_name_re = ".*", recursive = False):

                if not os.path.isdir(directory):
                        print "Error at BM_Datase::add_data_from_directory Directory does not exists: " + directory
                        exit(1)
                                       
                for (dir_path, dir_names, file_names) in os.walk(directory):
                        for file_name in file_names:
                                file_name_rem = re.search(file_name_re, file_name)
                                if file_name_rem:
                                        self.add_data(dir_path + "/" + file_name)
                if recursive:
                        for dir_name in dir_names:
                                self.add_data_from_directory(dir_path + "/" + dir_name, recursive, file_name_re)   

        ##Remove all the file names matching the regular expression (default is all).
        def remove_data(self, file_name_re = ".*"):     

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
	def __init__(self, database_name = "database"):

                self.database_name = database_name
                self.datasets = []

	##Return the number of datasets recorded in the database.
	def __len__(self):

                return len(self.datasets)

        ## @}
        ## \name Parameters
        ## @{

        ##Name of this database.
        def get_database_name(self):

                return self.database_name

        ##Set this database name.
        def set_database_name(self, database_name):

                self.database_name = database_name

        ## @}
        ## \name  Manipulating Datasets
        ## @{

        ##Add a dataset to this database.
        def add_dataset(self, dataset):

                self.datasets.append(database)

        ##Add all datasets in the list to this database.
        def add_datasets_from_list(self, dataset_list):

                for dataset in dataset_list:
                        self.add_dataset(dataset)

        ##Add all datasets from the input specification file.
        def add_datasets_from_specification_file(self, specification_file_name):

                print specification_file_name


        ## @}


##\addPackageComponent{Batch_manager, BM_Dataset_association_rules ,
##                     Associate rule between files of a dataset.,
##                     Associate rule between files of a dataset.
##                       }
class BM_Dataset_association_rules:

        ## \name Built-in Methods
        ## @{

	##Initialize an empty association rule.
	def __init__(self, association_rule_name = "association_rule"):
                
                #name of the association rules
                self.association_rule_name = association_rule_name
                #number of input files of a program
                self.arity = 0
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

	#Set the association mode (unary, cartesian-product, common-regex, args).
        def add_association_mode(self, association_mode):

                if association_mode not in ('unary', 'cartesian-product', 'common-regex'):
                        print "Error at BM_Dataset_association_rules::set_association_mode Unknown association mode: " + association_mode
                        exit(1)

                if association_mode in ('unary') and self.arity != 1:
                        print "Error at BM_Dataset_association_rules::set_association_mode unary association mode but arity different from 1: " % (self.arity)
                        exit(1)

                if association_mode in ('cartesian-product', 'common-regex') and self.arity < 2:
                        print "Error at BM_Dataset_association_rules::set_association_mode %s association mode but arity different from 1: %d" % (association_mode, self.arity)
                        exit(1)
                        
                self.association_mode_list.append(association_mode)

	#Set the regular expressions corresponding to the association mode.
        def add_regular_expressions(self, regular_expressions):

                if len(self.association_mode_list) != len(self.regular_expressions_list) + 1:
                        print "Error at BM_Dataset_association_rules::set_regular_expressions No matching association modes corresponding to the input regular expressions"
                        exit(1)

                if self.association_mode_list[-1] in ('unary') and len(regular_expressions) != 1:
                        print "Error at BM_Dataset_association_rules::set_regular_expressions unary mode but more than one input regular expression: %d" % len(regular_expressions)
                        exit(1)

                if self.association_mode_list[-1] in ('cartesian-product') and  len(regular_expressions) != self.arity:
                        print "Error at BM_Dataset_association_rules::set_regular_expressions cartesian-product mode but number of input regular expression does not match the arity: %d"  % len(regular_expressions)
                        exit(1)

                if self.association_mode_list[-1] in ('common-regex') and  len(regular_expressions) != self.arity + 1:
                        print "Error at BM_Dataset_association_rules::set_regular_expressions common-regex mode but number of input regular expression does not match the arity + 1: %d"  % len(regular_expressions)
                        exit(1)

                self.regular_expressions_list.append(regular_expressions)

	#From a line of the specification file, find the regular expression corresponding to the unary mode.
        def add_unary_association(self, line):

                unary_rem = re.search(r'\s*\"(.+)\"\s*', line)
                if not unary_rem:
                        print "Error at BM_Dataset_association_rules::add_unary_association regular expression not found: "  + line
                        exit(1)
                
                self.add_rule("unary", [unary_rem.group(1)])

	#From a line of the specification file, find the regular expressions corresponding to the cartesian-product mode.
        def add_cartesian_product_association(self, line, regular_expressions = []):
                if len(regular_expressions) == self.arity:
                        self.add_rule("cartesian-product", regular_expressions)
                else:                      
                        cartesian_product_rem = re.search(r'^\s*\"([^\"]+)\"(.*)', line)
                        if not cartesian_product_rem:
                                print "Error at BM_Dataset_association_rules::add_cartesian_product_association regular expression not found: "  + line
                                exit(1)

                        regular_expressions.append(cartesian_product_rem.group(1))
                        self.add_cartesian_product_association(cartesian_product_rem.group(2), regular_expressions)

	#From a line of the specification file, find the regular expressions corresponding to the common-regex mode.
        def add_common_regex_association(self, line, regular_expressions = []):

                if len(regular_expressions) == self.arity + 1:
                        self.add_rule("common-regex", regular_expressions)
                else:
                        common_regex_rem = re.search(r'^\s*\"([^\"]+)\"(.*)', line)
                        if not common_regex_rem:
                                print "Error at BM_Dataset_association_rules::add_common_regex_association regular expression not found: "  + line
                                exit(1)

                        regular_expressions.append(common_regex_rem.group(1))
                        self.add_common_regex_association(common_regex_rem.group(2), regular_expressions)

	#From a line of the specification file, find the association mode and the list of regular expressions, and add them.
        def add_association_from_line(self, line):

                association_rem = re.search(r'\s*(\S)\s+(.+)', line)
                if not association_rem:
                        print "Error at BM_Dataset_association_rules::add_association_from_line Line does not correspond to an association rule: "  + line
                        exit(1)

                if association_rem.group(1) in ('unary'):
                        self.add_unary_association(association_rem.group(2))
                elif association_rem.group(1) in ('cartesian-product'):
                        self.add_cartesian_product_association(association_rem.group(2))
                elif association_rem.group(1) in ('common-regex'):
                        self.add_common_regex_association(association_rem.group(2))
                else:
                        print "Error at BM_Dataset_association_rules::add_association_from_line Unkown association mode: "  + association_rem.group(1)
                        exit(1)

        ## @}
        ## \name Load Rules
        ## @{

        ## @}
        ## \name Arity
        ## @{

	##Access to the number of input files of the program.
        def get_arity(self):
                if arity < 1:
                        print "Error at BM_Dataset_association_rules::get_arity Arity must be a positive integer: " + arity
                        exit(1)
                return self.arity

	##Set the number of input files of the program.
        def set_arity(self, arity):
                if not isinstance(arity, int) or arity < 1:
                        print "Error at BM_Dataset_association_rules::get_arity Arity must be a positive integer: " + arity
                        exit(1)
                self.arity = arity

	##Add a rule, that is a mode with a corresponding set of regular expressions.
        def add_rule(self, association_mode, regular_expressions):

                self.add_association_mode(association_mode)
                self.add_regular_expressions(regular_expressions)
                

	##Read the association rules from a specification file.
        def load_from_file(self, file_name):

                self.arity = 0
                self.association_mode_list = []
                self.regular_expressions_list = []

                if not os.path.isfile(file_name):
                        print "Error at BM_Dataset_association_rules::add_associations_from_specification_file File does not exists: " + file_name
                        exit(1)

                f = open(file_name, 'r')
                for line in f:
                        if self.arity == 0:
                                arity_rem = re.search(r'arity\s+(\d+)', line)
                                if arity_rem:
                                        self.set_arity(int(arity_rem.group(1)))
                        else:
                                self.add_association_from_line(line)
                        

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
                                self.build_files_tuples_recursively_with_pattern(file_names_list, tuples, pattern)
                                        
                return tuples
        
	##Return the list of tuples of files in the dataset matching the association rules.
        def build_input_files_tuples(self, dataset):

                if not isinstance(dataset, BM_Dataset):
                        print "Error at BM_Dataset_association_rules::build_input_files_tuples Entry is not a dataset"
                        exit(1)

                tuples = []
                for i in range(len(self.association_mode_list)):
                        if self.association_mode_list[i] in ('unary'):
                                tuples.extend(self.build_input_files_tuples_from_unary_rule(dataset, self.regular_expressions_list[i]))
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
	def __init__(self, run_specification_name = "run_specification"):

                self.run_specification_name = run_specification_name

        ## @}


##\addPackageComponent{Batch_manager, BM_Run_specification_ensemble ,
##                     A list of run specifications.,
##                     A list of run specifications.
##                       }
class BM_Run_specification_ensemble:

        ## \name Built-in Methods
        ## @{

	##Initialize an empty run specification ensemble.
	def __init__(self, run_specification_ensemble_name = "run_specification_ensemble"):

                self.run_specification_ensemble_name = run_specification_ensemble_name

        ## @}



##\addPackageComponent{Batch_manager, BM_Batch_varying_IFO,
##                     Definition of a batch with a daset\, an association rule and a run specification where only IFO vary.,
##                     Definition of a batch with a daset\, an association rule and a run specification where only IFO vary.
##                       }
class BM_Batch_varying_IFO:

        ## \name Built-in Methods
        ## @{

	##Initialize an empty batch.
	def __init__(self, batch_name = "batch"):

                self.batch_name = batch_name

        ## @}

##\addPackageComponent{Batch_manager, BM_Batch_varying_NFO,
##                     Definition of a batch with a daset\, an association rule and a run specification where only NFO vary.,
##                     Definition of a batch with a daset\, an association rule and a run specification where only NFO vary.
##                       }
class BM_Batch_varying_NFO:

        ## \name Built-in Methods
        ## @{

	##Initialize an empty batch.
	def __init__(self, batch_name = "batch"):

                self.batch_name = batch_name

        ## @}

##\addPackageComponent{Batch_manager, Batch_manager,
##                     Manage batches by creating them\, running\, etc..,
##                     Manage batches by creating them\, running\, etc..
##                       }
class BM_Batch_manager:

        ## \name Built-in Methods
        ## @{

	##Initialize the batch manager.
	def __init__(self):
                print "nothing"

        ## @}

#TODO: ADD all-tuples RULE, THAT ENSURE THAT ANY RETURNED TUPLE IS UNIQUE DISRESPECT THE ORDER OF FILES IN THE TUPLE

#TODO: for common-regex: put an assertion such that there is a unique set of files matching the common-regex, for a given file.


#Testing

dataset = BM_Dataset()

print dataset.get_dataset_name()
dataset.add_data_from_directory("/run/netsop/u/sop-nas2a/vol/home_abs/tdreyfus/mols_archives/LoConte_Janin_JMB99", ".*pdb")
print len(dataset)
print dataset.get_data()

database = BM_Database()

database.add_dataset(dataset)
print len(database)

rules = BM_Dataset_association_rules()

rules.load_from_file("spec.txt")
tuples = rules.build_input_files_tuples(dataset)
print tuples
