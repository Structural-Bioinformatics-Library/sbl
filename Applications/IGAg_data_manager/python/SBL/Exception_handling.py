# file Exception_handling.py

import os.path

# Used for pretty printing
INDENT_BASE = "    "

##\sbl_add_package_internal_class{IGAg_data_manager, 
##                            \class Exception_handling::Exception_handler_base 
##                            \brief Contains the common features of all exception handler classes.
##                             }
class Exception_handler_base(object):

    def __init__(self, fh):
        # Dictionary of dictionaries of lists indexed by file name
        # Each entry contains a dictionary of exceptions indexed by exception name 
        # which contains a list of exceptions of a given type for a given file
        self.exception_container = {}
        # file names for which no exception has been raised
        self.safe_file_names = set()
        self.file_handler = fh

    ## for pretty printing
    def _pretty_print_dict(self, dico):
        # faster than chains concatenations
        res = []
        for elt in dico:
            res.append("%s%s -> %s\n" % (INDENT_BASE*2, elt, str(dico[elt])))
        return ''.join(res)
        
    ## Add a file name before analysis. It will be removed if responsible for exceptions
    def add_file_name(self, name):
        self.safe_file_names.add(name)

    ## Store exceptions in a dictionary and updates the corresponding exceptions counter
    def record(self, exception):
        # get the name of the exception class
        exception_name = exception.__class__.__name__
        # delete from list since it is responsible for an exception
        self.safe_file_names.discard(exception.file_name)

        # store the exceptions indexed by exception name and file name
        # also update the counter of exceptions per file
        if exception.file_name in self.exception_container:
            if exception_name in self.exception_container[exception.file_name]:
                self.exception_container[exception.file_name][exception_name].append(exception)
            else:
                self.exception_container[exception.file_name][exception_name] = [exception]
        else:
            self.exception_container[exception.file_name] = {}
            self.exception_container[exception.file_name][exception_name] = [exception]
            
    ## Return a dictionnary containing the number of exception of each type raised
    def _count_exception_types(self):
        # count for each exception type
        counts = {}
        for fname in self.exception_container:
            for exc_name in self.exception_container[fname]:
                if exc_name in counts:
                    counts[exc_name] += len(self.exception_container[fname][exc_name])
                else:
                    counts[exc_name] = len(self.exception_container[fname][exc_name])
        return counts

    ## return a dictionnary containing the number of exception of each type raised if an exception occurs several ti;es in a file, it is counted only once
    def _count_exception_types_one_per_file(self):
        # counts for each exception type (at most one per file)
        counts = {}
        found = set()
        for fname in  self.exception_container:
            for exc_name in  self.exception_container[fname]:
                # do not increment if this exception was already 
                # found in the same file
                if (fname, exc_name) not in found:
                    if exc_name in counts:
                        counts[exc_name] += 1
                    else:
                        counts[exc_name] = 1
        return counts

    ## Generic counter for fields in a specific exception (e.g. comments in Regexp_exceptions)
    def _count_stuff(self, exception_name, field_selector):
        counts = {}
        for fname in self.exception_container:
            for exc_name in self.exception_container[fname]:
                if exc_name == exception_name:
                    for exc in self.exception_container[fname][exc_name]:
                        val = field_selector(exc)
                        if val in counts:
                            counts[val] += 1
                        else:
                            counts[val] = 1
        return counts

    ## \brief Generic counter for fields in a specific exception (e.g. comments in Regexp_exceptions)        
    ## \details If one of them occurs several time sin a file, it is only counted once
    def _count_stuff_one_per_file(self, exception_name, field_selector):
        counts = {}
        found = set()
        for fname in self.exception_container:
            for exc_name in self.exception_container[fname]:
                if exc_name == exception_name:
                    for exc in self.exception_container[fname][exc_name]:
                        val = field_selector(exc)
                        key = (fname, val) 
                        if key not in found:
                            if val in counts:
                                counts[val] += 1
                            else:
                                counts[val] = 1
                            found.add(key)
        return counts

    ## Print the exception count
    def _print_report_summary(self, title):
        exc_counts =  self._count_exception_types()
        exc_counts_file = self._count_exception_types_one_per_file()
        self.file_handler.write("\n## %s\n" % title)
        self.file_handler.write("#"*30 + "\n")
        self.file_handler.write( "# Exception type Counts:\n")
        for name in exc_counts:
            self.file_handler.write("%s%s: %s\n" % (INDENT_BASE, name, exc_counts[name]))
        self.file_handler.write( "# Exception type Counts per file:\n")
        for name in exc_counts_file:
            self.file_handler.write("%s%s: %s\n" % (INDENT_BASE, name, exc_counts_file[name]))
        self.file_handler.write("# Files with at least one exception: %s\n" % len(self.exception_container))

    ## Print the report associated with every exception the function in parameter allows to fine-tune the information to be displayed
    def _print_report_exceptions(self, function):
        self.file_handler.write("\n#%%%%%%%%%%%%%%%%%%%%%%%%%%%\n")
        self.file_handler.write( "## Summary per file:\n")
        # dictionary of dictionaries indexed by exception name
        for file_name in self.exception_container:
            self.file_handler.write("#%s\n" % file_name)
            cont = self.exception_container[file_name]
            # dictionary of exceptions indexed by file name
            for exc_name in cont:
                # list of exception per file
                for exception in cont[exc_name]:
                    # display exception
                    self.file_handler.write(function(exception) + "\n")
                self.file_handler.write("--\n")
            self.file_handler.write(" \n")

    def __str__(self):
        return ("Exception_handler_base:\n" +
                "%sexception_container:{\n%s%s}\n" % (INDENT_BASE, INDENT_BASE*2, 
                                                      self._pretty_print_dict(self.exception_container)) +
                "%sfile_handler:%s" % (INDENT_BASE, self.file_handler))

    def __repr__(self):
        return "Exception_handler_base(exception_container=%r, file_handler=%r)\n" % \
            (self.exception_container, self.file_handler)


##\sbl_add_package_internal_class{IGAg_data_manager, 
##                             \class Exception_handling::Special_exception_handler
##                             \brief Recording special exceptions.}
class Special_exception_handler(Exception_handler_base):

    def generate_report(self):
        super(Special_exception_handler, self)._print_report_summary("Special exceptions:")
        super(Special_exception_handler, self)._print_report_exceptions(lambda x: str(x))
    def __str__(self):
        return ("Special_exception_handler:\n" +
                "%sexception_container:{\n%s%s}\n" % (INDENT_BASE, INDENT_BASE*2, 
                                                      self._pretty_print_dict(self.exception_container)) +
                "%sfile_handler:%s" % (INDENT_BASE, self.file_handler))

    def __repr__(self):
        return "Special_exception_handler(exception_container=%r, file_handler=%r)\n" % \
            (self.exception_container, self.file_handler)


##\sbl_add_package_internal_class{IGAg_data_manager, 
##                             \class Exception_handling::Parsing_exception_handler
##                             \brief Recording the exceptions found while parsing.
##                             \details Records the exceptions which happend when
##    parsing the files. See class IMGT_parser in IMGT_parser.py
##    \extends Exception_handler_base
##    }
class Parsing_exception_handler(Exception_handler_base):

    def __init__(self, fh):
        super(Parsing_exception_handler, self).__init__(fh)
  
    def record(self, exception):
        super(Parsing_exception_handler, self).record(exception)
                    
    def generate_report(self):
        comment_counts = self._count_stuff("Regexp_exception", lambda x: x.comment)
        comment_counts_file = self._count_stuff_one_per_file("Regexp_exception", lambda x: x.comment)
        super(Parsing_exception_handler, self)._print_report_summary("Parsing exceptions:")
        self.file_handler.write("# Regexp comment count:\n")
        for comment in comment_counts:
            self.file_handler.write("%s<%s>: %s\n" % (INDENT_BASE, comment, comment_counts[comment]))
        self.file_handler.write("# Regexp comment count per file:\n")
        for comment in comment_counts_file:
            self.file_handler.write("%s<%s>: %s\n" % (INDENT_BASE,comment, comment_counts_file[comment]))
        super(Parsing_exception_handler, self)._print_report_exceptions(lambda x: str(x))
                
    def __str__(self):
        return "Parsing_exception_handler:\n" + super(Parsing_exception_handler, self).__str__() 

    def __repr__(self):
        return "Parsing_exception_handler()\n"  + "%s" % super(Parsing_exception_handler, self).__repr__()
                

##\sbl_add_package_internal_class{IGAg_data_manager, 
##                             \class Exception_handling::Post_processing_exception_handler
##                              \brief To record the excecptions found.
##                              \details Records the exceptions which happend 
##    when post-processing the files. See Post_processing.py 
##    \extends Exception_handler_base
##    }
class Post_processing_exception_handler(Exception_handler_base):

    def __init__(self, fh):
        super(Post_processing_exception_handler, self).__init__(fh)
       
    def record(self, exception):
        super(Post_processing_exception_handler, self).record(exception)
            
    def generate_report(self):
        stoich_counts = self._count_stuff("Stoichiometry_exception", lambda x: x.code )
        numbering_counts = self._count_stuff("Numbering_exception", lambda x: x.code)
        numbering_counts_file = self._count_stuff_one_per_file("Numbering_exception", lambda x: x.code)
        super(Post_processing_exception_handler, self)._print_report_summary("Post_processing exceptions:")
        self.file_handler.write("# Stoichiometry code count (Receptor(s), H chain(s), L chain(s), ligand chain(s)):\n" + \
                                "%sN: Not enough, O: Ok, T: Too many\n" % INDENT_BASE)
    
        for code in stoich_counts:
            self.file_handler.write("%s%s: %s\n" % (INDENT_BASE, code, stoich_counts[code]))
        self.file_handler.write("# Numbering code count:\n")
        for code in numbering_counts:
            self.file_handler.write("%s%s: %s\n" % (INDENT_BASE, code, numbering_counts[code]))
        self.file_handler.write("# Numbering code count per file:\n")
        for code in numbering_counts_file:
            self.file_handler.write("%s%s: %s\n" % (INDENT_BASE, code, numbering_counts_file[code]))
        
        super(Post_processing_exception_handler, self)._print_report_exceptions(lambda x: str(x))
     
    def __str__(self):
        return "Post_processing_exception_handler:\n" + super(Post_processing_exception_handler, self).__str__()
                    
    def __repr__(self):
        return "Post_processing_exception_handler()\n" + "%s" % super(Post_processing_exception_handler, self).__repr__()


##\sbl_add_package_internal_class{IGAg_data_manager, 
##                             \class Exception_handling::Blocking_exception 
##                             \brief One line.
##    \details All the exceptions below except for IMGT_exception 
##    must be caught and recorded by an exception handler. This exception will not
##    and we usually be risen after a Stoichiometry_exception or 
##    Not_enough_chains_left_exception was risen.
##    
##    \extends Exception
##   }
class Blocking_exception(Exception):

    def __init__(self, other_except, msg):
        self.exception = other_except
        self.message = msg
        self.file_name = self.exception.file_name

    def __str__(self):
        return "Blocking_exception in file %s:\nDiagnosis: %s\nCaught:\n<%s>" % \
            (self.file_name, self.message, self.exception)
  
    def __repr__(self):
        return "Blocking_exception(exception=%r, message=%r, file_name=%r)" % \
            (self.exception, self.message, self.file_name)

    
##\sbl_add_package_internal_class{IGAg_data_manager, 
##                             \class Exception_handling::IMGT_exception
##                             \brief One line. 
##                             \details Internal problem exception. Idealy\, it shoud never be 
##    thrown. If it is\, then something unexpected by the developer has append.
##
##    \extends Exception   
##   }
class IMGT_exception(Exception):
    
    def __init__(self, msg, fname):
        self.message = msg.strip()
        self.file_name = os.path.basename(fname)

    def __str__(self):
        return "IMGT_exception: <%s>" % self.message

    def __repr__(self):
        return "IMGT_exception(message=%r)" % self.message


##\sbl_add_package_internal_class{IGAg_data_manager, 
##                             \class Exception_handling::Regexp_exception
##                             \brief One line.
##                              \details The parser read something unexpected so that no regexp
##    could match it.
##
##    \extends Exception 
##  }
class Regexp_exception(Exception):
    
    def __init__(self, fname, ln, exp_line, cur_line, comment):
        self.file_name = os.path.basename(fname)
        self.line_number = ln
        self.current_line = cur_line.strip()
        self.expected_line = exp_line.strip()
        # Information about the block that was read e.g. ("ligand ID", "Chain Info")
        self.comment = comment

    def __str__(self):
        return "Regexp_exception. Diagnosis: Comment: %s. line %d.\n%sexpected like: %s\n%sread: %s" % \
            (self.comment, self.line_number, INDENT_BASE, self.expected_line, 
             INDENT_BASE, self.current_line)

    def __repr__(self):
        return ("Regexp_exception(file_name=%r, line_number=%r, current_line=%r, " % \
                (self.file_name, self.line_number, self.current_line) + 
                "expected_line=%r, comment=%r)" % \
                (self.expected_line, self.comment))


##\sbl_add_package_internal_class{IGAg_data_manager, 
##                             \class Exception_handling::Proteolytic_label_exception
##                             \brief One line.
##                             \details The IMGT receptor description found in an
##    IMGT-PDB file does not correspond to any IG receptor in the proteolytic labels.
##    see: http://www.imgt.org/textes/IMGTScientificChart/SequenceDescription/IMGT3Dkeywords.html#Ipf
##
##    \extends Exception
##   }
class Proteolytic_label_exception(Exception):

    def __init__(self, fname, label):
        self.file_name = os.path.basename(fname)
        self.receptor_label = label.strip()

    def __str__(self):
        return "Proteolytic_label_exception: unknown receptor label <%s>" % self.receptor_label

    def __repr__(self):
        return "Proteolytic_label_exception(file_name=%r, receptor_label=%r)" % \
            (self.file_name, self.receptor_label)


##\sbl_add_package_internal_class{IGAg_data_manager, 
##                             \class Exception_handling::Chain_description_exception
##                             \brief One line.
##                             \details The IMGT chain description found in an 
##    IMGT-PDB file does not correspond to any IG chain in the proteolytic labels.
##    see: http://www.imgt.org/textes/IMGTScientificChart/SequenceDescription/IMGT3Dkeywords.html#Ipf
##
##    \extends Exception  
##  }
class Chain_description_exception(Exception):

    def __init__(self, fname, label):
        self.file_name = os.path.basename(fname)
        self.chain_label = label.strip()

    def __str__(self):
        return "Chain_description_exception: unknown chain label <%s>" % self.chain_label

    def __repr__(self):
        return "Chain_description_exception(file_name=%r, chain_label=%r)" % \
            (self.file_name, self.chain_label)       


##\sbl_add_package_internal_class{IGAg_data_manager, 
##                             \class Exception_handling::Numbering_exception
##                             \brief One line.
##                             \details The IMGT numbering of the CDR is unexpected or wrong.
##
##    \extends Exception  
##  }
class Numbering_exception(Exception):

    def __init__(self, fname, chainid, code):
        self.file_name =  os.path.basename(fname)
        self.chain_id = chainid
        # [cdr1 starts, cdr1 stops, cdr2 starts, cdr2 stops, cdr3 starts, cdr3 stops]
        # 0 = False, 1 = True
        self.code = tuple(code)
        self._get_diagnosis()

    ## Return a user-friendly message describing the potential explaination for this exception.
    def _get_diagnosis(self):
        if sum(self.code) == 0:
            self.diagnosis = "Bad numbering for the whole V-region"
        elif sum(self.code[:4]) == 4 or sum(self.code[:5]) == 5:
            self.diagnosis = "Bad numbering for the CDR3"
        else:
            self.diagnosis = "Numbering code (CDRx starts, CDRx stops for x in [1,3]): %s" % \
                (self.code,)

    def __str__(self):
        return "Numbering_exception. Diagnosis: In Chain %s: Diagnosis: %s" % \
            (self.chain_id, self.diagnosis)

    def __repr__(self):
        return "Numbering_exception(file_name=%r, chain_id=%r, cdrs_state_code=%r)" % \
            (self.file_name, self.chain_id, self.code)

##\sbl_add_package_internal_class{IGAg_data_manager, 
##                             \class Exception_handling::Missing_cd_residues_exception
##                             \brief One line.
##                             \details Some residues in the V-region are missing in the PDB file
##
##    \extends Exception  
##  }
class Missing_Vregion_residues_exception(Exception):

    def __init__(self, fname, chainid, msg):
        self.file_name = os.path.basename(fname)
        self.chain_id = chainid
        self.message = "\n" + msg

    def __str__(self):
        return "Missing_Vregion_residues_exception. In Chain %s, missing residues: %s" % \
            (self.chain_id, self.message)

    def __repr__(self):
        return "Missing_Vregion_residues_exception(file_name=%r, chain_id=%r, missing_res=%r)" % \
            (self.file_name, self.chain_id, self.message)


##\sbl_add_package_internal_class{IGAg_data_manager, 
##                             \class Exception_handling::Stoichiometry_exception
##                              \brief one line.
##                              \details The file is not canonical.}
class Stoichiometry_exception(Exception):

    def __init__(self, file_spec):
        self.file_specification = file_spec
        self.file_name = os.path.basename(file_spec.file_name)
        self._get_diagnosis_and_code()

    ## Prepare a user friendly message about the nature of the problem (what is missing or in a too large amount) along with the corresponding code (e.g. ['O','T','T','N'], with O: ok, N: none, T: too many)
    def _get_diagnosis_and_code(self):
        diag = []
        # code = [receptors, h_chains, l_chains, ligand_chains]
        # O: ok
        # N: none
        # T: too many
        code = ['O']*4
       
        nb_rec = len(self.file_specification.receptors_infos)
        if nb_rec == 0:
            code[0] = 'N'
            diag.append("No receptors")
        elif nb_rec > 1:
            code[0] = 'T'
            diag.append("Too many receptors (%s)" % nb_rec)

        nb_h_chains = len(self.file_specification.heavy_chains_infos)
        nb_l_chains = len(self.file_specification.light_chains_infos)
        if nb_h_chains == 0:
            code[1] = 'N'
            diag.append("No heavy chain")
        elif nb_h_chains > 1:
            code[1] = 'T'
            diag.append("Too many heavy chains (%s)" % nb_h_chains)
        if nb_l_chains == 0:
            code[2] = 'N'
            diag.append("No light chain")
        elif nb_l_chains > 1:
            code[2] = 'T'
            diag.append("Too many light chains (%s)" % nb_l_chains)
        
        nb_lig_chains = len(self.file_specification.ligands_infos)
        if nb_lig_chains == 0:
            code[3] = 'N'
            diag.append("No ligand chain")
        elif nb_lig_chains > 1:
            code[3] = 'T'
            diag.append("Too many ligand chains (%s)" % nb_lig_chains)

        self.diagnosis = " | ".join(diag)
        self.code = tuple(code)
    

    def __str__(self):
        return "Stoichiometry_exception. Diagnosis: %s" % self.diagnosis

    def __repr__(self):
        return "Stoichiometry_exception(file_specification=%r)" % self.file_specification


##\sbl_add_package_internal_class{IGAg_data_manager,
##                             \class Exception_handling::Not_enough_chains_left_exception
##                             \brief One line. 
##                             \details After various checks (especially about 
##    the numbering)\, the number of healthy chains does not correspond to that of a 
##    canonical IG anymore.
##
##    \extends Exception
##
##    \attention can receive either an IMGT_IG_Ag_specification or an 
##    IMGT_file_specification as argument. Consider it when processing the exception.
##    }
class Not_enough_chains_left_exception(Exception):

    def __init__(self, imgt_spec):
        self.ig_ag_specification = imgt_spec
        self.file_name = os.path.basename(imgt_spec.file_name)
        self.diagnosis = "Some chains have a numbering issue or missing residues"

    def __str__(self):
        return "Not_enough_chains_left_exception. Diagnosis: %s" % self.diagnosis

    def __repr__(self):
        return "Not_enough_chains_left_exception(imgt_specification=%r)" % \
            self.ig_ag_specification

##\addPackageInternalComponent{IGAg_data_manager, 
##                             \class Exception_handling::Multiple_alleles_exception
##                              \brief One line.
##                              \details Several germline genes were associated to a 
##   chain in the IMGT annotation of the IMGT-PDB file 
##
##    \extends Exception
##  }
class Multiple_alleles_exception(Exception):
    def __init__(self, fname, chainid, names):
        self.file_name = os.path.basename(fname)
        self.chain_id = chainid
        self.allele_names = names

    def __str__(self):
        return "Multiple_alleles_exception. In chain %s, alleles found: %s (only the first is kept)" % \
            (self.chain_id, ", ".join(self.allele_names))
        
    def __repr__(self):
        return "Multiple_alleles_exception(file_name=%r, chain_id=%r, allele_names=%r)" % \
            (self.fname, self.chain_id, self.allele_names)

##\sbl_add_package_internal_class{IGAg_data_manager, 
##                             \class Exception_handling::Multiple_ligands_types_exception
##                              \brief One line.
##                              \details An IG_Ag_specification has several ligand of dfferent types.
##
##    \extends Exception
##  }
class Multiple_ligands_types_exception(Exception):

    def __init__(self, ig_ag_spec):
        self.ig_ag_specification = ig_ag_spec
        self.file_name = os.path.basename(self.ig_ag_specification.file_name)
        self.diagnosis = "The following ligand types were found: %s" % \
                         ' '.join(self.ig_ag_specification.ligands_counts.keys())

    def __str__(self):
        return "Multiple_ligands_types_exception. Diagnosis:%s" % self.diagnosis

    def __repr__(self):
        return "Multiple_ligands_types_exception(ig_ag_specification=%r)" % \
            self.ig_ag_specification


##\sbl_add_package_internal_class{IGAg_data_manager, 
##                             \class Exception_handling::Multiple_ligands_chains_exception
##                             \brief one line.
##                             \details An IG_Ag_specification has several ligands.
##
##    \extends Exception
##                       }
class Multiple_ligands_chains_exception(Exception):

    def __init__(self, ig_ag_spec):
        self.ig_ag_specification = ig_ag_spec
        self.file_name = os.path.basename(self.ig_ag_specification.file_name)
        self.diagnosis = " %s ligand chains were found: %s" % \
                         (len(self.ig_ag_specification.ligands_infos),
                          [x.chain_ids for x in self.ig_ag_specification.ligands_infos])

    def __str__(self):
        return "Multiple_ligands_chains_exception. Diagnosis:%s" % self.diagnosis

    def __repr__(self):
        return "Multiple_ligands_chains_exception(ig_ag_specification=%r)" % \
            self.ig_ag_specification


##\sbl_add_package_internal_class{IGAg_data_manager, 
##                             \class Exception_handling::Ag_with_multiple_IGs_exception
##                             \brief One line. 
##                             \details One ligand has been found to interact with
##    several IGs.
##
##    \extends Exception
##  }
class Ag_with_multiple_IGs_exception(Exception):

    def __init__(self, fname, ag_ch_id, hl_pairs_ch_ids):
        self.file_name =  os.path.basename(fname)
        self.ag_chain_id = ag_ch_id
        self.hl_pairs_chains_ids = hl_pairs_ch_ids
        pairs = [str(x) for x in self.hl_pairs_chains_ids]
        pairs_str = ', '.join(pairs)
        self.diagnosis = "Ag chain %s bound to %s" % (self.ag_chain_id, pairs_str)

    def __str__(self):
        return "Ag_with_multiple_IGs_exception. Diagnosis: %s" % self.diagnosis

    def __repr__(self):
        return ("Ag_with_multiple_IGs_exception(file_name=%r, ag_chain_id=%r, " % \
            (self.file_name, self.ag_chain_id) +
            "hl_pairs_chains_ids=%r)" % self.hl_pairs_chains_ids)
