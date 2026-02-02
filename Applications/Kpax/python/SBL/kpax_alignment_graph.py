from SBL.Union_find import *
import os


class KpaxAlignmentGraph:
    """
    A class to analyze protein structure alignment pairs and generate connectivity graphs.
    
    This class reads alignment data, finds connected components in protein chains,
    analyzes inter-chain mappings, and generates Graphviz visualizations.
    """
    
    def __init__(self, input_filepath, gap=5, output_filepath="alignment_graph.pdf"):
        """
        Initialize the alignment analyzer.
        
        Args:
            input_filepath (str): Path to the alignment file containing residue pairs
            gap (int): Maximum gap between residue IDs to consider them continuous (default=5)
            output_filepath (str): Path for the output .pdf file (default="alignment_graph.pdf")
        """
        self.input_filepath = input_filepath
        self.gap = gap
        self.output_filepath = output_filepath
        self.pairs = []
        self.results = {}
        self.chain_name_1 = "A"
        self.chain_name_2 = "A"
        
        if not os.path.exists(input_filepath):
            raise FileNotFoundError(f"Input file not found: {input_filepath}")
        
        output_dir = os.path.dirname(output_filepath)
        if output_dir and not os.path.exists(output_dir):
            os.makedirs(output_dir, exist_ok=True)
            
        self.dot_filepath = os.path.splitext(output_filepath)[0] + ".dot"
    
    def read_pairs_from_file(self):
        """
        Read pairs from the input file where each line contains: chain1 resid1 chain2 resid2
        Returns a list of tuples (resid1, resid2)
        """
        self.pairs = []
        try:
            with open(self.input_filepath, 'r') as f:
                for line_num, line in enumerate(f, 1):
                    line = line.strip()
                    if not line or line.startswith('#'):  # Skip empty lines and comments
                        continue
                    
                    parts = line.split()
                    if len(parts) != 4:
                        print(f"Warning: Line {line_num} has {len(parts)} parts, expected 4: {line}")
                        continue

                    self.chain_name_1, resid1_str, self.chain_name_2, resid2_str = parts

                    try:
                        resid1 = int(resid1_str)
                        resid2 = int(resid2_str)
                        self.pairs.append((resid1, resid2))
                    except ValueError:
                        print(f"Warning: Could not convert residue IDs to integers on line {line_num}: {line}")
                        continue
                        
        except Exception as e:
            print(f"Error reading file '{self.input_filepath}': {e}")
            raise
        
        print(f"Successfully read {len(self.pairs)} pairs from {self.input_filepath}")
        return self.pairs
    
    def find_connected_components_with_gap(self, residues, gap_threshold):
        """
        Find connected components where residues are connected if their IDs differ by <= gap_threshold
        
        Args:
            residues (set): Set of residue IDs
            gap_threshold (int): Maximum gap to consider residues connected
            
        Returns:
            dict: Connected components from Union-Find data structure
        """
        if not residues:
            return {}
        
        residue_list = sorted(residues)
        n = max(residues) + 1
        ds = Union_find_DS(n)
        
        # Make sets for all residues
        for resid in residues:
            ds.make_set(resid)
        
        # Union residues that are within gap_threshold of each other
        for i in range(len(residue_list)):
            for j in range(i + 1, len(residue_list)):
                resid1, resid2 = residue_list[i], residue_list[j]
                if abs(resid1 - resid2) <= gap_threshold:
                    ds.union(resid1, resid2)
                    # print(f"  Connected {resid1} and {resid2} (gap: {abs(resid1 - resid2)})")
                else:
                    # Since list is sorted, no need to check further residues
                    break
        
        return ds.identify_ccs()
    
    def create_residue_to_cc_mapping(self, ccs_dict):
        """
        Create mapping from residue ID to connected component ID
        
        Args:
            ccs_dict (dict): Connected components from Union-Find (defaultdict format)
            
        Returns:
            tuple: (residue_to_cc_mapping, cc_list)
        """
        residue_to_cc = {}
        cc_id = 0
        
        # Convert defaultdict to list format for easier processing
        cc_list = []
        for rep_element, cc_residues in ccs_dict.items():
            cc_list.append(cc_residues)
            for residue in cc_residues:
                residue_to_cc[residue] = cc_id
            cc_id += 1
        
        return residue_to_cc, cc_list
    
    def analyze_pairs(self):
        """
        Analyze the pairs to find connected components and inter-chain mappings.
        
        For the pairs, all the first elements are for one chain, and all the second elements are for another chain.
        We want to find connected components in each chain. Then construct a graph that connects components from chain1 to chain2.
        This can be a multiple to multiple mapping (like CC1, CC2 on chain1 align with CC1 on chain2).
        
        Returns:
            dict: Analysis results containing connected components and inter-chain mappings
        """
        if not self.pairs:
            print("No pairs to analyze")
            return {}
        
        # Separate residues by chain
        chain1_residues = set(pair[0] for pair in self.pairs)
        chain2_residues = set(pair[1] for pair in self.pairs)
        
        print(f"Chain 1 residues: {len(chain1_residues)} unique residues (range: {min(chain1_residues)}-{max(chain1_residues)})")
        print(f"Chain 2 residues: {len(chain2_residues)} unique residues (range: {min(chain2_residues)}-{max(chain2_residues)})")
        print(f"Using gap threshold: {self.gap}")
        
        # Find connected components in each chain
        print("\nFinding connected components in Chain 1:")
        chain1_ccs = self.find_connected_components_with_gap(chain1_residues, self.gap)
        
        print("Finding connected components in Chain 2:")
        chain2_ccs = self.find_connected_components_with_gap(chain2_residues, self.gap)
        
        # Convert to more usable format
        chain1_residue_to_cc, chain1_cc_list = self.create_residue_to_cc_mapping(chain1_ccs)
        chain2_residue_to_cc, chain2_cc_list = self.create_residue_to_cc_mapping(chain2_ccs)
        
        # Build inter-chain component mapping
        cc_to_cc_mappings = {}  # {(chain1_cc_id, chain2_cc_id): count}
        
        print("\nBuilding inter-chain component mappings:")
        for resid1, resid2 in self.pairs:
            cc1_id = chain1_residue_to_cc[resid1]
            cc2_id = chain2_residue_to_cc[resid2]
            
            mapping_key = (cc1_id, cc2_id)
            cc_to_cc_mappings[mapping_key] = cc_to_cc_mappings.get(mapping_key, 0) + 1
        
        # Store results
        self.results = {
            'chain1_connected_components': chain1_cc_list,
            'chain2_connected_components': chain2_cc_list,
            'chain1_residue_to_cc': chain1_residue_to_cc,
            'chain2_residue_to_cc': chain2_residue_to_cc,
            'inter_chain_mappings': cc_to_cc_mappings,
            'gap_threshold': self.gap,
            'input_file': self.input_filepath
        }
        
        # Print summary
        self.print_analysis_summary()
        
        return self.results
    
    def print_analysis_summary(self):
        """Print a formatted summary of the analysis results."""
        if not self.results:
            print("No analysis results available")
            return
        
        print(f"\n{'='*60}")
        print(f"ANALYSIS SUMMARY")
        print(f"{'='*60}")
        print(f"Input file: {self.input_filepath}")
        print(f"Gap threshold: {self.gap}")
        print(f"Chain 1: {len(self.results['chain1_connected_components'])} connected components")
        print(f"Chain 2: {len(self.results['chain2_connected_components'])} connected components")
        print(f"Inter-chain mappings:")
        
        for (cc1_id, cc2_id), count in sorted(self.results['inter_chain_mappings'].items()):
            cc1_residues = self.results['chain1_connected_components'][cc1_id]
            cc2_residues = self.results['chain2_connected_components'][cc2_id]
            cc1_range = f"{min(cc1_residues)}-{max(cc1_residues)}" if len(cc1_residues) > 1 else str(cc1_residues[0])
            cc2_range = f"{min(cc2_residues)}-{max(cc2_residues)}" if len(cc2_residues) > 1 else str(cc2_residues[0])
            print(f"  CC1_{cc1_id} [{cc1_range}] ({len(cc1_residues)} residues) <-> CC2_{cc2_id} [{cc2_range}] ({len(cc2_residues)} residues) ({count} alignments)")
    
    def save_alignment_graph_to_dot(self):
        """
        Save inter-chain alignment mappings to a .dot file for Graphviz visualization
        """
        if not self.results:
            raise ValueError("No analysis results available. Run analyze_pairs() first.")
        
        chain1_ccs = self.results['chain1_connected_components']
        chain2_ccs = self.results['chain2_connected_components']
        inter_chain_mappings = self.results['inter_chain_mappings']
        gap_threshold = self.results['gap_threshold']
        
        with open(self.dot_filepath, 'w') as f:
            # Write DOT file header
            f.write('digraph AlignmentGraph {\n')
            f.write('    rankdir=LR;\n')  # Left to right layout
            f.write('    node [shape=box, style=filled];\n')
            f.write('    edge [fontsize=10];\n\n')
            
            # Add title
            f.write(f'    labelloc="t";\n')
            f.write(f'    label="Gap threshold: {gap_threshold}";\n\n')
            
            # Create subgraphs for each chain
            f.write('    subgraph cluster_chain1 {\n')
            f.write('        label="Chain 1";\n')
            f.write('        style=filled;\n')
            f.write('        color=lightblue;\n')
            f.write('        node [fillcolor=lightcyan];\n')
            
            # Add Chain 1 nodes
            for cc1_id, cc1_residues in enumerate(chain1_ccs):
                cc1_range = f"{min(cc1_residues)}-{max(cc1_residues)}" if len(cc1_residues) > 1 else str(cc1_residues[0])
                node_label = f"CC1_{cc1_id}\\n[{cc1_range}]\\n({len(cc1_residues)} residues)"
                f.write(f'        CC1_{cc1_id} [label="{node_label}"];\n')
            
            f.write('    }\n\n')
            
            f.write('    subgraph cluster_chain2 {\n')
            f.write('        label="Chain 2";\n')
            f.write('        style=filled;\n')
            f.write('        color=lightgreen;\n')
            f.write('        node [fillcolor=lightgray];\n')
            
            # Add Chain 2 nodes
            for cc2_id, cc2_residues in enumerate(chain2_ccs):
                cc2_range = f"{min(cc2_residues)}-{max(cc2_residues)}" if len(cc2_residues) > 1 else str(cc2_residues[0])
                node_label = f"CC2_{cc2_id}\\n[{cc2_range}]\\n({len(cc2_residues)} residues)"
                f.write(f'        CC2_{cc2_id} [label="{node_label}"];\n')
            
            f.write('    }\n\n')
            
            # Add edges for inter-chain mappings
            f.write('    // Inter-chain alignments\n')
            for (cc1_id, cc2_id), count in sorted(inter_chain_mappings.items()):
                # Edge thickness based on number of alignments
                thickness = min(5, max(1, count // 5))  # Scale thickness
                
                color = 'black'
                
                f.write(f'    CC1_{cc1_id} -> CC2_{cc2_id} [label="{count} alignments", ')
                f.write(f'penwidth={thickness}, color={color}];\n')
            
            f.write('}\n')

        print(f"\nAlignment graph saved to {self.dot_filepath}")
        
        # convert to PDF using Graphviz
        try:
            os.system(f'dot -Tpdf {self.dot_filepath} -o {self.output_filepath}')
            print(f"Converted .dot to PDF: {self.output_filepath}")
        except Exception as e:
            print(f"Error converting .dot to PDF: {e}")
            
    def save_connected_components_to_files(self):
        """
        Save connected component residue indices to separate files for VMD/PyMOL selection.
        Creates files named: protein_X_cc_Y_chain_Z.txt and protein_X_chain_Z.txt
        
        Files created:
        - protein_1_cc_0_chain_A.txt: Residues for Chain 1, Connected Component 0
        - protein_1_cc_1_chain_A.txt: Residues for Chain 1, Connected Component 1
        - protein_2_cc_0_chain_A.txt: Residues for Chain 2, Connected Component 0
        - protein_1_chain_A.txt: All residues for Chain 1
        - protein_2_chain_A.txt: All residues for Chain 2
        """
        if not self.results:
            raise ValueError("No analysis results available. Run analyze_pairs() first.")
        
        # Get output directory from the output filepath
        output_dir = os.path.dirname(self.output_filepath)
        if not output_dir:
            output_dir = '.'
        
        chain1_ccs = self.results['chain1_connected_components']
        chain2_ccs = self.results['chain2_connected_components']
        
        chain1_name = self.chain_name_1 if self.chain_name_1 else 'A'
        chain2_name = self.chain_name_2 if self.chain_name_2 else 'A'
        
        print(f"\nSaving connected component files to: {output_dir}")
        
        # Save individual connected components for Chain 1 (Protein 1)
        all_chain1_residues = []
        for cc_id, cc_residues in enumerate(chain1_ccs):
            filename = f"protein_1_cc_{cc_id}_chain_{chain1_name}.txt"
            filepath = os.path.join(output_dir, filename)
            
            # Sort residues for consistent output
            sorted_residues = sorted(cc_residues)
            all_chain1_residues.extend(sorted_residues)
            
            with open(filepath, 'w') as f:
                f.write(f"# Connected Component {cc_id} for Protein 1 Chain {chain1_name}\n")
                f.write(f"# Gap threshold: {self.results['gap_threshold']}\n")
                f.write(f"# Residue range: {min(sorted_residues)}-{max(sorted_residues)}\n")
                f.write(f"# Total residues: {len(sorted_residues)}\n")
                f.write("# VMD selection: resid " + " ".join(map(str, sorted_residues)) + "\n")
                f.write("# PyMOL selection: resi " + "+".join(map(str, sorted_residues)) + "\n")
                f.write("#\n")
                
                # Write residues (one per line for easy parsing)
                for resid in sorted_residues:
                    f.write(f"{resid}\n")
            
            print(f"  Created: {filename} ({len(sorted_residues)} residues)")
        
        # Save individual connected components for Chain 2 (Protein 2)
        all_chain2_residues = []
        for cc_id, cc_residues in enumerate(chain2_ccs):
            filename = f"protein_2_cc_{cc_id}_chain_{chain2_name}.txt"
            filepath = os.path.join(output_dir, filename)
            
            # Sort residues for consistent output
            sorted_residues = sorted(cc_residues)
            all_chain2_residues.extend(sorted_residues)
            
            with open(filepath, 'w') as f:
                f.write(f"# Connected Component {cc_id} for Protein 2 Chain {chain2_name}\n")
                f.write(f"# Gap threshold: {self.results['gap_threshold']}\n")
                f.write(f"# Residue range: {min(sorted_residues)}-{max(sorted_residues)}\n")
                f.write(f"# Total residues: {len(sorted_residues)}\n")
                f.write("# VMD selection: resid " + " ".join(map(str, sorted_residues)) + "\n")
                f.write("# PyMOL selection: resi " + "+".join(map(str, sorted_residues)) + "\n")
                f.write("#\n")
                
                # Write residues (one per line for easy parsing)
                for resid in sorted_residues:
                    f.write(f"{resid}\n")
            
            print(f"  Created: {filename} ({len(sorted_residues)} residues)")
        
        # Save all residues for Chain 1 (Protein 1)
        filename = f"protein_1_chain_{chain1_name}.txt"
        filepath = os.path.join(output_dir, filename)
        all_chain1_sorted = sorted(set(all_chain1_residues))
        
        with open(filepath, 'w') as f:
            f.write(f"# All aligned residues for Protein 1 Chain {chain1_name}\n")
            f.write(f"# Gap threshold: {self.results['gap_threshold']}\n")
            f.write(f"# Connected components: {len(chain1_ccs)}\n")
            f.write(f"# Residue range: {min(all_chain1_sorted)}-{max(all_chain1_sorted)}\n")
            f.write(f"# Total residues: {len(all_chain1_sorted)}\n")
            f.write("# VMD selection: resid " + " ".join(map(str, all_chain1_sorted)) + "\n")
            f.write("# PyMOL selection: resi " + "+".join(map(str, all_chain1_sorted)) + "\n")
            f.write("#\n")
            
            # Write residues (one per line)
            for resid in all_chain1_sorted:
                f.write(f"{resid}\n")
        
        print(f"  Created: {filename} ({len(all_chain1_sorted)} residues)")
        
        # Save all residues for Chain 2 (Protein 2)
        filename = f"protein_2_chain_{chain2_name}.txt"
        filepath = os.path.join(output_dir, filename)
        all_chain2_sorted = sorted(set(all_chain2_residues))
        
        with open(filepath, 'w') as f:
            f.write(f"# All aligned residues for Protein 2 Chain {chain2_name}\n")
            f.write(f"# Gap threshold: {self.results['gap_threshold']}\n")
            f.write(f"# Connected components: {len(chain2_ccs)}\n")
            f.write(f"# Residue range: {min(all_chain2_sorted)}-{max(all_chain2_sorted)}\n")
            f.write(f"# Total residues: {len(all_chain2_sorted)}\n")
            f.write("# VMD selection: resid " + " ".join(map(str, all_chain2_sorted)) + "\n")
            f.write("# PyMOL selection: resi " + "+".join(map(str, all_chain2_sorted)) + "\n")
            f.write("#\n")
            
            # Write residues (one per line)
            for resid in all_chain2_sorted:
                f.write(f"{resid}\n")
        
        print(f"  Created: {filename} ({len(all_chain2_sorted)} residues)")
        
        # Create summary file with mapping information
        summary_filename = "alignment_selections_summary.txt"
        summary_filepath = os.path.join(output_dir, summary_filename)
        
        with open(summary_filepath, 'w') as f:
            f.write("# Alignment Summary\n")
            f.write(f"# Input file: {self.input_filepath}\n")
            f.write(f"# Gap threshold: {self.results['gap_threshold']}\n")
            f.write(f"# Generated: {len(chain1_ccs) + len(chain2_ccs) + 2} selection files\n")
            f.write("#\n")
            f.write("# Inter-chain mappings:\n")
            
            for (cc1_id, cc2_id), count in sorted(self.results['inter_chain_mappings'].items()):
                cc1_residues = chain1_ccs[cc1_id]
                cc2_residues = chain2_ccs[cc2_id]
                cc1_range = f"{min(cc1_residues)}-{max(cc1_residues)}" if len(cc1_residues) > 1 else str(cc1_residues[0])
                cc2_range = f"{min(cc2_residues)}-{max(cc2_residues)}" if len(cc2_residues) > 1 else str(cc2_residues[0])
                
                f.write(f"# CC1_{cc1_id} [{cc1_range}] <-> CC2_{cc2_id} [{cc2_range}] ({count} alignments)\n")
                f.write(f"protein_1_cc_{cc1_id}_chain_{chain1_name}.txt -> protein_2_cc_{cc2_id}_chain_{chain2_name}.txt\n")
            
            f.write("#\n")
            f.write("# File list:\n")
            for cc_id in range(len(chain1_ccs)):
                f.write(f"protein_1_cc_{cc_id}_chain_{chain1_name}.txt\n")
            for cc_id in range(len(chain2_ccs)):
                f.write(f"protein_2_cc_{cc_id}_chain_{chain2_name}.txt\n")
            f.write(f"protein_1_chain_{chain1_name}.txt\n")
            f.write(f"protein_2_chain_{chain2_name}.txt\n")
        
        print(f"  Created: {summary_filename}")
        print(f"\nTotal files created: {len(chain1_ccs) + len(chain2_ccs) + 3}")
        
        return {
            'chain1_cc_files': [f"protein_1_cc_{i}_chain_{chain1_name}.txt" for i in range(len(chain1_ccs))],
            'chain2_cc_files': [f"protein_2_cc_{i}_chain_{chain2_name}.txt" for i in range(len(chain2_ccs))],
            'chain1_all_file': f"protein_1_chain_{chain1_name}.txt",
            'chain2_all_file': f"protein_2_chain_{chain2_name}.txt",
            'summary_file': summary_filename
        }
    
    def run_analysis(self):
        """
        Run the complete analysis pipeline: read pairs, analyze, and generate graph.
        
        Returns:
            dict: Analysis results
        """
        print(f"Starting alignment analysis...")
        print(f"Input file: {self.input_filepath}")
        print(f"Gap threshold: {self.gap}")
        print(f"Output file: {self.output_filepath}")
        
        # Read pairs from file
        self.read_pairs_from_file()
        
        if not self.pairs:
            raise ValueError("No valid pairs found in input file")
        
        # Analyze pairs
        self.analyze_pairs()
        
        # Generate graph
        self.save_alignment_graph_to_dot()
        
        # Save connected component files
        self.save_connected_components_to_files()
        print(f"\nAll output selection files saved to directory: {os.path.dirname(self.output_filepath) or '.'}")

        print(f"\nAnalysis complete!")
        return self.results