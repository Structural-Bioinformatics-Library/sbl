from pathlib import Path

from Bio import PDB
from Bio.PDB import PDBIO
from Bio.PDB import PDBParser, MMCIFParser, PDBIO, MMCIFIO, is_aa

class SBL_PDB_toolbox_base:
    auth_chains = True      # class attribute (shared by all instances)

    @staticmethod
    def get_structure(fpath, structure_id_name="my-structure"):
        # no suffix

        if fpath.endswith(".pdb"):
            parser = PDBParser(QUIET=True)
        elif fpath.endswith(".cif"):
            parser = MMCIFParser(auth_chains=SBL_PDB_toolbox_base.auth_chains, QUIET=True)
        else:
            raise ValueError("Unsupported file format")
        return parser.get_structure(structure_id_name, fpath)

    @staticmethod
    def get_structure_and_resolution(fpath, structure_id_name="my-structure"):
        if fpath.endswith(".pdb"):
            parser = PDBParser(QUIET=True)
        elif fpath.endswith(".cif"):
            parser = MMCIFParser(auth_chains=SBL_PDB_toolbox_base.auth_chains, QUIET=True)
        else:
            raise ValueError("Unsupported file format")
        return (parser.get_structure(structure_id_name, fpath), parser.header.get("resolution"))

    # formerly in SBL_PDB_toolbox2
    @staticmethod
    def read_structure(filename, structure_id="structure"):
        filename = str(filename)
        suffix = Path(filename).suffix.lower()

        if suffix in [".pdb", ".ent"]:
            parser = PDBParser(QUIET=True)
        elif suffix in [".cif", ".mmcif"]:
            parser = MMCIFParser(QUIET=True)
        else:
            raise ValueError(f"Unsupported input format: {suffix}")

        return parser.get_structure(structure_id, filename)

    @staticmethod
    def write_structure(structure, filename):
        filename = str(filename)
        suffix = Path(filename).suffix.lower()

        if suffix in [".pdb", ".ent"]:
            io = PDBIO()
        elif suffix in [".cif", ".mmcif"]:
            io = MMCIFIO()
        else:
            raise ValueError(f"Unsupported output format: {suffix}")

        io.set_structure(structure)
        io.save(filename)
