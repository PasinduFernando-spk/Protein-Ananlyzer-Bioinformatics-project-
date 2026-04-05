from Bio.PDB import PDBList,PDBParser,PPBuilder
import os
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
from Bio import SeqIO

parser = PDBParser()
def analyze_pdb_file(file):

    structure = parser.get_structure("protein",file)

    #number of chains
    chains = list(structure.get_chains())
    num_chains = len(chains)
    print("number of chains:",num_chains)

    #number of residues
    total_residues =0
    for chain in chains:
        residues =[
            res for res in chain
            if res.id[0] == ' ' #exclude hetero-residues like water,lignds
        ]
        print(f"chain{chain.id}:{len(residues)} residues")
        total_residues += len(residues)

    #number of atoms per residue
    for chain in chains:
        for residue in chain:
            if residue.id[0] != ' ':
                continue
            num_of_atoms = len(residue)
            resname =residue.get_resname()
            resnum = residue.id[1]
            print(f"chain {chain.id} Residue {resname} {resnum}:{num_of_atoms}atoms")

    return "Total_num_chains:",num_chains
    return "Total_num_residues:",total_residues
    return "number_of_atoms:",num_of_atoms

analyze_pdb_file("D:\Bioinformatics project\pdb_files\pdb4hhb.ent")

