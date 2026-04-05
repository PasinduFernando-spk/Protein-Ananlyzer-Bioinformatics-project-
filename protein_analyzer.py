from io import StringIO
from Bio import SeqIO
import urllib.request
import ssl
from Bio.ExPASy import ScanProsite
from Bio.PDB import PDBList,PDBParser,PPBuilder
import os
from Bio.Seq import Seq #use to store dna,rna sequences and for take complements, transcriptions
from Bio.SeqRecord import SeqRecord# use to store sequences with metadata

ssl._create_default_https_context = ssl._create_unverified_context

class ProteinAnalyzer:

    def __init__(self):
        self.swissprot_ids =[]

    def retrieveSwissprot(self,file):
        with open(file, "r") as f:
            self.swissprot_ids= [line.strip() for line in f if line.strip()]

        print(self.swissprot_ids)

        for uid in self.swissprot_ids:
            # creating the download link for uniprotIDs
            url = f"https://rest.uniprot.org/uniprotkb/{uid}.fasta"
            with urllib.request.urlopen(url) as response:
                fasta_text = response.read().decode("utf-8")  # converting binary ->string
                handle = StringIO(fasta_text)  # creating a text handler(handle strings as files)
                record = SeqIO.read(handle, "fasta")
                SeqIO.write(record, f"Swissprot_sequences{uid}.fasta", "fasta")

    #scan a protein sequence against Expasy prosite
    def scan_prosite(self,sequence):
        handle = ScanProsite.scan(seq=sequence)#scan the protein sequence in prosite database
        result = ScanProsite.read(handle)#store the results into list of dictionary

        domains = []

        for record in result:
            domains.append({
                "domain_id":record["signature_ac"],
                "domain_name":record["signature_desc"],
                "start":record["start"],
                "end":record["stop"]
            })

        return domains

    #function to download pdb files and create fasta file
    def download_pdb_and_create_fasta(self,file):
        pdbl = PDBList()
        parser = PDBParser(QUIET=True)
        ppb = PPBuilder()

        sequences = []

        with open(file, "r") as f:
            pdb_id_list = [line.strip().lower() for line in f if line.strip()]

        # create diretory for pdb files
        os.makedirs("pdb_files", exist_ok=True)

        for pid in pdb_id_list:
            # download pdb file
            pdb_file = pdbl.retrieve_pdb_file(
                pid,
                pdir="pdb_files",
                file_format="pdb"
            )
            # parse structure
            structure = parser.get_structure(pid, pdb_file)

            # extractsequences from structure
            for model in structure:
                for chain in model:
                    # list of peptide objects
                    peptides = ppb.build_peptides(chain)  # convert 3D residues into  continous aminoa cid sequences
                    for i, peptide in enumerate(peptides):  # add a counter to each item on the list
                        seq_record = SeqRecord(
                            Seq(str(peptide.get_sequence())),
                            id=f"{pid}_{chain.id}_{i}",
                            description="PDB derived sequence"
                        )
                        sequences.append(seq_record)

        # write combined fasta file
        SeqIO.write(sequences, "output_file.fasta", "fasta")

    def analyze_pdb_file(self,file):
        parser = PDBParser(QUIET=True)
        structure = parser.get_structure("protein", file)
        output_lines =[]


        # number of chains
        chains = list(structure.get_chains())
        num_chains = len(chains)
        output_lines.append(f"number of chains:{num_chains}")

        # number of residues
        total_residues = 0
        for chain in chains:
            residues = [
                res for res in chain
                if res.id[0] == ' '  # exclude hetero-residues like water,ligands
            ]
            output_lines.append(f"chain{chain.id}:{len(residues)}residues")
            total_residues += len(residues)
        output_lines.append(f"total residues:{total_residues}")

        # number of atoms per residue
        num_of_atoms=0
        for chain in chains:
            for residue in chain:
                if residue.id[0] != ' ':
                    continue
                num_of_atoms +=len(residue)
                resname = residue.get_resname()
                resnum = residue.id[1]
                output_lines.append(f"chain {chain.id} Residue {resname} {resnum}:{num_of_atoms}atoms")


        new_output_line = "\n".join(output_lines)
        return new_output_line


    #creating function for multiple PDB analysis
    def analyze_multiple_pdbfiles(self,pdb_id_file,pdb_folder,output_folder):
        pdbl = PDBList()
    #create output directory
        os.makedirs(output_folder,exist_ok=True)

        with open(pdb_id_file,"r") as f:
            pdb_id_list =[line.strip() for line in f if line.strip()]

        for pdb_id in pdb_id_list:

            # download pdb file
            pdb_file = pdbl.retrieve_pdb_file(
                pdb_id,
                pdir=pdb_folder,
                file_format="pdb"
            )
            #pdb_file = os.path.join(pdb_folder,f"pdb{pdb_id}.ent")
            output_file = os.path.join(output_folder,f"{pdb_id}_analysis.txt")

            if not os.path.exists(pdb_file):
                print(f"pdb file is not found{pdb_file}")
                continue

            result = self.analyze_pdb_file(pdb_file)

            with open(output_file,"w") as of:
                of.write(result)

    def analyze_hetro_residues(self,file):
        parser = PDBParser(QUIET=True)

        structurte =parser.get_structure("protein", file)

        hetero_residues = []

        for model in structurte:
            for chain in model:
                for residue in chain:
                    type_of_residue=" "
                    if residue.id[0] != " ":  #checking the residue hetfield
                        residue_name = residue.get_resname()

                        if residue_name =="HOH":
                            type_of_residue = "water"

                        elif residue_name in ["MG", "ZN", "FE", "CA", "NA", "K"]:
                            type_of_residue = "metal ion"

                        else:
                            type_of_residue="Ligand"


                        hetero_residues.append({
                            "residue_type":type_of_residue,
                            "residue_name":residue_name,
                            "chain":chain.id,
                            "residue_id":residue.id[0]
                        }
                        )
        return hetero_residues


    def get_atomic_coordinates(self,file):
        parser =PDBParser(QUIET=True)

        structure = parser.get_structure("protein", file)

        results = []

        for model in structure:
            for chain in model:
                for residue in chain:
                    for atom in residue:

                        coordinates = atom.get_coord()
                        results.append({
                            "atom name":atom.get_name(),
                            "residue":residue.get_resname()+" "+str(residue.id[1]),
                            "chain":chain.id,
                            "coordinates":coordinates

                        })


        return results


