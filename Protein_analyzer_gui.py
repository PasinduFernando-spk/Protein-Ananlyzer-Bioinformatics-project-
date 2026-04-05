import tkinter as tk
from tkinter import ttk
from Bio import SeqIO
from protein_analyzer import ProteinAnalyzer
from tkinter import filedialog,messagebox


#creating the main window(parent window)
root = tk.Tk()
root.title("Protein Analyzer")
root.geometry("800x600")

title = tk.Label(root,text="Protein Analyzer",font=("Arial",16,"bold"))

title.pack(pady=10)

#creating tab container
tab_container  = ttk.Notebook(root)
tab_container.pack(fill="both",expand=True)

#creating tabs
main_tab = ttk.Frame(tab_container)
hetero_tab = ttk.Frame(tab_container)

#adding tabs to the tab container
tab_container.add(main_tab,text="Main Tools")
tab_container.add(hetero_tab,text="Hetero Residue Analyzer")





#creating object for class proteinAnalyzer
analyzer = ProteinAnalyzer()


# ***********   swissprot entry frame ************

swiss_frame = tk.LabelFrame(main_tab, text="SwissProt Downloader", padx=10, pady=10)
swiss_frame.pack(side="top",anchor="w", padx=10, pady=5)

#create input  box to show what file is selected
swissprot_entry = tk.Entry(swiss_frame, width=60)
swissprot_entry.pack(side="left", padx=5)

#creating download button function
def download_button_clicked():
    filename = filedialog.askopenfilename(
        title = "select the text file",
        filetypes = [("Text files","*.txt")]
    )

    if not filename:
        return

    swissprot_entry.delete(0, "end")
    swissprot_entry.insert(0, filename)

    try:
        analyzer.retrieveSwissprot(filename)#calling the function from protein_analyzer class
        messagebox.showinfo("Success","Swissprot records downloaded successfully")
    except Exception as e:
        messagebox.showinfo("Error occured",str(e))



#cretinng the downlaod button
download_btn = tk.Button(swiss_frame,text = "Download Swisssprot Sequences",command =download_button_clicked)
download_btn.pack(side="left",padx=5)

#---------------------------------------------------------------------
#*************prosite scan frame**************
prosite_scan_frame = tk.LabelFrame(main_tab,text="prosite scanner",padx =10,pady=10)
prosite_scan_frame.pack(fill="x",padx=10,pady=5)

def select_fasta_file():
    filename =filedialog.askopenfilename(
        title = "select the fasta file",
        filetypes= [("fasta files","*.fasta")]
    )
    fasta_entry.delete(0,"end")
    fasta_entry.insert(0,filename)

def run_prosite_scan():
    fasta_file = fasta_entry.get()

    if not fasta_file:
        messagebox.showerror("Error","please select a fasta file")
        return
    output.delete("1.0",tk.END)

    try:
        record = SeqIO.read(fasta_file,'fasta')
        output.insert(tk.END,f"Protein ID: {record.id}\n")

        domains = analyzer.scan_prosite(str(record.seq))

        if not domains:
            output.insert(tk.END,"No prosite domains found")
            return

        for d in domains:
            output.insert(tk.END,
                          f"Domain id:{d['domain_id']}\n"
                          f"Domain name:{d['domain_name']}\n"
                          f"coordinates:{d['start']} - {d['end']}\n\n"
                        )
    except Exception as e:
        messagebox.showerror("Error",str(e))


#creating widget for fasta_file
fasta_entry = tk.Entry(prosite_scan_frame, width=50)
fasta_entry.pack(side="left",padx=5)

#create button for select_fasta
select_fasta_btn = tk.Button(prosite_scan_frame,text= "select fasta file",command=select_fasta_file)
select_fasta_btn.pack(side="left")

#creating widget for output of run_prosite_scan function
output = tk.Text(main_tab,height=8)
output.pack(fill="x",padx=10)

#create btn for scan prosite
scan_prosite_btn = tk.Button(main_tab,text = "scan prosite",command=run_prosite_scan)
scan_prosite_btn.pack(pady=10)

#----------------------------------------------------------------------------------------------------------------------
#**************pdb download*********************

pdb_frame = tk.LabelFrame(main_tab,text="PDB downloader",padx=10,pady=10)
pdb_frame.pack(fill="x",padx=10,pady=5)

def download_pdb_button_click():
    filename = filedialog.askopenfilename(
        title = "select the pdb file",
        filetypes = [("Text files","*.txt")]
    )

    if not filename:
        return

    pdb_entry.delete(0,"end")
    pdb_entry.insert(0,filename)

    try:
        analyzer.download_pdb_and_create_fasta(filename)
        messagebox.showinfo("success","pdb files downloaded successfully")

    except Exception as e:
        messagebox.showerror("Error",str(e))


#create PDB entry
pdb_entry = tk.Entry(pdb_frame,width =50)
pdb_entry.pack(side="left")


#pdb file download and fasta creatimng button
pdb_downloader = tk.Button(pdb_frame,text = "Download PDB",command =download_pdb_button_click)
pdb_downloader.pack(side="left",padx=5)


#---------------****PDB Analyzer******---------------------------------------------------------------------------------------------------------------------
pdb_analyzer_frame = tk.LabelFrame(main_tab,text="PDB Analyzer",padx=10,pady=10)
pdb_analyzer_frame.pack(fill="x",padx=10,pady=5)

def pdb_analyzer_btn_click():
    filename = filedialog.askopenfilename(
        title = "select the pdb file",
        filetypes=[("PDB files","*.pdb * .ent")]
    )
    if not filename:
        return

    pdb_analyzer_entry.delete(0,"end")
    pdb_analyzer_entry.insert(0,filename)

    try:
        output_pdb=analyzer.analyze_pdb_file(filename)
        output_pdb_analyzer.insert(tk.END,output_pdb)


    except Exception as e:
        messagebox.showerror("Error",str(e))



pdb_analyzer_entry =tk.Entry(pdb_analyzer_frame,width=50)
pdb_analyzer_entry.pack(side="left")

output_pdb_analyzer = tk.Text(main_tab,height=8)
output_pdb_analyzer.pack(fil="x",padx=10)

#pdb analyzer button
pdb_analyzer_btn = tk.Button(main_tab,text="analyze the pdb file",command=pdb_analyzer_btn_click)
pdb_analyzer_btn.pack(pady=10)

#---------------------------------------------------------------------------------------------------------------------------------------
#***************multiple pdb analyzer frame*************************
multiple_pdb_analyzer_frame = tk.LabelFrame(main_tab,text="Multiple pdb analyzer",padx=10,pady=5)
multiple_pdb_analyzer_frame.pack(fill="x",padx=10,pady=5)

def select_pdb_id_file():
    filename = filedialog.askopenfilename(
        title = "select pdb_if file",
        filetypes =[("Text files","*.txt")]
    )
    if not filename:
        return
    select_pdb_id_file_entry.delete(0,"end")
    select_pdb_id_file_entry.insert(0,filename)


def select_pdb_folder():
    pdb_folder = filedialog.askdirectory(
        title = "select folder",
    )
    if not pdb_folder:
        return

    folder_entry.delete(0,"end")
    folder_entry.insert(0,pdb_folder)


def select_output_folder():
    output_folder = filedialog.askdirectory(
        title="select folder",
    )
    if not output_folder:
        return

    output_folder_entry.delete(0, "end")
    output_folder_entry.insert(0, output_folder)

def analyze_multi_pdb_files_btn():
    pdb_id_file = select_pdb_id_file_entry.get()
    pdb_folder_name = folder_entry.get()
    output_folder_name = output_folder_entry.get()

    try:
        analyzer.analyze_multiple_pdbfiles(pdb_id_file,pdb_folder_name,output_folder_name)
        messagebox.showinfo("multiple pdb files analyzed successfully")

    except Exception as e:
        messagebox.showerror("Error",str(e))




select_pdb_id_file_entry = tk.Entry(multiple_pdb_analyzer_frame,width=30)
select_pdb_id_file_entry.pack(side="left",padx=2)
select_pdb_id_file_multiple_analysis = tk.Button(multiple_pdb_analyzer_frame,text="select pdb id file(formultipleanalysis",command=select_pdb_id_file)
select_pdb_id_file_multiple_analysis.pack(side="left",padx=2)

folder_entry=tk.Entry(multiple_pdb_analyzer_frame,width=30)
folder_entry.pack(side="left",padx=2)
select_pdb_folder_entry = tk.Button(multiple_pdb_analyzer_frame,text="select folder",command=select_pdb_folder)
select_pdb_folder_entry.pack(side="left",padx=2)

output_folder_entry=tk.Entry(multiple_pdb_analyzer_frame,width=30)
output_folder_entry.pack(side="left",padx=2)
select_output_folder_btn = tk.Button(multiple_pdb_analyzer_frame,text="select output folder",command=select_output_folder)
select_output_folder_btn.pack(side="left",padx=2)


analyze_multiple_fasta_btn =tk.Button(multiple_pdb_analyzer_frame,text= "analyze multiple pdb files",command=analyze_multi_pdb_files_btn)
analyze_multiple_fasta_btn.pack(side="right",padx=10)

#*****************hetero_residue_analyzer_frame*************************

hetero_residue_frame = tk.LabelFrame(hetero_tab,text="hetero residue analyzer",padx=10,pady=10)
hetero_residue_frame.pack(fill='x',pady=5,padx=5)

def select_pdb_file_heteroresidueanalysis():
    filename= filedialog.askopenfilename(
        title = "select pdb file",
        filetypes = [("PDB files","*.pdb * .ent")]
    )
    pdb_file_entry.delete(0,"end")
    pdb_file_entry.insert(0,filename)

    try:
        hetero_dictionary = analyzer.analyze_hetro_residues(filename)

        for d in hetero_dictionary:
            output_hetero.insert(
                tk.END,
                f"residue type:{d['residue_type']}\n"
                f"residue name:{d['residue_name']}\n"
                f"chain id:{d['chain']}\n"
                f"residue id:{d['residue_id']}\n\n"
            )

    except Exception as e:
        messagebox.showerror("Error",str(e))

# input row frame (better alignment)
hetero_input_frame = tk.Frame(hetero_residue_frame)
hetero_input_frame.pack(fill="x", pady=5)

pdb_file_entry = tk.Entry(hetero_input_frame,width=50)
pdb_file_entry.pack(side="left",padx=5)

hetero_residue_analyzer_btn = tk.Button(hetero_input_frame,text="hetero residue analyzer",command=select_pdb_file_heteroresidueanalysis)
hetero_residue_analyzer_btn.pack(side="left",padx=5)

output_hetero = tk.Text(hetero_residue_frame,width=80,height=10)
output_hetero.pack(fill='x',pady=5)

#******************atomic coordinates frame*****************************

atomic_coordinates_frame = tk.LabelFrame(hetero_tab,text="atomic coordinates analyzer",padx=10,pady=10)
atomic_coordinates_frame.pack(fill='x',pady=5,padx=5)

def select_pdb_file_atomicanalysis():
    filename = filedialog.askopenfilename(
        title = "select_pdb_file",
        filetypes=[("PDB files","*.pdb * .ent")]

    )
    pdb_file_entry.delete(0,"end")
    pdb_file_entry.insert(0,"filename")

    try:
        atomic_dictionary = analyzer.get_atomic_coordinates(filename)

        for d in atomic_dictionary:
            output_atomicoords.insert(
                tk.END,
                f"atom name:{d['atom name']}\n"
                f"residue:{d['residue']}\n"
                f"chain id:{d['chain']}\n"
                f"coordinates:{d['coordinates']}\n"
            )

    except Exception as e:
        messagebox.showerror("Error",str(e))


# input row frame (better alignment)
atomic_input_frame = tk.Frame(atomic_coordinates_frame)
atomic_input_frame.pack(fill="x", pady=5)


pdb_file_entry_atomicanalysis = tk.Entry(atomic_input_frame,width=50)
pdb_file_entry_atomicanalysis.pack(side="left",padx=5)

atomic_analyzer_btn =  tk.Button(atomic_input_frame,text="get atomic coordinates",command = select_pdb_file_atomicanalysis)
atomic_analyzer_btn.pack(side="left",padx=5)

output_atomicoords = tk.Text(atomic_coordinates_frame,width=80,height=10)
output_atomicoords.pack(fill='x',pady=5)


root.mainloop()