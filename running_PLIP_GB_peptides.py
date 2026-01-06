import os,glob, csv
from bs4 import BeautifulSoup as bs
import xml.etree.ElementTree as ET
import csv
import sys

def extract_interactions_to_csv(xml_path, output_csv_path):
    tree = ET.parse(xml_path)
    root = tree.getroot()

    interactions = root.find('.//interactions')
    all_data = []

    for interaction_type in interactions:
        for interaction in interaction_type:
            itype = interaction_type.tag[:-1].capitalize().replace('_', ' ')  # e.g., "Hydrophobic interaction"

            # Protein residue
            resnr = interaction.findtext('resnr')
            reschain = interaction.findtext('reschain')
            restype = interaction.findtext('restype')

            # Ligand residue
            resnr_lig = interaction.findtext('resnr_lig')
            reschain_lig = interaction.findtext('reschain_lig')
            restype_lig = interaction.findtext('restype_lig')

            # Protein atom indices
            prot_atom_idxs = []
            prot_idx_list = interaction.find('prot_idx_list')
            if prot_idx_list is not None:
                prot_atom_idxs = [idx.text for idx in prot_idx_list.findall('idx')]
            else:
                protcarbonidx = interaction.findtext('protcarbonidx')
                if protcarbonidx:
                    prot_atom_idxs = [protcarbonidx]

            # Ligand atom indices
            lig_atom_idxs = []
            lig_idx_list = interaction.find('lig_idx_list')
            if lig_idx_list is not None:
                lig_atom_idxs = [idx.text for idx in lig_idx_list.findall('idx')]
            else:
                ligcarbonidx = interaction.findtext('ligcarbonidx')
                if ligcarbonidx:
                    lig_atom_idxs = [ligcarbonidx]

            # Distance (if available)
            distance = interaction.findtext('dist')

            # Append row
            all_data.append({
                "Interaction_Type": itype,
                "Protein_Residue_Name": restype,
                "Protein_Residue_Number": resnr,
                "Protein_Chain": reschain,
                "Protein_Atom_Indices": ";".join(prot_atom_idxs),
                "Ligand_Residue_Name": restype_lig,
                "Ligand_Residue_Number": resnr_lig,
                "Ligand_Chain": reschain_lig,
                "Ligand_Atom_Indices": ";".join(lig_atom_idxs),
                "Distance": distance
            })

    # Write to CSV
    with open(output_csv_path, mode='w', newline='') as csvfile:
        fieldnames = [
            "Interaction_Type",
            "Protein_Residue_Name",
            "Protein_Residue_Number",
            "Protein_Chain",
            "Protein_Atom_Indices",
            "Ligand_Residue_Name",
            "Ligand_Residue_Number",
            "Ligand_Chain",
            "Ligand_Atom_Indices",
            "Distance"
        ]
        writer = csv.DictWriter(csvfile, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(all_data)

    print(f"Saved interaction data to: {output_csv_path}")

# path=os.getcwd()
# folder=glob.glob(path+"/"+"original_PDB/")
working_dir = os.getcwd()
filename = sys.argv[1]
input_file = working_dir+'/'+filename
original_output_file = working_dir+'/report.xml'
basename = os.path.splitext(filename)[0]
desired_output_file = working_dir+'/'+basename+'_int.csv'
os.system('plip -f '+str(input_file)+' -xv --peptides B')
extract_interactions_to_csv(original_output_file, desired_output_file)
