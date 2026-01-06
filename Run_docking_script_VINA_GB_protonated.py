#!/bin/python

import numpy as np
import warnings, time, os, sys, shutil, csv, glob
from bs4 import BeautifulSoup as bs
import pandas as pd
from biopandas.pdb import PandasPdb
from rdkit import Chem
from rdkit.Chem.SaltRemover import SaltRemover
from rdkit.Chem import rdFMCS
from rdkit.Chem import AllChem
from rdkit.Chem import Draw
import numpy as np
from rdkit import Chem
from rdkit.Chem import rdFMCS
import re

def getting_pocket_information(pdbfilename, outfile_blind, outfile_sp, LIG_ID):
    ppdb = PandasPdb().read_pdb(pdbfilename)
    if not LIG_ID:
        ldb = ppdb
        minx, maxx = ldb.df['ATOM']['x_coord'].min(), ldb.df['ATOM']['x_coord'].max()
        cent_x, size_x = round((maxx + minx) / 2, 2), round(abs(maxx - minx) + 12, 2)
    
        miny, maxy = ldb.df['ATOM']['y_coord'].min(), ldb.df['ATOM']['y_coord'].max()
        cent_y, size_y = round((maxy + miny) / 2, 2), round(abs(maxy - miny) + 12, 2)

        minz, maxz = ldb.df['ATOM']['z_coord'].min(), ldb.df['ATOM']['z_coord'].max()
        cent_z, size_z = round((maxz + minz) / 2, 2), round(abs(maxz - minz) + 12, 2)
        ftt = open(outfile_blind, "w")
        ftt.write("Blind_docking:\n")
        ftt.write(str(cent_x) + '\t' + str(cent_y) + '\t' +str(cent_z) + '\n' )
        ftt.write(str(size_x) + '\t' + str(size_y) + '\t' +str(size_z) + '\n' )
        ftt.close()
    else:
        ldb = ppdb
        ldb.df['HETATM'] = ldb.df['HETATM'][ldb.df['HETATM']['residue_name'] == LIG_ID]
        ldbpath = 'ref_'+LIG_ID+'_lig.pdb'
        ldb.to_pdb(path= ldbpath, records=['HETATM'], gz=False, append_newline=True)
        minx, maxx = ldb.df['HETATM']['x_coord'].min(), ldb.df['HETATM']['x_coord'].max()
        cent_x, size_x = round((maxx + minx) / 2, 2), round(abs(maxx - minx) + 2, 2)

        miny, maxy = ldb.df['HETATM']['y_coord'].min(), ldb.df['HETATM']['y_coord'].max()
        cent_y, size_y = round((maxy + miny) / 2, 2), round(abs(maxy - miny) + 2, 2)

        minz, maxz = ldb.df['HETATM']['z_coord'].min(), ldb.df['HETATM']['z_coord'].max()
        cent_z, size_z = round((maxz + minz) / 2, 2), round(abs(maxz - minz) + 2, 2)
        ftt = open(outfile_sp, "a+")
        ftt.write(LIG_ID + '\n')
        ftt.write(str(cent_x) + '\t' + str(cent_y) + '\t' +str(cent_z) + '\n' )
        ftt.write(str(size_x) + '\t' + str(size_y) + '\t' +str(size_z) + '\n' )
        ftt.close()
        return cent_x, cent_y, cent_z, size_x, size_y, size_z

def read_smiles_file(ligandsmifile):
    df_act = pd.read_csv(ligandsmifile, header=0, sep=',')
    cID = 'ID'
    cls = 'Compound_ID'
    smi = 'Smiles'
    return df_act

def read_log_file(filename):
    with open(filename, 'r') as file:
        lines = file.readlines()
    for i, line in enumerate(lines):
        if "mode |" in line:
            start_index = i + 3  # Skip 3 lines to reach the first data line
            print(start_index)
            break
        else:
            continue
    results = []
    for line in lines[start_index:]:
            parts = line.strip().split()
            if len(parts) >= 2:
                try:
                    mode = int(parts[0])
                    affinity = float(parts[1])
                    results.append((mode, affinity))
                except ValueError:
                    break
    return results

def extracting_models(pdbqt_name):
    os.system("sed '/MODEL 2/Q' "+pdbqt_name+" > dock-lig_out-1.pdbqt")
    os.system("awk '/MODEL 2/{flag=1} /MODEL 3/{flag=0} flag' "+pdbqt_name+" > dock-lig_out-2.pdbqt")
    os.system("awk '/MODEL 3/{flag=1} /MODEL 4/{flag=0} flag' "+pdbqt_name+" > dock-lig_out-3.pdbqt")
    os.system("awk '/MODEL 4/{flag=1} /MODEL 5/{flag=0} flag' "+pdbqt_name+" > dock-lig_out-4.pdbqt")
    os.system("awk '/MODEL 5/{flag=1} /MODEL 6/{flag=0} flag' "+pdbqt_name+" > dock-lig_out-5.pdbqt")
    os.system('obabel -ipdbqt dock-lig_out-1.pdbqt -opdb -O dock-lig_out-1.pdb')
    os.system('obabel -ipdbqt dock-lig_out-2.pdbqt -opdb -O dock-lig_out-2.pdb')
    os.system('obabel -ipdbqt dock-lig_out-3.pdbqt -opdb -O dock-lig_out-3.pdb')
    os.system('obabel -ipdbqt dock-lig_out-4.pdbqt -opdb -O dock-lig_out-4.pdb')
    os.system('obabel -ipdbqt dock-lig_out-5.pdbqt -opdb -O dock-lig_out-5.pdb')
    os.system('rm -rf dock-lig_out-1.pdbqt')
    os.system('rm -rf dock-lig_out-2.pdbqt')
    os.system('rm -rf dock-lig_out-3.pdbqt')
    os.system('rm -rf dock-lig_out-4.pdbqt')
    os.system('rm -rf dock-lig_out-5.pdbqt')

def prepare_complex(receptor_file, ligand_file, complex_file):
        data = data2 = ""
        with open(receptor_file) as fp1:
            data = fp1.read()
            data = data.replace('END','')
        with open(ligand_file) as fp2:
            data2 = fp2.read()
            data += "TER\n"
            data += data2
        with open (complex_file, 'w') as fp3:
            fp3.write(data)
        fp3.close()
###############################Start of code#########################################
####Inputs###################################
pdb_file_name='final_complex.pdb'
p_chain_id = 'A'
LIG_ID = 'LIG'
ligandsmifile = 'test.csv'
threshold = -6.0
usize_x, usize_y, usize_z = 30.0, 30.0, 30.0
num_modes = 5

################################END OF INPUTS#############################

ppdb = PandasPdb().read_pdb(pdb_file_name)
Protein_ID= os.path.splitext(pdb_file_name)[0]
p_chain_id = p_chain_id.upper()
LIG_ID = LIG_ID.upper()

#########################GETTING PARAMETERS########################################
p_chain = ppdb.df['ATOM']['chain_id'].tolist()
p_chain_id = str(p_chain[0])
ppdb.df['ATOM'] = ppdb.df['ATOM'][ppdb.df['ATOM']['chain_id'] == p_chain_id]
ppdbpath = 'final_model.pdb'
ppdb.to_pdb(path= ppdbpath,records=['ATOM'],gz=False,append_newline=True)
outfile_blind = 'whole_protein_pocket.txt'
outfile_sp = 'Ref_Lig_based_pocket.txt'

cent_x, cent_y, cent_z, size_x, size_y, size_z = getting_pocket_information(pdb_file_name, outfile_blind, outfile_sp, LIG_ID)
df_act = read_smiles_file(ligandsmifile)
smiles_act, smiles_id = df_act['Smiles'].tolist(), df_act['ID'].tolist()
#########################END OF PARAMETERS#############################################

########################START OF DOCKING###############################################

prepprot = '/home/apps/MGLTools-1.5.7/bin/pythonsh /home/apps/MGLTools-1.5.7/MGLToolsPckgs/AutoDockTools/Utilities24/prepare_receptor4.py -A bonds_hydrogens \
-U nphs_lps_waters_nonstdres_deleteAltB -r final_model.pdb -o final_model.pdbqt'
os.system(prepprot)

f = open('results_'+str(Protein_ID)+'_'+str(ligandsmifile), "w")
writer = csv.DictWriter(
    f, fieldnames=["ID", "Smiles", "Score1", "Score2", "Score3", "Score4", "Score5"])
writer.writeheader()

os.system('mkdir docked_ligands')
os.system('mkdir compound_images')
os.system('mkdir complex')
for idx, x in zip(smiles_id, smiles_act):
    try:
	os.system(f'obabel -:"{x}" -osmi -p7.4 -O pHsmi.txt')
        with open('pHsmi.txt', 'r') as file:
             file_content = file.read()
             smiles = file_content.split('\t')[0]
        os.system('obabel -:"'+smiles+'" -osdf -O lig2d.sdf --gen2D')
	os.system('rm -rf pHsmi.txt')
        os.system('obabel lig2d.sdf -osdf -O lig.sdf --gen3D')
        os.system('obabel lig.sdf -O lig_opt.pdb --minimize --sd --ff UFF -n 50000')
        os.system('obabel  lig2d.sdf -opng -O '+str(idx)+'.png')
        os.system('mv '+str(idx)+'.png compound_images')
        os.system('rm -rf output.sdf')
        os.system('rm -rf lig.sdf')
        os.system('rm -rf lig2D.sdf')
        os.system('/home/apps/MGLTools-1.5.7/bin/pythonsh /home/apps/MGLTools-1.5.7/MGLToolsPckgs/AutoDockTools/Utilities24/prepare_ligand4.py \
              -A bonds_hydrogens -U nphs_lps -l lig_opt.pdb -o lig.pdbqt')
        os.system('rm -rf lig_opt.pdb')
        print("Docking Started for "+str(idx), str(x))
        f= open("config.txt","w+")
        os.system('~/softwares/AutoDock-Vina-1.2.3/vina_1.2.3_linux_x86_64 --ligand '+'lig.pdbqt'+' \
                  --receptor final_model.pdbqt --center_x '+str(cent_x)+' --center_y '+str(cent_y)+' --center_z '+str(cent_z)+' --size_x '+str(size_x)+' \
                  --size_y '+str(size_y)+' --size_z '+str(size_z)+' --out \
                  dock-lig_out.pdbqt --num_modes 5 --exhaustiveness 24 --cpu 40 > dock-lig_out.log')
        results = read_log_file('dock-lig_out.log')
        pdbqt_name='dock-lig_out.pdbqt'
        extracting_models(pdbqt_name)
        score_list = []
        for m in range(len(results)):
            val = m+1
            mode, score = results[m][0], results[m][1]
            docked_lig = str(idx)+'_mode_'+str(mode)+'_'+str(score)+'.pdb'
            docked_complex = str(idx)+'_mode_'+str(mode)+'_'+str(score)+'complex.pdb'
            os.system('mv dock-lig_out-'+str(val)+'.pdb '+docked_lig)
            prepare_complex(ppdbpath, docked_lig, docked_complex)
            score_list.append(score)
            os.system('mv '+docked_complex+' complex')
            os.system('mv '+docked_lig+' docked_ligands')
        fg = open('results_'+str(Protein_ID)+'_'+str(ligandsmifile), "a+")
        sc1, sc2, sc3, sc4, sc5 = score_list[0], score_list[1], score_list[2], score_list[3], score_list[4]
        fg.write(str(idx)+','+str(x)+','+str(sc1)+','+str(sc2)+','+str(sc3)+','+str(sc4)+','+str(sc5)+'\n')
    except:
        print("Docking could not be performed for "+str(idx), str(x))

#################Create a Results .CSV File####################################

f.close()


