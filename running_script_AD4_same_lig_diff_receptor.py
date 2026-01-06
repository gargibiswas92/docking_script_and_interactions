import pandas as pd
import os
import subprocess

#df = pd.read_csv("CENTROID.txt", sep="\s", names=['PDB', 'LIG', 'Chain', 'pdb_lig', 'pdb1', 'pdb2', 'Centx', 'Centy', 'Centz'], header=0)
df = pd.read_csv("CENTROID.txt", delim_whitespace=True)
pdb_id = df['PDB']
cent_x  = df['Centx']
cent_y  = df['Centy']
cent_z  = df['Centz']
chain_id = df['Chain']

os.system(f"mkdir complex")
os.system(f"mkdir dlgs")

def making_complex(receptor_file, ligand_file, pdb_name):
    with open(receptor_file) as fp:
        data = fp.read()
    with open(ligand_file) as fp:
        data2 = fp.read()
        data += data2
    with open (str(pdb_name)+'_LP40_complex.pdb', 'w') as fp:
        fp.write(data)
        fp.close()

for i in range(len(pdb_id)):
    pdbs = pdb_id[i]
    cent=f"{cent_x[i]:.2f},{cent_y[i]:.2f},{cent_z[i]:.2f}"
    #cent = f"{cent_x[i]},{cent_y[i]},{cent_z[i]}"
    protein="Prot_"+pdbs+"_"+chain_id+".pdbqt"
    prot_name="Prot_"+pdbs+"_"+chain_id
    print(protein, cent)
    path = os.getcwd()
    protein_path = str(path)+"/"+protein
    #print(protein_path)
    try:
        os.system(f"/home/apps/MGLTools-1.5.7/bin/pythonsh /home/apps/MGLTools-1.5.7/MGLToolsPckgs/AutoDockTools/Utilities24/prepare_gpf4.py -l LP-40.pdbqt -r {protein[0]} -p npts=75,75,75 -p gridcenter={cent}")
        os.system(f"./autogrid4 -p {prot_name[0]}.gpf -l {prot_name[0]}.glg")
        os.system(f"./autodock_gpu_128wi -L LP-40.pdbqt -M {prot_name[0]}.maps.fld -n 125 -N docked-ligand -x 0")
        os.system(f"/home/apps/MGLTools-1.5.7/bin/pythonsh /home/apps/MGLTools-1.5.7/MGLToolsPckgs/AutoDockTools/Utilities24/write_largest_cluster_ligand.py")
        os.system(f"obabel LP-40_BC.pdbqt -opdb -O docked_pose.pdb")
        os.system(f"obabel "+protein[0]+" -opdb -O "+pdbs+".pdb")
        making_complex(pdbs+".pdb", "docked_pose.pdb",pdbs)
        os.system(f"rm -rf *.map")
        os.system(f"rm -rf {prot_name[0]}.glg {prot_name[0]}.gpf {prot_name[0]}.maps.fld {prot_name[0]}.maps.xyz LP-40_BC.pdbqt {prot_name[0]}.pdb docked_pose.pdb")
        os.system(f"mv docked-ligand.dlg dlgs/{prot_name[0]}-LP-40.dlg")
        os.system(f"mv *complex.pdb complex/")
    except:
        print("For "+pdbs[0]+" docking could not be performed.")