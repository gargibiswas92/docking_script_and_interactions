import os
fetch_pdb = '/home/gargi.biswas@sapt.local/FNDR_project/POSE_ANALYSIS/'
current_dir = '/home/gargi.biswas@sapt.local/FNDR_project/PLIP_WITH_DOCKED/'
files = os.listdir(fetch_pdb)
for file in files:
    if file.startswith('CHEMBL') and file.endswith('.pdb'):
        copy_file = 'cp '+fetch_pdb+file+' '+current_dir
        os.system(copy_file)
        run_plip='python running_PLIP_GB.py '+file
        os.system(run_plip)
        remove_file='rm -rf *.pdb'
        os.system(remove_file)