import os
import pymol as p

fetch_pdb = os.getcwd() 
new_dir = "plip_output"  
path = os.path.join(fetch_pdb, new_dir)
os.makedirs(path)
files = os.listdir(fetch_pdb)
for file in files:
    if file.endswith('.pdb'):
        try:
            p.cmd.load(file)
            filename = str(file.split(".")[0])+"_mod.pdb"
            p.cmd.save(filename, "all") 
            run_plip='python running_PLIP_GB.py '+filename
            os.system(run_plip)
            remove_file='rm -rf plipfixled*.pdb *protonated.pdb report.xml'
            os.system(remove_file)
            move_file=f"mv *.csv {path}"
            os.system(move_file)
            p.cmd.delete("all")
        except:
            print(f"plip interactions could not be checked in {file}")
