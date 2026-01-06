import re
import os

def find_the_docking_info(dlg_file):
    with open(dlg_file) as dlg:
        lines = dlg.readlines()

        poses = []
        for line in lines:
            match = re.match(r"\s*(\d+)\s*\|\s*(-?\d+\.\d+)\s*\|\s*(\d+)\s*\|\s*(-?\d+\.\d+)\s*\|\s*(\d+)", line)
            if match:
                cluster_rank = int(match.group(1))
                lowest_energy = float(match.group(2))
                run_number = int(match.group(3))
                mean_energy = float(match.group(4))
                num_in_cluster = int(match.group(5))
                poses.append((num_in_cluster, lowest_energy, run_number, cluster_rank, mean_energy))
                print(num_in_cluster, lowest_energy, run_number, cluster_rank, mean_energy)
            else:
                continue
        top5 = sorted(poses, key=lambda x: (-x[0], x[1]))[:5]
        #print("Number in largest cluster:",top5[0][0])
        #print("Lowest energy in largest cluster:",top5[0][1])
        #print("Run number of largest cluster:",top5[0][2])
        #print("Cluster rank of largest cluster:",top5[0][3])
        #print("Mean energy in largest cluster:",top5[0][4])
        return top5[0][0], top5[0][1], top5[0][3], top5[0][4]
    
pwd = os.getcwd()  
files = [f for f in os.listdir(pwd) if f.endswith(".dlg")]

inp = open('details.csv', 'w')
header = "PDB,Number_in_largest_cluster,Lowest_energy,Cluster_rank,Mean_energy"+'\n'
inp.writelines(header)

energy = []

for file in files:
    pdb_name = (file.split('.')[0]).split('_')[1]
    num_large_clus, lowest_ene, rank, mean_ene = find_the_docking_info(file)
    energy.append((pdb_name, num_large_clus,lowest_ene,rank,mean_ene))
    print(pdb_name, num_large_clus,lowest_ene,rank,mean_ene)

energy_sorted = sorted(energy, key=lambda x: (x[4]))
print(energy_sorted)
for item in energy_sorted:    
    text=f"{item[0]},{item[1]},{item[2]},{item[3]},{item[4]}"+'\n'
    inp.writelines(text)

inp.close() 
