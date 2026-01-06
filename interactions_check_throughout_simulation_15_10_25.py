import os
from math import sqrt
import time
import pymol as p
import xml.etree.ElementTree as ET
import sys
import os,glob, csv
from bs4 import BeautifulSoup as bs
from collections import defaultdict
from collections import Counter

#directory_traj = '/mnt/AI_Linux_RnD_Server/gargi.biswas/FNDR_project/CHEMBL340460/replica_1/results/prod/'
directory_traj = os.getcwd()
traj_file = directory_traj+'/md_fit_clean.xtc'
str_file = directory_traj+'/md_fit_clean.pdb'
outfile_name = 'md_interactions.csv'
start_time = time.time()

p.cmd.load(str_file)
p.cmd.load_traj(traj_file)

n_frames = p.cmd.count_frames()
try:
    os.mkdir(directory_traj+'frames')
except:
    print("directory exists")

interaction_counts = defaultdict(int)
frame_interactions = {}  # optional: per-frame detail

for i in range(1, n_frames + 1, 2):  # skip every 1 frame, change step as needed
    p.cmd.frame(i)
    print(f"Saving frame {i}")
    p.cmd.save(directory_traj+f"frames/frame_{i:04}.pdb", "all")
    pdb_file=directory_traj+f"frames/frame_{i:04}.pdb"
    frame_id = os.path.basename(pdb_file).split('.')[0]
    print(f"Checking interactions in frame {i}")
    os.system(f"plip -f {pdb_file} -x -q")
    report_path = "report.xml"
    tree = ET.parse(report_path)
    root = tree.getroot()
    interactions = root.find('.//interactions')
    this_frame = set()
    if interactions:
        for interaction_type in interactions:
            for interaction in interaction_type:
                # Define a unique "signature" for each interaction
                itype = interaction_type.tag[:-1]
                resnr = interaction.findtext('resnr')
                restype = interaction.findtext('restype')
                reschain = interaction.findtext('reschain')
                resnr_lig = interaction.findtext('resnr_lig')
                restype_lig = interaction.findtext('restype_lig')
                reschain_lig = interaction.findtext('reschain_lig')

                signature = f"{itype}:{restype}{resnr}{reschain}->{restype_lig}{resnr_lig}{reschain_lig}"
                #interaction_counts[signature] += 1
                this_frame.add(signature)

    frame_interactions[frame_id] = this_frame
    os.system("rm -rf "+pdb_file)
    os.system("rm -rf report.xml")
    os.system("rm -rf *_protonated.pdb")
    os.system("rm -rf plipfixed*.pdb")



# Flatten all interactions from all frames into a single list
all_interactions = [interaction for frame in frame_interactions.values() for interaction in frame]
interaction_counts = Counter(all_interactions)

with open(outfile_name, 'w') as f:
    f.write("Interaction_Signature,Frames_Occurred\n")
    for interaction, count in interaction_counts.items():
        print(f"{interaction}: {count} frames")
        f.write(f"{interaction},{count}\n")

# Write interaction persistence report
# with open(outfile_name, 'w') as f:
#     f.write("Interaction_Signature,Frames_Occurred\n")
#     for signature, count in interaction_counts.items():
#         f.write(f"{signature},{count}\n")

print("Saved interaction retention summary.")

end_time = time.time()
total_time = end_time - start_time
minutes = int(total_time // 60)
seconds = int(total_time % 60)

print(f"\nTotal time taken: {minutes} min {seconds} sec")
