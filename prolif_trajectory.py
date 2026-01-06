import MDAnalysis as mda
from rdkit.DataStructs import TanimotoSimilarity
import prolif

top_file = "complex.gro"
traj_file = "md_fit.xtc"

u = mda.Universe('md_clean_nowat.gro','md_clean_nowat.xtc')

#u = mda.Universe(top_file, traj_file, NoImplicit=False)
prot = u.select_atoms("protein")
lig = u.select_atoms("resname LIG")

system = u.select_atoms("all")

prot = u.select_atoms("protein")

lig = u.select_atoms("resname LIG")

fp = prolif.Fingerprint(['CationPi',
 'Cationic',
 'EdgeToFace',
 'FaceToFace',
 'HBAcceptor',
 'HBDonor',
 'Hydrophobic',
 'MetalAcceptor',
 'MetalDonor',
 'PiCation',
 'PiStacking',
 'VdWContact',
 'XBAcceptor',
 'XBDonor'])

elements = mda.topology.guessers.guess_types(u.atoms.names)
bonds = mda.topology.guessers.guess_bonds(system, system.positions)
u.add_TopologyAttr("elements", elements)
u.add_TopologyAttr("bonds", bonds)


fp.run(u.trajectory[1:10001:50], lig, prot, n_jobs =8)
df = fp.to_dataframe()
df.to_csv('IF_total.csv')
df.to_csv('IF_total.txt')

