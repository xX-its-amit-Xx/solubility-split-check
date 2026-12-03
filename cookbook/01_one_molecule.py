"""Question: what does the model actually see when it looks at one molecule?

Run:  python cookbook/01_one_molecule.py
Expected output (aspirin):
    canonical SMILES : CC(=O)Oc1ccccc1C(=O)O
    scaffold         : c1ccccc1
    logp             : 1.31
    mol_weight       : 180.16
    rotatable_bonds  : 2
    aromatic_prop.   : 0.46
"""
from solsplit import features

aspirin = "CC(=O)OC1=CC=CC=C1C(=O)O"
logp, mw, rot, arom = features.four_descriptors(aspirin)
print(f"canonical SMILES : {features.canonical(aspirin)}")
print(f"scaffold         : {features.scaffold(aspirin)}")
print(f"logp             : {logp:.2f}")
print(f"mol_weight       : {mw:.2f}")
print(f"rotatable_bonds  : {rot:.0f}")
print(f"aromatic_prop.   : {arom:.2f}")
