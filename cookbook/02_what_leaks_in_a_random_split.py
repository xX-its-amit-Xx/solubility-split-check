"""Question: in ONE random split, how many test molecules have a close relative in training?

Run:  python cookbook/02_what_leaks_in_a_random_split.py
Expected output:
    random   split: 226 test molecules, 2 identical to a training molecule, 122 share a ring skeleton with one
    scaffold split: 226 test molecules, 0 identical to a training molecule, 0 share a ring skeleton with one
"""
from solsplit import evaluate

prep = evaluate.prepare()
for kind in ("random", "scaffold"):
    r = evaluate.one_split(prep, kind, seed=0)
    lk = r["leak_check"]
    print(
        f"{kind:<8} split: {r['n_test']} test molecules, "
        f"{lk['test_molecules_identical_to_a_training_molecule']} identical to a training molecule, "
        f"{lk['test_molecules_sharing_a_scaffold_with_training']} share a ring skeleton with one"
    )
