# Data

## What it is
A table of 1,128 small molecules, each with a measured water solubility (log10 of moles per litre) and the
prediction of the original ESOL ("estimated solubility") model. It is commonly called the ESOL or Delaney
dataset and is one of the standard small benchmarks for molecular property prediction.

## Where this repository gets it

| | |
|---|---|
| Address | `https://deepchemdata.s3-us-west-1.amazonaws.com/datasets/delaney-processed.csv` |
| Host | The DeepChem project's public data bucket (the copy used by the MoleculeNet benchmark) |
| Retrieved | 2026-12-03 |
| Size | 96,699 bytes, 1,128 data rows |
| SHA-256 | `8c06a76f0c6487d29ab0f903e6a7a7139f189ab3c1178f159c8be8964602f189` |

`solsplit fetch` downloads the file to `data/` and refuses to continue if the fingerprint differs.

## Origin
The measurements and the shipped predictions originate from: J. S. Delaney, "ESOL: Estimating Aqueous
Solubility Directly from Molecular Structure", *Journal of Chemical Information and Computer Sciences*,
2004. That paper was **not read** for this project (it is behind a publisher's paywall); this citation is
given so the origin can be traced, not as a source for any number here.

## Licence
**No licence is stated at the download address.** For that reason the file is **not redistributed** in this
repository: the code downloads it from its public host each time. If you reuse the data, check the terms
of the DeepChem project and of the original publication yourself.

## Columns used
- `smiles`: the molecule, as text.
- `measured log solubility in mols per litre`: the target.
- `ESOL predicted log solubility in mols per litre`: the original model's prediction, used only for
  comparison.

The other columns in the file (molecular weight, ring count and so on) are ignored; the four descriptors
are recomputed from the SMILES with RDKit so that the calculation is visible in `src/solsplit/features.py`.

## Known issues found by this project
- 11 molecules appear twice (22 rows); 6 of those pairs carry two different measured values, the largest
  gap being 1.03 log units. They are left in, and the leak check counts them.
- Some SMILES strings in the file carry trailing spaces; they are stripped on load.
