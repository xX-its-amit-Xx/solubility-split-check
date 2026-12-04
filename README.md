# solubility-split-check

**How much of a solubility model's test score is real prediction, and how much is having seen a close
relative of the test molecule during training?**

This repository takes one small, widely used public table of measured water solubility (1,128 molecules),
re-fits the classic four-input model that the table ships with, and then scores every model twice: once
with test molecules drawn at random, and once with test molecules whose ring skeleton never appears in
training. Everything runs on a laptop in about a minute.

## The answer

![Test error under a random split and a scaffold split](results/split_gap.png)

| Model | Test error, random split | Test error, scaffold split | Change |
|---|---|---|---|
| Mean baseline (predicts the training average; knows no chemistry) | 2.098 ± 0.067 | 2.365 ± 0.352 | +13% |
| Linear model, 4 descriptors (re-fit here) | 1.023 ± 0.063 | 1.146 ± 0.092 | +12% |
| Random forest, fingerprints + 4 descriptors | 0.700 ± 0.040 | 0.892 ± 0.060 | **+27%** |
| Predictions shipped with the table (not retrained, see below) | 0.914 ± 0.047 | 1.020 ± 0.076 | +12% |

Error is root-mean-square error (RMSE: square each miss, average, take the square root, so big misses
count more) in log10 of moles per litre; one unit is a factor of ten in solubility. Each cell is the mean ±
standard deviation over 10 random seeds, on about 226 test molecules per seed.

Three things to take from it:

1. **The flexible model loses the most.** The random forest's error rises 27% on unseen ring skeletons,
   about twice the 12% rise of the four-input linear model. A forest on substructure fingerprints can score
   by recognising families of molecules; four whole-molecule numbers cannot.
2. **The ranking does not change.** The forest is still the best model on the scaffold split (0.89 against
   1.15). The honest split shrinks its lead; it does not reverse it.
3. **Part of the rise is a harder test set, not lost memory.** The mean baseline, which cannot memorise
   anything, also gets 13% worse. See "What this does not show".

Full numbers, including mean absolute error and R², are in [`results/RESULTS.md`](results/RESULTS.md) and
[`results/results.json`](results/results.json).

## Did the replication work? Partly.

The table ships with a column of predictions from the original published model (known as ESOL, "estimated
solubility"). That model is a straight-line formula with four inputs: how oil-loving the molecule is
(logP), its molecular weight, its number of rotatable bonds, and the share of its atoms in aromatic rings.

| | RMSE on all 1,128 rows | R² |
|---|---|---|
| Predictions shipped with the table | 0.910 | 0.811 |
| The same four-input form, re-fit here | 1.009 | 0.768 |

- **Reproduced:** the form of the model. The re-fit's predictions track the shipped ones closely
  (correlation 0.968).
- **Not reproduced:** the accuracy. The re-fit is about 0.1 worse, and it disagrees with the shipped
  prediction by up to 2.8 units on single molecules. The rotatable-bond term comes out near zero here.
- **Likely reasons, not tested here:** the logP estimate here is RDKit's Crippen method, which is not the
  program the original used; and the shipped predictions come from a fit made by the original author,
  whose training set I have not reconstructed.
- **What I did not read:** the original paper (Delaney, 2004, *Journal of Chemical Information and Computer
  Sciences*) is behind a publisher's paywall. Nothing here is taken from it. "Replication" in this
  repository means "against the predictions column in the public table", not "against the paper's tables".

## Why the two splits differ: the mechanism

A model is trained on some molecules and tested on others. How you choose the "others" decides what the
test measures.

- **Random split.** Shuffle and cut. Chemistry datasets are full of families (the same ring system with
  different side groups), so most test molecules have a sibling in training. Here, on average 123 of 226
  test molecules share a ring skeleton with a training molecule, and about 4 are the *identical* molecule,
  because the table lists 11 molecules twice.
- **Scaffold split.** Reduce each molecule to its Bemis-Murcko scaffold (the rings and the chains linking
  them, side groups removed), then put whole scaffold groups on one side. Now 0 of 226 test molecules share
  a skeleton with training. The test asks: can you predict chemistry you have not seen?

The same principle applies wherever examples come in families: patients from the same hospital, frames
from the same video, sentences from the same document. If family members sit on both sides of the split,
the test score partly measures recognition.

### Leak check

| Check (mean over 10 seeds) | Random split | Scaffold split |
|---|---|---|
| Test molecules identical to a training molecule | 4.1 | 0 |
| Test molecules sharing a ring skeleton with a training molecule | 123.3 | 0 |
| Median similarity of a test molecule to its nearest training molecule (0 to 1) | 0.55 | 0.42 |
| Share of test molecules with a near-twin in training (similarity ≥ 0.7) | 22% | 8% |

Similarity is Tanimoto similarity on Morgan fingerprints: the number of substructure flags two molecules
share, divided by the number present in either. Note that the scaffold split lowers similarity but does
not remove it: 8% of test molecules still have a near-twin in training with a different skeleton.

## Run it

```bash
git clone <this repository> && cd solubility-split-check
python -m venv .venv && . .venv/bin/activate      # Windows: .venv\Scripts\activate
pip install -e ".[test]"
solsplit run          # downloads the table (about 100 KB), runs everything, rewrites results/
pytest                # 16 tests, about 30 seconds
```

Needs Python 3.10 or newer. Tested with Python 3.14, RDKit 2026.03, scikit-learn 1.9, numpy 2.5,
pandas 3.0. Results are deterministic for a given seed on one machine; small differences in the last digit
between library versions are possible.

## Cookbook

Each script answers one question and prints its expected output in its own header.

| Script | Question |
|---|---|
| [`cookbook/01_one_molecule.py`](cookbook/01_one_molecule.py) | What does the model actually see when it looks at one molecule? |
| [`cookbook/02_what_leaks_in_a_random_split.py`](cookbook/02_what_leaks_in_a_random_split.py) | In one random split, how many test molecules have a close relative in training? |
| [`cookbook/03_does_the_ranking_change.py`](cookbook/03_does_the_ranking_change.py) | Does the best model under a random split stay the best on unseen ring skeletons? |

## What this does not show

- **It does not isolate "memory" cleanly.** 317 of the 1,128 molecules have no ring at all. They form one
  scaffold group too large for the test set, so under the scaffold split they are always in training and
  the test set contains only ring-bearing molecules. The test sets of the two splits therefore differ in
  kind, not only in novelty, which is why even the mean baseline gets worse. The 27% figure mixes both
  effects.
- **One dataset, 1,128 molecules.** Nothing here says how large the gap is for other properties or larger
  datasets.
- **The shipped predictions are not a fair competitor in the table above.** They were produced by a model
  whose fit saw these molecules, so their test error is not a held-out error under either split.
- **No tuning.** The forest uses 300 trees and default settings. A tuned model, or a neural network, could
  behave differently in either direction.
- **A scaffold split is one definition of "unfamiliar".** Two molecules with different skeletons can still
  be chemically close, as the leak check shows.
- **Measurement noise sets a floor.** Six of the 11 duplicated molecules carry two different measured
  values, up to 1.03 units apart. No model can be expected to beat the disagreement between measurements.

## Data

See [`DATA.md`](DATA.md). The table is downloaded at run time and verified against a recorded SHA-256
fingerprint; it is not stored in this repository.

## Terms

- **SMILES**: a way of writing a molecule as a line of text, for example `CCO` for ethanol.
- **RDKit**: an open-source chemistry library that reads SMILES and computes molecular properties.
- **logP**: log of the ratio of a compound's concentration in oil (octanol) to water. Higher means more
  oil-loving and usually less water-soluble.
- **Morgan fingerprint**: a list of 2,048 yes/no flags, each marking the presence of a small substructure.
- **Random forest**: a model that averages the predictions of many decision trees.
- **RMSE, MAE, R²**: root-mean-square error; mean absolute error; the share of the variation in the
  measurements that the predictions account for (1 is perfect, 0 is no better than the average).

## Licence and authorship

Code: GPL-3.0-or-later, see [`LICENSE`](LICENSE). Built with AI assistance; reviewed and run by the author.

## Sibling project

[`conformal-coverage-check`](https://github.com/xX-its-amit-Xx/conformal-coverage-check) asks the next
question on the same table: when the model also states how sure it is, does that statement survive the
scaffold split? A 90% prediction interval holds at 91% on a random split and 79% on unseen scaffolds, on
10 of 10 seeds.
