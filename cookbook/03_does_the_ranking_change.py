"""Question: does the best model under a random split stay the best on unseen ring skeletons?

Run:  python cookbook/03_does_the_ranking_change.py     (about a minute)
Expected output:
    random   split, best to worst by RMSE: random_forest 0.70, shipped_predictions 0.91, linear_4_descriptors 1.02, mean_baseline 2.10
    scaffold split, best to worst by RMSE: random_forest 0.89, shipped_predictions 1.02, linear_4_descriptors 1.15, mean_baseline 2.37
"""
from solsplit import evaluate

res = evaluate.run_all(seeds=range(10))
for kind in ("random", "scaffold"):
    ms = res["summary"][kind]["models"]
    order = sorted(ms, key=lambda m: ms[m]["rmse"]["mean"])
    print(f"{kind:<8} split, best to worst by RMSE: " + ", ".join(f"{m} {ms[m]['rmse']['mean']:.2f}" for m in order))
