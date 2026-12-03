"""The four predictors that are compared."""
from __future__ import annotations

import numpy as np
from sklearn.ensemble import RandomForestRegressor
from sklearn.linear_model import LinearRegression


class MeanBaseline:
    """Predict the training-set average for every molecule. Knows no chemistry."""

    def fit(self, X, y):
        self.mean_ = float(np.mean(y))
        return self

    def predict(self, X):
        return np.full(len(X), self.mean_)


def make_linear():
    """Ordinary least squares on the four descriptors (the classic model's form)."""
    return LinearRegression()


def make_forest(seed: int):
    """300 decision trees on substructure fingerprints plus the four descriptors."""
    return RandomForestRegressor(n_estimators=300, min_samples_leaf=1, n_jobs=2, random_state=seed)


def rmse(y, p) -> float:
    y, p = np.asarray(y, float), np.asarray(p, float)
    return float(np.sqrt(np.mean((y - p) ** 2)))


def mae(y, p) -> float:
    y, p = np.asarray(y, float), np.asarray(p, float)
    return float(np.mean(np.abs(y - p)))


def r2(y, p) -> float:
    y, p = np.asarray(y, float), np.asarray(p, float)
    ss_res = float(np.sum((y - p) ** 2))
    ss_tot = float(np.sum((y - np.mean(y)) ** 2))
    return 1.0 - ss_res / ss_tot if ss_tot else float("nan")
