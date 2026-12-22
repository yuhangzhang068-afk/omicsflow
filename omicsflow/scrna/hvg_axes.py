"""Shared domain for both log-log HVG views."""
import numpy as np
import pandas as pd


def positive_pairs(table):
    columns = ["means", "variances"]
    if not set(columns).issubset(table.columns):
        return table.iloc[:0]
    xy = table[columns].apply(pd.to_numeric, errors="coerce")
    values = xy.to_numpy(dtype=float, na_value=np.nan)
    valid = np.isfinite(values) & (values > 0)
    return table.assign(**{k: xy[k] for k in columns}).loc[valid.all(axis=1)]
