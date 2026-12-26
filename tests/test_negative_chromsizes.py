import numpy as np
import pandas as pd

from cooler.util import binnify


def test_negative_chromsizes():
    with np.testing.assert_raises(ValueError):
        binnify(pd.Series({"chr1": 25, "chr2": -1}), 10)
    bins = binnify(pd.Series({"chr1": 25, "chr2": 0}), 10)
    assert bins["end"].tolist() == [10, 20, 25]
