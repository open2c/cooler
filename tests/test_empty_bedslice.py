import pandas as pd

from cooler.util import bedslice


def test_zero_width_bedslice():
    bins = pd.DataFrame({"chrom": ["a", "a"], "start": [0, 10], "end": [10, 20]})
    grouped = bins.groupby("chrom")
    for pos in (0, 5, 10, 20):
        result = bedslice(grouped, {"a": 20}, ("a", pos, pos))
        pd.testing.assert_frame_equal(result, bins.iloc[:0])
    result = bedslice(grouped, {"a": 20}, ("a", 5, 11))
    pd.testing.assert_frame_equal(result, bins)
