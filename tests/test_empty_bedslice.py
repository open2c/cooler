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


def test_empty_string_region_keeps_chromosome_schema():
    bins = pd.DataFrame(
        {"chrom": pd.Categorical(["a", "b"]), "start": [0, 0], "end": [10, 20]},
        index=[7, 8],
    )
    grouped = bins.groupby("chrom", observed=True)
    sizes = pd.Series({"a": 10, "b": 20})
    result = bedslice(grouped, sizes, "b:12-12")
    pd.testing.assert_frame_equal(result, bins.iloc[1:1])
    pd.testing.assert_frame_equal(bedslice(grouped, sizes, "b:12-13"), bins.iloc[1:])
