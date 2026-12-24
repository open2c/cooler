import pandas as pd

from cooler.util import GenomeSegmentation, balanced_partition, binnify


def test_partition_list_loadings():
    sizes = pd.Series({"chr2": 40, "chr1": 40})
    gs = GenomeSegmentation(sizes, binnify(sizes, 10))
    expected = [("chr2", 0, 20), ("chr2", 20, 40), ("chr1", 0, 40)]
    assert balanced_partition(gs, 2, gs.contigs, [2, 1]) == expected
    weights = pd.Series({"chr1": 1, "chr2": 2})
    assert balanced_partition(gs, 2, gs.contigs, weights) == expected
    assert balanced_partition(gs, 2, ["chr1"], [2, 1]) == expected[-1:]
