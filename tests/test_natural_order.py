import numpy as np

from cooler.util import argnatsort


def test_variable_length_keys():
    names = ["chr10", "chr2_alt", "chrX", "chr2", "chr2"]
    expected = [3, 4, 1, 0, 2]
    np.testing.assert_array_equal(argnatsort(names), expected)
    np.testing.assert_array_equal(argnatsort(iter(names)), expected)
