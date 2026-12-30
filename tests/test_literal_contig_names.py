from io import StringIO

import numpy as np

from cooler.util import read_chromsizes


def test_literal_contig_names():
    sizes = read_chromsizes(StringIO("NA\t12\nNULL\t8\n001\t4\n"), all_names=True)
    assert sizes.to_dict() == {"NA": 12, "NULL": 8, "001": 4}
    with np.testing.assert_raises(ValueError):
        read_chromsizes(StringIO("chr1\tNA\n"), all_names=True)
