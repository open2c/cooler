import numpy as np

from cooler.util import parse_humanized


def test_coordinate_prefix():
    for invalid in ("-10kb", "chr10"):
        with np.testing.assert_raises(ValueError):
            parse_humanized(invalid)
    assert parse_humanized(" 1.5Mb ") == 1500000
