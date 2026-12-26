import numpy as np

from cooler.util import get_meta


def test_scalar_meta():
    meta = get_meta(["start", "end"], dtype=np.int32)
    assert meta.empty
    assert list(meta.dtypes) == [np.dtype("int32")] * 2
    assert get_meta(["name"]).dtypes.iloc[0] == np.dtype(object)
