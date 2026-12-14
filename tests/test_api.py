import os.path as op

import h5py
import numpy as np
import pandas as pd
import pytest
import scipy.sparse as sps

from cooler import api

testdir = op.realpath(op.dirname(__file__))
datadir = op.join(testdir, "data")


def test_info(mock_cooler):
    info = api.info(mock_cooler)
    assert isinstance(info, dict)


def test_chromtable(mock_cooler):
    table = api.chroms(mock_cooler)
    assert np.all(table["length"] == mock_cooler["chroms"]["length"])


def test_bintable(mock_cooler):
    chromID_lookup = pd.Series({"chr1": 0, "chr2": 1})
    lo, hi = 2, 10
    table = api.bins(mock_cooler, lo, hi)
    assert np.all(chromID_lookup[table["chrom"]] == mock_cooler["bins"]["chrom"][lo:hi])
    assert np.all(table["start"] == mock_cooler["bins"]["start"][lo:hi])
    assert np.all(table["end"] == mock_cooler["bins"]["end"][lo:hi])

    table = api.bins(mock_cooler, lo, hi, fields=["start", "end"])
    assert np.all(table["start"] == mock_cooler["bins"]["start"][lo:hi])
    assert np.all(table["end"] == mock_cooler["bins"]["end"][lo:hi])


def test_bintable_many_contigs():
    # In a file with many contigs, bins/chrom does not have an ENUM header,
    # so chromosome names are taken from the chroms/name
    clr = api.Cooler(op.join(datadir, "manycontigs.1.cool"))
    bins = clr.bins()[:10]
    assert isinstance(bins["chrom"].dtype, pd.CategoricalDtype)

    bins = clr.bins()[["chrom", "start"]][:10]
    assert isinstance(bins["chrom"].dtype, pd.CategoricalDtype)

    chroms = clr.bins()["chrom"][:10]
    clr.bins()["start"][:10]
    assert isinstance(chroms.dtype, pd.CategoricalDtype)


def test_pixeltable(mock_cooler):
    lo, hi = 2, 10
    table = api.pixels(mock_cooler, lo, hi, join=False)
    assert np.all(table["bin1_id"] == mock_cooler["pixels"]["bin1_id"][lo:hi])
    assert np.all(table["bin2_id"] == mock_cooler["pixels"]["bin2_id"][lo:hi])

    table = api.pixels(mock_cooler, lo, hi, join=True)
    assert table.shape == (hi - lo, len(mock_cooler["pixels"]) + 4)


def test_annotate(mock_cooler):
    clr = api.Cooler(mock_cooler)

    # works with full bin table / view or only required bins
    df = clr.matrix(as_pixels=True, balance=False).fetch("chr1")
    df1 = api.annotate(df, clr.bins()[:])
    df2 = api.annotate(df, clr.bins())
    df3 = api.annotate(df, clr.bins().fetch("chr1"))
    assert np.all(df1 == df2)
    assert np.all(df1 == df3)

    # works on empty dataframe
    df4 = api.annotate(df[0:0], clr.bins()[:])
    assert np.all(df4.columns == df3.columns)
    assert len(df4) == 0


def test_annotate_single_column_selector(mock_cooler):
    bins = api.Cooler(mock_cooler).bins()
    pixels = pd.DataFrame({"bin1_id": [0, 1], "bin2_id": [1, 2]})
    expected = api.annotate(pixels, bins[["start"]])
    assert expected.columns.tolist() == ["start1", "start2", "bin1_id", "bin2_id"]
    pd.testing.assert_frame_equal(api.annotate(pixels, bins["start"]), expected)


def test_annotate_negative_id_does_not_wrap_in_selector(mock_cooler):
    bins = api.Cooler(mock_cooler).bins()
    for size in (1, len(bins)):
        pixels = pd.DataFrame({"bin1_id": [-1] * size})
        with pytest.raises(IndexError):
            api.annotate(pixels, bins)


def test_annotate_uses_bin_labels_in_pixel_order():
    bins = pd.DataFrame({"value": [10, 30, 20]}, index=[0, 2, 1])
    pixels = pd.DataFrame({"bin1_id": [1, 0, 1], "bin2_id": [2, 1, 2]}, index=[9, 4, 9])
    result = api.annotate(pixels, bins, replace=True)
    expected = pd.DataFrame(
        {"value1": [20, 10, 20], "value2": [30, 20, 30]}, index=pixels.index
    )
    pd.testing.assert_frame_equal(result, expected)


def test_annotate_missing_bin_does_not_wrap_to_last_row():
    bins = pd.DataFrame({"value": [20, 30]}, index=pd.RangeIndex(2, 4))
    pixels = pd.DataFrame({"bin1_id": [1, 2]})
    result = api.annotate(pixels, bins)
    assert pd.isna(result.loc[0, "value1"])
    assert result.loc[1, "value1"] == 20


def test_annotate_gapped_bins():
    bins = pd.DataFrame({"value": [10, 30, 40]}, index=[1, 3, 4])
    pixels = pd.DataFrame({"bin2_id": [2, 3]})
    result = api.annotate(pixels, bins)
    assert pd.isna(result.loc[0, "value2"])
    assert result.loc[1, "value2"] == 30


@pytest.mark.parametrize("dtype", ["int64", "object", "float64"])
def test_annotate_empty_pixels_with_partial_bins(dtype):
    bins = pd.DataFrame({"value": [20, 30]}, index=pd.RangeIndex(2, 4))
    pixels = pd.DataFrame({"bin2_id": pd.Series(dtype=dtype)})
    result = api.annotate(pixels, bins)
    assert result.empty
    assert result.columns.tolist() == ["value2", "bin2_id"]
    assert result["bin2_id"].dtype == pixels["bin2_id"].dtype


def test_annotate_empty_pixels_with_selector(mock_cooler):
    bins = api.Cooler(mock_cooler).bins()
    pixels = pd.DataFrame(columns=["bin1_id", "bin2_id", "count"])
    result = api.annotate(pixels, bins["start"], replace=True)
    assert result.empty
    assert result.columns.tolist() == ["start1", "start2", "count"]


def test_annotate_with_partial_bins():
    # Addresses a bug where partial bin-table dataframes were sliced incorrectly,
    # specifically when the pixel dataframe happened to be shorter than it. This
    # led to incorrect NaNs in the join output.
    #
    # This is different from the case where there are pixels from bins that do
    # not appear in the provided partial bin-table dataframe. This will lead to
    # NaNs in the join but the result will be correct because those bins were
    # missing from the input. However, we may want to raise an error in such
    # cases, or disallow partial bin-table inputs entirely.
    clr = api.Cooler(op.join(datadir, "hg19.GM12878-MboI.matrix.2000kb.cool"))
    pix = clr.matrix(as_pixels=True, balance=False).fetch("chr2").iloc[:50]

    bins_chr2 = clr.bins().fetch("chr2")
    assert len(bins_chr2) > len(pix)

    out = api.annotate(pix, bins_chr2)

    for col in ["chrom1", "start1", "end1", "chrom2", "start2", "end2"]:
        assert out[col].notnull().all()


def test_annotate_with_partial_bins_and_partial_pixels():
    # Addresses a bug where annotating only certain pixels with a partial
    # bin-table dataframe would lead to IndexError

    clr = api.Cooler(op.join(datadir, "hg19.GM12878-MboI.matrix.2000kb.cool"))
    region = "chr2:0-1000000"

    pix = clr.matrix(as_pixels=True, balance=False).fetch(region)

    # Use partial bin table
    bins_region = clr.bins().fetch(region)
    out = api.annotate(pix, bins_region)
    for col in ["chrom1", "start1", "end1", "chrom2", "start2", "end2"]:
        assert out[col].notnull().all()

    # Compare with full bin table as selector
    pd.testing.assert_frame_equal(out, api.annotate(pix, clr.bins()))

    # Compare with full bin table materialized
    pd.testing.assert_frame_equal(out, api.annotate(pix, clr.bins()[:]))


def test_matrix():
    clr = api.Cooler(op.join(datadir, "yeast.10kb.cool"))
    region = ("chrI:100345-220254", "chrII:200789-813183")
    # numpy array
    clr.matrix(balance=False).fetch(*region)
    clr.matrix(balance=True).fetch(*region)
    clr.matrix(balance="weight").fetch(*region)
    clr.matrix(balance="weight", divisive_weights=True).fetch(*region)
    # sparse coo_matrix
    clr.matrix(sparse=True, balance=False).fetch(*region)
    clr.matrix(sparse=True, balance=True).fetch(*region)
    clr.matrix(sparse=True, balance="weight").fetch(*region)
    clr.matrix(sparse=True, balance="weight", divisive_weights=True).fetch(*region)
    # dataframe
    clr.matrix(as_pixels=True, join=False, balance=False).fetch(*region)
    clr.matrix(as_pixels=True, join=False, balance=True).fetch(*region)
    clr.matrix(as_pixels=True, join=True, balance=True).fetch(*region)
    clr.matrix(as_pixels=True, join=True, balance=True).fetch(*region)
    clr.matrix(as_pixels=True, join=True, balance="weight").fetch(*region)
    clr.matrix(
        as_pixels=True, join=True, balance="weight", divisive_weights=True
    ).fetch(*region)

    # Unbalanced and asymmetric cooler
    clr = api.Cooler(op.join(datadir, "toy.asymm.2.cool"))
    region = ("chr2", "chr1:2-24")
    # numpy array
    clr.matrix(balance=False).fetch(*region)
    with pytest.raises(ValueError):
        clr.matrix(balance=True).fetch(*region)
    # sparse coo_matrix
    clr.matrix(sparse=True, balance=False).fetch(*region)
    with pytest.raises(ValueError):
        clr.matrix(sparse=True, balance=True).fetch(*region)
    # dataframe
    clr.matrix(as_pixels=True, join=False, balance=False).fetch(*region)
    with pytest.raises(ValueError):
        clr.matrix(
            as_pixels=True, join=True, balance="weight", divisive_weights=True
        ).fetch(*region)


def test_cooler_class(mock_cooler):
    clr = api.Cooler(mock_cooler)
    assert clr.shape == (20, 20)

    # chrom table
    table = clr.chroms()[:]
    assert table["name"].tolist() == mock_cooler["chroms"]["name"].astype("U").tolist()
    assert np.all(table["length"] == mock_cooler["chroms"]["length"])

    # bin table
    table = clr.bins().fetch("chr1")
    assert np.all(table["start"] == mock_cooler["bins"]["start"][0:10])
    assert np.all(table["end"] == mock_cooler["bins"]["end"][0:10])

    # pixel table
    table = clr.pixels().fetch("chr1")

    # offsets
    assert clr.offset("chr1") == 0
    assert clr.extent("chr1") == (0, 10)

    # 2D range queries as rectangular or triangular
    A1 = np.triu(clr.matrix(balance=False).fetch("chr2"))
    df = clr.matrix(as_pixels=True, join=False, balance=False).fetch("chr2")
    i0 = clr.offset("chr2")
    i, j, v = df["bin1_id"], df["bin2_id"], df["count"]
    mat = sps.coo_matrix((v, (i - i0, j - i0)), (A1.shape))
    A2 = np.triu(mat.toarray())
    assert np.all(A1 == A2)


def test_cooler_class2():
    path = op.join(datadir, "toy.symm.upper.2.cool")
    with h5py.File(path, "r") as f:
        clr = api.Cooler(f)
        repr(clr)
        assert clr.root == "/"
        assert clr.filename == path
        assert isinstance(clr.store, h5py.File)
        with clr.open("r") as f:
            pass

    with pytest.raises(KeyError):
        api.Cooler(path + "::/does/not/exist")

    clr = api.Cooler(path)
    clr._load_dset("indexes/chrom_offset")
    clr._load_dset("indexes/bin1_offset")

    with clr.open("r") as f:
        pass

    assert clr.storage_mode == "symmetric-upper"
    assert clr.binsize == 2
    assert len(clr.chromsizes) == 2
    assert clr.info["nchroms"] == 2
    assert clr.chromnames == ["chr1", "chr2"]
    assert repr(clr) == '<Cooler "{}::{}">'.format("toy.symm.upper.2.cool", "/")


def test_cooler_bad_path_and_divisive_weights(tmp_path):
    path = str(tmp_path / "not.h5")
    with open(path, "w") as f:
        f.write("not hdf5")
    with pytest.raises(ValueError, match="Not a valid path"):
        api.Cooler(path, root="/")

    # Weights named like 4DN's divisive weights are applied by division
    import shutil

    from cooler.create._writer import _add_columns

    cool = str(tmp_path / "toy.cool")
    shutil.copy(op.join(datadir, "toy.symm.upper.2.cool"), cool)
    n_bins = api.Cooler(cool).info["nbins"]
    _add_columns(cool, "bins", {"VC": np.full(n_bins, 2.0)})
    clr = api.Cooler(cool)
    np.testing.assert_allclose(
        clr.matrix(balance="VC")[:], clr.matrix(balance=False)[:] / 4
    )
