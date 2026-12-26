import numpy as np

from dna_features_viewer import GraphicRecord


def test_reversed_crop():
    record = GraphicRecord(sequence_length=30, first_index=10)
    with np.testing.assert_raises(ValueError):
        record.crop((25, 15))
    assert record.crop((15, 25)).sequence_length == 10
