from dna_features_viewer import GraphicFeature


def test_split_preserves_feature_length():
    feature = GraphicFeature(start=10, end=30, strand=-1)
    left, right = feature.split_in_two(18)
    assert (left.start, left.end) == (10, 18)
    assert (right.start, right.end) == (18, 30)
    assert left.length + right.length == feature.length
    assert not left.overlaps_with(right)
    assert left.strand == right.strand == -1
