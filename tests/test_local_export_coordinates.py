from dna_features_viewer import GraphicFeature, GraphicRecord


def test_local_export_coordinates():
    feature = GraphicFeature(start=5, end=8, strand=-1, label="A")
    record = GraphicRecord(sequence="ACGTACGTAA", features=[feature])
    cropped = record.crop((4, 9))
    exported = cropped.to_biopython_record(cropped.sequence)
    loc = exported.features[0].location
    assert (int(loc.start), int(loc.end), loc.strand) == (1, 4, -1)
    assert (cropped.features[0].start, cropped.features[0].end) == (5, 8)
    original = record.to_biopython_record(record.sequence)
    assert int(original.features[0].location.start) == 5
