from pairtools.lib.stats import parse_number


def test_read_numeric_statistics():
    for value in (0.000001, -1.25, 3.2e12):
        assert parse_number(str(value)) == value
    assert parse_number("1E-05") == 0.00001
    assert isinstance(parse_number("123"), int)
    assert parse_number("chr1") == "chr1"
