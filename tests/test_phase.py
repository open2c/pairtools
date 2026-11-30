import pytest
from click.testing import CliRunner

from pairtools.cli import cli


@pytest.mark.parametrize("second_length", [100, 120])
def test_phase_collapses_chromosome_names_in_pairs_header(tmp_path, second_length):
    pairs = tmp_path / "example.pairs"
    pairs.write_text(
        "## pairs format v1.0\n"
        "#chromosomes: chr1_a chr2 chr1_b\n"
        "#chromsize: chr1_a 100\n"
        "#chromsize: chr2 200\n"
        f"#chromsize: chr1_b {second_length}\n"
        "#samheader: @SQ\tSN:chr1_a\tLN:100\n"
        "#columns: readID chrom1 pos1 chrom2 pos2 strand1 strand2 pair_type XB1 XB2 AS1 AS2 XS1 XS2\n"
        "r1\tchr1_a\t10\tchr1_b\t20\t+\t-\tUU\t\t\t30\t30\t0\t0\n"
        "r2\tchr2\t10\tchr2\t20\t+\t-\tUU\t\t\t30\t30\t0\t0\n"
    )

    result = CliRunner().invoke(cli, ["phase", "--phase-suffixes", "_a", "_b", str(pairs)])

    assert result.exit_code == 0, result.output
    lines = result.stdout.splitlines()
    assert "#chromosomes: chr1 chr2" in lines
    assert [line for line in lines if line.startswith("#chromsize:")] == [
        f"#chromsize: chr1 {second_length}",
        "#chromsize: chr2 200",
    ]
    assert "#samheader: @SQ\tSN:chr1_a\tLN:100" in lines
    rows = [line.split("\t") for line in lines if not line.startswith("#")]
    assert [(row[1], row[3], row[-2:]) for row in rows] == [
        ("chr1", "chr1", ["0", "1"]),
        ("chr2", "chr2", ["!", "!"]),
    ]
