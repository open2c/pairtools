# -*- coding: utf-8 -*-
import os
import sys

import pytest
from click.testing import CliRunner

from pairtools.cli import cli

import subprocess

testdir = os.path.dirname(os.path.realpath(__file__))


@pytest.fixture
def sam_tag_inputs(tmp_path):
    sam = tmp_path / "tags.sam"
    sam.write_text(
        "@HD\tVN:1.6\n"
        "@SQ\tSN:chr1\tLN:1000\n"
        "r1\t65\tchr1\t10\t60\t4M\t=\t20\t0\tACGT\tIIII\txz:Z:left\tAS:i:30\ta3:i:1\n"
        "r1\t129\tchr1\t20\t60\t4M\t=\t10\t0\tACGT\tIIII\txz:Z:right\tAS:i:40\ta3:i:2\n"
    )
    chromsizes = tmp_path / "chrom.sizes"
    chromsizes.write_text("chr1\t1000\n")
    return ["-c", str(chromsizes), str(sam)]


@pytest.mark.parametrize("command", ["parse", "parse2"])
def test_parse_reads_lowercase_sam_tags(command, sam_tag_inputs):
    result = CliRunner().invoke(cli, [command, "--add-columns", "xz,AS,a3,mapq", *sam_tag_inputs])
    assert result.exit_code == 0, result.output
    columns = next(line for line in result.stdout.splitlines() if line.startswith("#columns:"))
    row = next(line for line in result.stdout.splitlines() if not line.startswith("#"))
    assert columns.split()[-8:] == ["xz1", "xz2", "AS1", "AS2", "a31", "a32", "mapq1", "mapq2"]
    assert row.split("\t")[-8:] == ["left", "right", "30", "40", "1", "2", "60", "60"]


@pytest.mark.parametrize("tag", ["1a", "a_", "éa"])
def test_parse_rejects_invalid_sam_tags(tag, sam_tag_inputs):
    result = CliRunner().invoke(cli, ["parse2", "--add-columns", tag, *sam_tag_inputs])
    assert result.exit_code == 1
    assert str(result.exception) == f"{tag} is not a valid extra column"


def test_mock_pysam_parse2_read():
    mock_sam_path = os.path.join(testdir, "data", "mock.parse2.sam")
    mock_chroms_path = os.path.join(testdir, "data", "mock.chrom.sizes")
    try:
        result = subprocess.check_output(
            [
                "python",
                "-m",
                "pairtools",
                "parse2",
                "-c",
                mock_chroms_path,
                "--add-pair-index",
                "--flip",
                "--report-position",
                "junction",
                "--report-orientation",
                "pair",
                mock_sam_path,
            ],
        ).decode("ascii")
    except subprocess.CalledProcessError as e:
        print(e.output)
        print(sys.exc_info())
        raise e

    # check if the header got transferred correctly
    sam_header = [l.strip() for l in open(mock_sam_path, "r") if l.startswith("@")]
    pairsam_header = [l.strip() for l in result.split("\n") if l.startswith("#")]
    for l in sam_header:
        assert any([l in l2 for l2 in pairsam_header])

    # check that the pairs got assigned properly
    id_counter = 0
    prev_id = ""
    for l in result.split("\n"):
        if l.startswith("#") or not l:
            continue

        if prev_id == l.split("\t")[0]:
            id_counter += 1
        else:
            id_counter = 0
        prev_id = l.split("\t")[0]

        assigned_pair = l.split("\t")[1:8] + l.split("\t")[-2:]
        print(l.split("SIMULATED:", 1)[1].split("\031", 1)[0].split("|"), id_counter)
        simulated_pair = (
            l.split("SIMULATED:", 1)[1]
            .split("\031", 1)[0]
            .split("|")[id_counter]
            .split(",")
        )
        print(assigned_pair)
        print(simulated_pair, prev_id)
        print()

        assert assigned_pair == simulated_pair


def test_mock_pysam_parse2_pair():
    mock_sam_path = os.path.join(testdir, "data", "mock.parse-all.sam")
    mock_chroms_path = os.path.join(testdir, "data", "mock.chrom.sizes")
    try:
        result = subprocess.check_output(
            [
                "python",
                "-m",
                "pairtools",
                "parse2",
                "-c",
                mock_chroms_path,
                "--add-pair-index",
                "--flip",
                "--report-position",
                "outer",
                "--report-orientation",
                "pair",
                mock_sam_path,
            ],
        ).decode("ascii")
    except subprocess.CalledProcessError as e:
        print(e.output)
        print(sys.exc_info())
        raise e

    # check if the header got transferred correctly
    sam_header = [l.strip() for l in open(mock_sam_path, "r") if l.startswith("@")]
    pairsam_header = [l.strip() for l in result.split("\n") if l.startswith("#")]
    for l in sam_header:
        assert any([l in l2 for l2 in pairsam_header])

    # check that the pairs got assigned properly
    id_counter = 0
    prev_id = ""
    for l in result.split("\n"):
        if l.startswith("#") or not l:
            continue

        if prev_id == l.split("\t")[0]:
            id_counter += 1
        else:
            id_counter = 0
        prev_id = l.split("\t")[0]

        assigned_pair = l.split("\t")[1:8] + l.split("\t")[-2:]
        simulated_pair = (
            l.split("SIMULATED:", 1)[1]
            .split("\031", 1)[0]
            .split("|")[id_counter]
            .split(",")
        )
        print(assigned_pair)
        print(simulated_pair, prev_id)
        print()

        assert assigned_pair == simulated_pair


def test_mock_pysam_parse2_single_end():
    
    """Testing single-end mode for parse2, no-flip mode.
    --report-position is outer (parse2 default)
    --report-orientation is pair (parse2 default)
    """

    mock_sam_path = os.path.join(testdir, "data", "mock.parse2-single-end.sam")
    mock_chroms_path = os.path.join(testdir, "data", "mock.chrom.sizes")
    try:
        result = subprocess.check_output(
            [
                "python",
                "-m",
                "pairtools",
                "parse2",
                "-c",
                mock_chroms_path,
                "--single-end",
                "--add-pair-index",
                "--no-flip",
                "--report-position",
                "outer",
                "--report-orientation",
                "pair",
                mock_sam_path,
            ],
        ).decode("ascii")
    except subprocess.CalledProcessError as e:
        print(e.output)
        print(sys.exc_info())
        raise e

    # check if the header got transferred correctly
    sam_header = [l.strip() for l in open(mock_sam_path, "r") if l.startswith("@")]
    pairsam_header = [l.strip() for l in result.split("\n") if l.startswith("#")]
    for l in sam_header:
        assert any([l in l2 for l2 in pairsam_header])

    # check that the pairs got assigned properly
    id_counter = 0
    prev_id = ""
    for l in result.split("\n"):
        if l.startswith("#") or not l:
            continue

        if prev_id == l.split("\t")[0]:
            id_counter += 1
        else:
            id_counter = 0
        prev_id = l.split("\t")[0]

        assigned_pair = l.split("\t")[1:8] + l.split("\t")[-2:]
        print(l.split("SIMULATED:", 1)[1].split("\031", 1)[0].split("|"), id_counter)
        simulated_pair = (
            l.split("SIMULATED:", 1)[1]
            .split("\031", 1)[0]
            .split("|")[id_counter]
            .split(",")
        )
        print(assigned_pair)
        print(simulated_pair, prev_id)
        print()

        assert assigned_pair == simulated_pair


def test_mock_pysam_parse2_single_end_expand():
    
    """Testing single-end mode for parse2, no-flip mode, with --expand.
    --report-position is outer (parse2 default)
    --report-orientation is pair (parse2 default)
    """

    mock_sam_path = os.path.join(testdir, "data", "mock.parse2-single-end.expand.sam")
    mock_chroms_path = os.path.join(testdir, "data", "mock.chrom.sizes")
    try:
        result = subprocess.check_output(
            [
                "python",
                "-m",
                "pairtools",
                "parse2",
                "-c",
                mock_chroms_path,
                "--single-end",
                "--expand",
                "--add-pair-index",
                "--no-flip",
                "--report-position",
                "outer",
                "--report-orientation",
                "pair",
                mock_sam_path,
            ],
        ).decode("ascii")
    except subprocess.CalledProcessError as e:
        print(e.output)
        print(sys.exc_info())
        raise e

    # check if the header got transferred correctly
    sam_header = [l.strip() for l in open(mock_sam_path, "r") if l.startswith("@")]
    pairsam_header = [l.strip() for l in result.split("\n") if l.startswith("#")]
    for l in sam_header:
        assert any([l in l2 for l2 in pairsam_header])

    # check that the pairs got assigned properly
    id_counter = 0
    prev_id = ""
    for l in result.split("\n"):
        if l.startswith("#") or not l:
            continue

        if prev_id == l.split("\t")[0]:
            id_counter += 1
        else:
            id_counter = 0
        prev_id = l.split("\t")[0]

        assigned_pair = l.split("\t")[1:8] + l.split("\t")[-2:]
        print(l.split("SIMULATED:", 1)[1].split("\031", 1)[0].split("|"), id_counter)
        simulated_pair = (
            l.split("SIMULATED:", 1)[1]
            .split("\031", 1)[0]
            .split("|")[id_counter]
            .split(",")
        )
        print(assigned_pair)
        print(simulated_pair, prev_id)
        print()

        assert assigned_pair == simulated_pair
