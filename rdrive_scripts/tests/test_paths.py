"""Unit tests for SMB path helpers (no network)."""

from rdrive.smb import (
    build_smb_path,
    join_smb_relative_path,
    normalize_smb_relative_path,
)


def test_normalize_empty_and_dot():
    assert normalize_smb_relative_path("") == ""
    assert normalize_smb_relative_path(".") == ""
    assert normalize_smb_relative_path("./") == ""


def test_normalize_slashes_and_dots():
    assert normalize_smb_relative_path("Hidelab/data/raw") == "Hidelab\\data\\raw"
    assert normalize_smb_relative_path("Hidelab\\data\\raw") == "Hidelab\\data\\raw"
    assert normalize_smb_relative_path("a/./b") == "a\\b"
    assert normalize_smb_relative_path("\\a\\b\\") == "a\\b"


def test_join_relative_path():
    assert join_smb_relative_path("Hidelab", "data", "raw") == "Hidelab\\data\\raw"
    assert join_smb_relative_path("", "file.txt") == "file.txt"
    assert join_smb_relative_path("Hidelab", ".", "file.txt") == "Hidelab\\file.txt"
    assert join_smb_relative_path("base", "") == "base"


def test_build_smb_path():
    assert (
        build_smb_path("resfile.bidmc.harvard.edu", "research2", "Hidelab/data")
        == "\\\\resfile.bidmc.harvard.edu\\research2\\Hidelab\\data"
    )
    assert (
        build_smb_path("resfile.bidmc.harvard.edu", "research2", "")
        == "\\\\resfile.bidmc.harvard.edu\\research2"
    )
