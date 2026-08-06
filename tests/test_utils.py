"""Tests for utility functions — multi-frame XYZ parsing."""

import pytest
from pathlib import Path
from mol_conversion import split_multiframe_xyz, split_multiframe_xyz_with_comments


class TestMultiframeXYZ:
    """Tests for multi-frame XYZ splitting functions."""

    @pytest.fixture
    def test_xyz_string(self):
        test_file = Path(__file__).parent / "data" / "test.xyz"
        if test_file.exists():
            return test_file.read_text()
        pytest.skip(f"Test file {test_file} not found")

    def test_split_real_file(self, test_xyz_string):
        frames = split_multiframe_xyz(test_xyz_string)
        assert isinstance(frames, list)
        assert len(frames) > 1

        for frame in frames:
            assert isinstance(frame, str)
            assert len(frame) > 0
            lines = frame.strip().split("\n")
            assert len(lines) >= 3
            assert lines[0].strip().isdigit()

    def test_split_with_comments_real_file(self, test_xyz_string):
        frames, comments = split_multiframe_xyz_with_comments(test_xyz_string)
        assert isinstance(frames, list)
        assert isinstance(comments, list)
        assert len(frames) == len(comments)
        assert len(frames) > 1

        for comment in comments:
            assert isinstance(comment, str)
            assert len(comment) >= 0

    def test_empty_xyz_string(self):
        frames = split_multiframe_xyz("")
        assert isinstance(frames, list)
        assert len(frames) == 0

    def test_invalid_xyz_string(self):
        invalid_xyz = (
            "invalid\n"
            "not a number\n"
        )
        with pytest.raises(ValueError):
            split_multiframe_xyz(invalid_xyz)

    def test_incomplete_xyz_string(self):
        incomplete_xyz = (
            "4\n"
            "Incomplete frame\n"
            "O    0.000000    0.000000    0.000000\n"
        )
        with pytest.raises(ValueError):
            split_multiframe_xyz(incomplete_xyz)
