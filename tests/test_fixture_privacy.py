"""The sample outputs must not say who ran them, or where."""

import os
import re

import pytest

FOLDER = os.path.join(os.path.dirname(__file__), "sample_outputs")
FORBIDDEN = {
    "Windows path": r"[A-Za-z]:\\[A-Za-z0-9_.]",
    "Unix path": r"/(?:home|Users|mnt|scratch|work|tmp)/",
    "machine": r"DESKTOP-|LAPTOP-",
    "Gaussian archive": r"^ 1\\1\\(?!HOST\\)|Job cpu time|Entering Link|Gau-[1-9]",
    "header field": r"\* (?:Starting time|Host name|Process ID|Working dir\.):\s+(?!REMOVED)\S",
    "timing": r"TOTAL RUN TIME|Total SCF time",
    "address": r"\b(?:192\.168|10\.\d+\.\d+|172\.\d+\.\d+)\.\d+\b",
}


@pytest.mark.parametrize("name", sorted(os.listdir(FOLDER)))
def test_no_identifying_text(name):
    with open(os.path.join(FOLDER, name), encoding="utf-8") as handle:
        text = handle.read()
    for label, pattern in FORBIDDEN.items():
        assert re.search(pattern, text, re.MULTILINE) is None, label
