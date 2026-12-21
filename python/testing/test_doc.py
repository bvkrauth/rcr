"""
TEST_DOC.PY Runs the examples in the RCR and RCRResults docstrings

The examples load the example data from its sfu.ca URL, which is what a
user would do. Here pd.read_stata is redirected to the local copy, so the
test needs no network connection. Numbers in the expected output are
compared with a relative tolerance, so the examples don't have to be
updated for last-digit changes.
"""

import doctest
import os
import re
import types

import numpy as np
import pandas as pd
import pytest

import rcrbounds

DATA_FILE = os.path.join(os.path.dirname(os.path.realpath(__file__)), "rcr_example.dta")
NUMBER = re.compile(r"[-+]?(?:\d+\.\d*|\.\d+|\d+)(?:[eE][-+]?\d+)?")


class NumericOutputChecker(doctest.OutputChecker):
    """Accepts output whose numbers match the expected ones to 1e-6."""

    def check_output(self, want, got, optionflags):
        if super().check_output(want, got, optionflags):
            return True
        want_numbers = NUMBER.findall(want)
        got_numbers = NUMBER.findall(got)
        if NUMBER.sub("#", want).split() != NUMBER.sub("#", got).split():
            return False
        if len(want_numbers) != len(got_numbers):
            return False
        return bool(
            np.allclose(
                np.array(want_numbers, dtype=float),
                np.array(got_numbers, dtype=float),
                rtol=1e-6,
                atol=0.0,
            )
        )


def read_stata_local(path, *args, **kwargs):
    """pd.read_stata, but reads the local copy of the example data."""
    assert path.endswith("rcr_example.dta")
    return pd.read_stata(DATA_FILE, *args, **kwargs)


@pytest.mark.parametrize("obj", [rcrbounds.RCR, rcrbounds.RCRResults])
def test_doc_examples(obj):
    """the docstring examples run and print the documented results"""
    fake_pd = types.SimpleNamespace(read_stata=read_stata_local)
    globs = {"pd": fake_pd, "RCR": rcrbounds.RCR, "np": np}
    finder = doctest.DocTestFinder(recurse=False)
    runner = doctest.DocTestRunner(
        checker=NumericOutputChecker(), optionflags=doctest.NORMALIZE_WHITESPACE
    )
    tests = finder.find(obj, globs=globs)
    assert tests and tests[0].examples, f"no examples in {obj.__name__}"
    for test in tests:
        runner.run(test)
    result = runner.summarize(verbose=False)
    assert result.failed == 0, f"{result.failed} docstring example(s) failed"
