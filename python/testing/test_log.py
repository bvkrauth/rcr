"""
TEST_LOG.PY Tests for the contents and handling of the Stata log file
"""
import logging
import os
import re
import warnings
from importlib import metadata

import pytest

import rcrbounds
from rcrbounds import (die, get_logfile, set_logfile, start_logfile,
                       stata_exe, warn, write_to_logfile)


def read_lines(fname):
    """read a text file into a list of lines"""
    with open(fname, encoding="utf-8") as file:
        return file.read().splitlines()


@pytest.fixture(name="logfile")
def fixture_logfile(tmp_path):
    """name of a fresh log file, detached after the test"""
    oldlogfile = get_logfile()
    yield str(tmp_path / "log.txt")
    set_logfile(oldlogfile)


def test_log_header(logfile):
    """first line names the file and reports the real version"""
    start_logfile(logfile)
    lines = read_lines(logfile)
    assert lines[0].startswith(f"Log file {logfile} for rcrbounds ")
    assert rcrbounds.__version__ in lines[0]
    assert "numpy" in lines[0] and "scipy" in lines[0]
    assert "1.0" not in lines[0].split(rcrbounds.__version__)[0]
    assert lines[1].startswith("Run at ")
    assert len(lines) == 2


def test_log_restart(logfile):
    """start_logfile replaces an existing file"""
    start_logfile(logfile)
    write_to_logfile("old message")
    start_logfile(logfile)
    assert "old message" not in read_lines(logfile)


def test_log_format(logfile):
    """one message per line, with the prefixes Stata looks for"""
    start_logfile(logfile)
    write_to_logfile("plain message\n")
    write_to_logfile("another message")
    with pytest.warns(UserWarning):
        warn("something odd")
    with pytest.raises(RuntimeError):
        die("cannot go on\n")
    lines = read_lines(logfile)[2:]
    assert lines == ["plain message",
                     "another message",
                     "WARNING: something odd",
                     "FATAL ERROR: cannot go on"]


def test_log_mode_w(logfile):
    """write_to_logfile(mode='w') empties the file, even while it is open"""
    set_logfile(logfile)
    write_to_logfile("Line 1")
    write_to_logfile("Line 2", mode="w")
    write_to_logfile("Line 3")
    assert read_lines(logfile) == ["Line 2", "Line 3"]


def test_log_detached(logfile):
    """set_logfile(None) closes the file and nothing more is written"""
    start_logfile(logfile)
    set_logfile(None)
    assert get_logfile() is None
    assert not any(isinstance(h, logging.FileHandler)
                   for h in rcrbounds.LOGGER.handlers)
    write_to_logfile("after")
    with pytest.warns(UserWarning):
        warn("after")
    assert "after" not in " ".join(read_lines(logfile))


def test_log_switch(tmp_path, logfile):
    """setting a new log file closes the old one"""
    other = str(tmp_path / "other.txt")
    start_logfile(logfile)
    start_logfile(other)
    write_to_logfile("to other")
    assert "to other" in read_lines(other)
    assert "to other" not in read_lines(logfile)
    assert len([h for h in rcrbounds.LOGGER.handlers
                if isinstance(h, logging.FileHandler)]) == 1


def test_log_quiet_library(capsys):
    """with no log file, nothing goes to stdout/stderr even if the user has
    configured logging at INFO level"""
    assert get_logfile() is None
    root = logging.getLogger()
    old_level = root.level
    handler = logging.StreamHandler()
    root.addHandler(handler)
    root.setLevel(logging.INFO)
    try:
        write_to_logfile("library message")
    finally:
        root.removeHandler(handler)
        root.setLevel(old_level)
    captured = capsys.readouterr()
    assert "library" not in captured.err + captured.out


def test_log_no_lastresort(capsys):
    """warn() with no log file does not print a logging message to stderr"""
    with pytest.warns(UserWarning):
        warn("quiet please")
    assert "quiet please" not in capsys.readouterr().err


def test_log_stata_exe(tmp_path, infile):
    """a full run writes a well-formed log and closes it"""
    outfile = os.path.join(tmp_path, "out.txt")
    logfile = os.path.join(tmp_path, "log.txt")
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        stata_exe(["rcrbounds", infile, outfile, logfile])
    lines = read_lines(logfile)
    assert lines[0].startswith(f"Log file {logfile} for rcrbounds ")
    assert lines[-1] == "RCR successfully concluded."
    assert not any("error" in line.lower() for line in lines)
    assert get_logfile() is None


def test_log_stata_exe_fails(tmp_path):
    """the log file is closed even if the run fails, and the failure is
    logged so that Stata sees it"""
    outfile = os.path.join(tmp_path, "out.txt")
    logfile = os.path.join(tmp_path, "log.txt")
    badfile = os.path.join(tmp_path, "nonexistent.txt")
    with pytest.raises(RuntimeError):
        stata_exe(["rcrbounds", badfile, outfile, logfile])
    assert get_logfile() is None
    assert read_lines(logfile)[-1].startswith("FATAL ERROR: infile")


def test_log_stata_exe_unexpected(tmp_path, monkeypatch, infile):
    """an unexpected exception is logged as a fatal error and re-raised"""
    def boom(*args):
        raise ValueError("boom")
    monkeypatch.setattr(rcrbounds, "estimate_model", boom)
    outfile = os.path.join(tmp_path, "out.txt")
    logfile = os.path.join(tmp_path, "log.txt")
    with pytest.raises(ValueError, match="boom"):
        stata_exe(["rcrbounds", infile, outfile, logfile])
    assert get_logfile() is None
    assert read_lines(logfile)[-1] == "FATAL ERROR: Unexpected ValueError: boom"


def test_version():
    """__version__ matches the package metadata"""
    assert re.fullmatch(r"\d+\.\d+\.\d+.*", rcrbounds.__version__)
    pyproject = os.path.join(os.path.dirname(rcrbounds.__file__),
                             "pyproject.toml")
    if os.path.exists(pyproject):
        with open(pyproject, encoding="utf-8") as file:
            text = file.read()
        assert 'version = {attr = "rcrbounds.__version__"}' in text
    try:
        installed = metadata.version("rcrbounds")
    except metadata.PackageNotFoundError:
        pytest.skip("rcrbounds is not installed")
    if os.path.dirname(rcrbounds.__file__) != os.path.dirname(
            os.path.abspath(__file__)).rsplit(os.sep, 1)[0]:
        pytest.skip("testing a different copy of rcrbounds")
    assert installed == rcrbounds.__version__


def test_log_not_left_open(logfile):
    """the log file is closed between messages (so Windows can delete it)"""
    start_logfile(logfile)
    write_to_logfile("a message")
    handler = [h for h in rcrbounds.LOGGER.handlers
               if isinstance(h, logging.FileHandler)][0]
    assert handler.stream is None
    os.remove(logfile)
    write_to_logfile("after removal")
    assert read_lines(logfile) == ["after removal"]
