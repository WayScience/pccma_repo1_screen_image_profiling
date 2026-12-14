"""Shared fixtures: each screen's cell line, folder and configuration file."""
import pathlib

import pytest

REPO = pathlib.Path(__file__).resolve().parent.parent
# cell line -> the token used in file names (the notebooks and configuration files)
CELL_LINES = {"CHP-134": "CHP134", "SK-N-AS": "SKNAS"}


@pytest.fixture(params=sorted(CELL_LINES))
def cell_line(request):
    """A test that uses this (or `config_path`) runs once per screen."""
    return request.param


@pytest.fixture
def config_path(cell_line):
    return REPO / f"{cell_line}_repo1_screen/3.process_features/screen_config_{CELL_LINES[cell_line]}.yaml"
