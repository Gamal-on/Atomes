import pytest

from main import load_multiwfn_state


@pytest.fixture(scope="session")
def atom_dict():
    return load_multiwfn_state().atom_dict
