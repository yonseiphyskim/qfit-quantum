"""Keep external solver submissions opt-in, even on authenticated machines."""
import pytest


def pytest_addoption(parser):
    parser.addoption("--run-dwave", action="store_true", default=False,
                     help="Allow marked tests to submit D-Wave jobs (uses quota)")


def pytest_collection_modifyitems(config, items):
    if config.getoption("--run-dwave"):
        return
    skip = pytest.mark.skip(reason="D-Wave submission requires --run-dwave and solver quota")
    for item in items:
        if item.get_closest_marker("dwave"):
            item.add_marker(skip)


@pytest.fixture(autouse=True)
def prevent_unmarked_dwave_submissions(request, monkeypatch):
    """Fail before accessing credentials if a new test forgets its marker."""
    if request.config.getoption("--run-dwave"):
        return

    def blocked_sampler(*args, **kwargs):
        pytest.fail("Unexpected D-Wave access: mark the test 'dwave' and use --run-dwave")

    monkeypatch.setattr("qfit.solvers.LeapHybridSampler", blocked_sampler)
