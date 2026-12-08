import csv
from pathlib import Path

import numpy as np
import pytest
from scipy.integrate import quad

from sne_rp import CompressedSN


class FlatLCDM:
    """Matter + Lambda background used in the paper's SN-only validation."""

    def __init__(self, omega_m, h0):
        self.omega_m = omega_m
        self.h0 = h0

    def get_angular_diameter_distance(self, z):
        def integrand(x):
            return (self.omega_m * (1 + x)**3 + 1 - self.omega_m)**-0.5

        radial = np.array([quad(integrand, 0, redshift)[0] for redshift in z])
        return 299792.458 * radial / (self.h0 * (1 + z))

    def get_Hubble(self, z, units):
        assert z == 0 and units == "km/s/Mpc"
        return self.h0


with Path(__file__).with_name("julia_reference.tsv").open() as stream:
    REFERENCES = list(csv.DictReader(stream, delimiter="\t"))


@pytest.mark.parametrize("row", REFERENCES)
def test_julia_chi2_and_distance_scale(row):
    like = CompressedSN({"dataset": row["dataset"]})
    for h0 in (60, 75):
        like.initialize_with_provider(FlatLCDM(float(row["omega_m"]), h0))
        assert -2 * like.logp() == pytest.approx(float(row["chi2"]), abs=2e-6)


def test_pantheon_matter_density():
    like = CompressedSN({"dataset": "pantheon"})
    omega = np.linspace(0.05, 0.65, 601)
    logp = []
    for om in omega:
        like.initialize_with_provider(FlatLCDM(om, 70))
        logp.append(like.logp())
    weights = np.exp(np.asarray(logp) - np.max(logp))
    mean = np.average(omega, weights=weights)
    sigma = np.sqrt(np.average((omega - mean)**2, weights=weights))
    assert mean == pytest.approx(0.301, abs=0.001)
    assert sigma == pytest.approx(0.022, abs=0.001)


def test_custom_product(tmp_path):
    file = tmp_path / "custom.toml"
    file.write_text("z = [0.1]\nmean = [0.0]\ncovariance = [[0.001]]\n")
    like = CompressedSN({"product_file": str(file)})
    like.initialize_with_provider(FlatLCDM(0.3, 70))
    assert np.isfinite(like.logp())
