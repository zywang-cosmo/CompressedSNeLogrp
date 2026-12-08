"""Gaussian likelihood for natural-log rescaled transverse comoving distances."""
from pathlib import Path
import tomllib

import numpy as np
from cobaya.likelihood import Likelihood
from scipy.linalg import solve_triangular

C_KM_S = 299792.458
DATA = Path(__file__).parent / "data"


with Path(__file__).with_name("format.toml").open("rb") as stream:
    PRODUCT_FORMAT = tomllib.load(stream)


class CompressedSN(Likelihood):
    """Select a bundled dataset or provide a TOML product via product_file."""

    dataset: str | None = None
    product_file: str | None = None

    def initialize(self):
        if bool(self.dataset) == bool(self.product_file):
            raise ValueError("Specify exactly one of dataset and product_file.")
        if self.product_file:
            path = Path(self.product_file).expanduser()
        else:
            products = {p.stem: p for p in DATA.glob("*.toml")}
            if self.dataset not in products:
                raise ValueError(f"Choose a dataset from {sorted(products)}.")
            path = products[self.dataset]
        with path.open("rb") as stream:
            data = tomllib.load(stream)
        if data.get("format") != PRODUCT_FORMAT:
            raise ValueError("Unsupported distance product format. See the README and format.toml.")
        self.z = np.asarray(data["z"], dtype=float)
        self.mean = np.asarray(data["mean"], dtype=float)
        cov = np.asarray(data["covariance"], dtype=float)
        if (self.z.ndim != 1 or self.z.size == 0 or self.mean.shape != self.z.shape
                or cov.shape != (self.z.size, self.z.size)):
            raise ValueError("Incompatible knot, mean, or covariance dimensions.")
        if (not all(np.isfinite(x).all() for x in (self.z, self.mean, cov))
                or np.any(self.z <= 0) or np.any(np.diff(self.z) <= 0)
                or not np.allclose(cov, cov.T, atol=1e-15, rtol=1e-10)):
            raise ValueError("Check product values, knot ordering, and covariance symmetry.")
        self.chol = np.linalg.cholesky(cov)
        u = self.z / (1 + self.z)
        a, b, c = PRODUCT_FORMAT["rescaling_coefficients"]
        self.log_scale = (a + b*u + c*u**2) * np.log1p(self.z)

    def get_requirements(self):
        return {"angular_diameter_distance": {"z": self.z}, "Hubble": {"z": [0.0]}}

    def logp(self, **params_values):
        da = self.provider.get_angular_diameter_distance(self.z)
        h0 = self.provider.get_Hubble(0.0, units="km/s/Mpc")
        distance = (1 + self.z) * da * h0 / C_KM_S
        if np.any(distance <= 0) or not np.all(np.isfinite(distance)):
            return -np.inf
        theory = np.log(distance / self.z) + self.log_scale
        residual = solve_triangular(self.chol, self.mean - theory, lower=True)
        return -0.5 * (residual @ residual)
