import shutil
import subprocess
import tomllib
from pathlib import Path

from cobaya.model import get_model
from cobaya.yaml import yaml_load_file
import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]


def test_installed_camb_likelihood():
    config = yaml_load_file(str(ROOT / "examples/pantheonplus.yaml"))
    config.pop("sampler")
    with get_model(config) as model:
        chi2 = -2 * model.logposterior({}).loglikes[0]
    assert chi2 == pytest.approx(22.8582, abs=0.002)


@pytest.mark.skipif(shutil.which("julia") is None, reason="Julia required for compression")
def test_compression_offset_and_custom_likelihood(tmp_path):
    knots = np.array([0.05, 0.3, 0.8])
    z = np.linspace(0.01, 0.8, 24)
    mu = 43 + 5*np.log10(z) + 2*np.log1p(z)
    np.savetxt(tmp_path / "knots", knots)
    np.savetxt(tmp_path / "cov", 0.01*np.eye(z.size) + 0.001)
    fits = []
    for offset in (0.0, 4.0):
        np.savetxt(tmp_path / "sn", np.column_stack((z, mu + offset)))
        subprocess.run(["julia", f"--project={ROOT / 'compression'}",
                        ROOT / "compression/compress.jl", tmp_path / "sn", tmp_path / "cov",
                        tmp_path / "knots", tmp_path / "fit.toml"], check=True)
        with (tmp_path / "fit.toml").open("rb") as stream:
            fits.append(tomllib.load(stream))
    for field in ("mean", "covariance"):
        np.testing.assert_allclose(fits[0][field], fits[1][field], atol=1e-12)
    config = yaml_load_file(str(ROOT / "examples/pantheonplus.yaml"))
    config.pop("sampler")
    config["likelihood"]["sne_rp.CompressedSN"] = {"product_file": str(tmp_path / "fit.toml")}
    with get_model(config) as model:
        assert np.isfinite(model.logposterior({}).loglikes[0])


@pytest.mark.skipif(shutil.which("julia") is None, reason="Julia required for compression")
def test_one_free_knot(tmp_path):
    z = np.array([0.02, 0.08, 0.22, 0.49, 0.8])
    knot = z[-1]
    expected_mean = 0.037
    covariance = 0.01 * np.eye(z.size) + 0.002
    slope = 5 / np.log(10) * z / knot
    u = z / (1 + z)
    w = 0.223 + 0.186 * u + 0.245 * u**2
    offset = 5 * np.log10(z) + 5 * (1 - w) * np.log10(1 + z)
    mu = offset + 43.2 + slope * expected_mean
    design = np.column_stack([slope, np.ones_like(z)])
    joint_cov = np.linalg.inv(design.T @ np.linalg.solve(covariance, design))

    np.savetxt(tmp_path / "sn", np.column_stack([z, mu]))
    np.savetxt(tmp_path / "cov", covariance)
    np.savetxt(tmp_path / "knots", [knot])
    subprocess.run(["julia", f"--project={ROOT / 'compression'}",
                    ROOT / "compression/compress.jl", tmp_path / "sn", tmp_path / "cov",
                    tmp_path / "knots", tmp_path / "fit.toml"], check=True)
    with (tmp_path / "fit.toml").open("rb") as stream:
        fit = tomllib.load(stream)
    np.testing.assert_allclose(fit["mean"], [expected_mean], rtol=1e-10)
    np.testing.assert_allclose(fit["covariance"], joint_cov[:1, :1], rtol=1e-10)
