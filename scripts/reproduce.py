"""Rebuild a published product from checksum-verified survey files."""
import argparse
import hashlib
from pathlib import Path
import shutil
import subprocess
import tempfile
import tomllib
from urllib.request import urlopen

import numpy as np
import tomli_w
from scipy.linalg import cho_factor, cho_solve

ROOT = Path(__file__).resolve().parents[1]
PRODUCTS = ROOT / "src/sne_rp/data"


def input_file(record, directory):
    path = directory / record["url"].rsplit("/", 1)[1]

    def verify(file):
        with file.open("rb") as stream:
            digest = hashlib.file_digest(stream, "sha256").hexdigest()
        if digest != record["sha256"]:
            raise ValueError(f"SHA-256 mismatch for {path.name}")

    if path.exists():
        verify(path)
    else:
        with tempfile.TemporaryDirectory(dir=directory) as tmp:
            download = Path(tmp) / path.name
            with urlopen(record["url"], timeout=120) as source, download.open("wb") as out:
                shutil.copyfileobj(source, out)
            verify(download)
            download.replace(path)
    return path


def read_catalog(dataset, provenance, directory):
    table = input_file(provenance["catalog"], directory)
    matrix = input_file(provenance["covariance"], directory)
    zcol = provenance["redshift_column"]
    mcol = provenance["magnitude_column"]
    if dataset == "des_dovekie":
        lines = table.read_text().splitlines()
        header = next(line.split()[1:] for line in lines if line.startswith("VARNAMES:"))
        rows = [line.split()[1:] for line in lines if line.startswith("SN:")]
        z, mag = np.array([(row[header.index(zcol)], row[header.index(mcol)])
                           for row in rows], dtype=float).T
        with np.load(matrix) as data:
            n = int(data["nsn"].item())
            upper = np.zeros((n, n))
            upper[np.triu_indices(n)] = data["cov"]
        cov = cho_solve(cho_factor(upper, lower=False), np.eye(n))
    else:
        columns = [zcol, mcol]
        if dataset == "pantheon":
            columns.append("dmb")
        obs = np.genfromtxt(table, names=True, usecols=columns)
        z, mag = obs[zcol], obs[mcol]
        raw = np.loadtxt(matrix)
        if raw[0] != len(z):
            raise ValueError("Catalog and covariance dimensions disagree")
        cov = raw[1:].reshape(len(z), len(z))
        if dataset == "pantheon":
            cov += np.diag(obs["dmb"]**2)
    if len(z) != provenance["input_rows"] or cov.shape != (len(z), len(z)):
        raise ValueError("Unexpected input size")
    keep = z > 0.01 if dataset in ("pantheon", "pantheonplus_original") else np.ones(len(z), bool)
    if keep.sum() != provenance["selected_rows"]:
        raise ValueError("Unexpected selected sample size")
    cov = cov[np.ix_(keep, keep)]
    return z[keep], mag[keep], (cov + cov.T) / 2


def reproduce(dataset, inputs, output):
    if output.resolve().is_relative_to(PRODUCTS):
        raise ValueError("Choose an output outside the bundled reference products")
    with (PRODUCTS / f"{dataset}.toml").open("rb") as stream:
        reference = tomllib.load(stream)
    directory = inputs / dataset
    directory.mkdir(parents=True, exist_ok=True)
    z, mag, cov = read_catalog(dataset, reference["provenance"], directory)
    output.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=output.parent) as tmp:
        work = Path(tmp)
        np.savetxt(work / "sn.tsv", np.column_stack((z, mag)))
        np.savetxt(work / "covariance.tsv", cov)
        np.savetxt(work / "knots.tsv", reference["z"])
        subprocess.run(["julia", f"--project={ROOT / 'compression'}",
                        ROOT / "compression/compress.jl", work / "sn.tsv",
                        work / "covariance.tsv", work / "knots.tsv", work / "fit.toml"],
                       check=True)
        with (work / "fit.toml").open("rb") as stream:
            fit = tomllib.load(stream)
        for key in ("format", "z"):
            if fit[key] != reference[key]:
                raise ValueError(f"Unexpected {key}")
        for key in ("mean", "covariance"):
            np.testing.assert_allclose(fit[key], reference[key], rtol=1e-8, atol=1e-10)
        fit["dataset"] = reference["dataset"]
        fit["provenance"] = reference["provenance"]
        verified = work / "verified.toml"
        with verified.open("wb") as stream:
            tomli_w.dump(fit, stream)
        verified.replace(output)
    print(f"{dataset}: verified {len(z)} rows and all knot means and covariances.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("dataset", choices=sorted(p.stem for p in PRODUCTS.glob("*.toml")))
    parser.add_argument("--inputs", type=Path, default=Path("inputs"))
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    reproduce(args.dataset, args.inputs, args.output)
