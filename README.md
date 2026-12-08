# CompressedSNeLogrp

Use Type Ia supernova distances in Cobaya, or compress a new Hubble diagram with Julia. Each bundled likelihood contains 11 measurements of the natural logarithm of the rescaled comoving distance, **ln rₚ**, and their full covariance. For the four non-flux-averaged compilations below, the compression paper compares these products with full distance-modulus fits in flat ΛCDM, flat CPL and a five-knot dark-energy density reconstruction. For a new sample or model family, check convergence against a full distance fit. [Wang & Wang, compression paper](https://arxiv.org/abs/2605.19188)

## Example 1 — Evaluate the original Pantheon+ likelihood

Use Python 3.11 or later. From a terminal:

```sh
git clone https://github.com/zywang-cosmo/CompressedSNeLogrp.git
cd CompressedSNeLogrp
python -m venv .venv
source .venv/bin/activate
python -m pip install '.[example]'
cobaya-run examples/pantheonplus.yaml -o chains/pantheonplus
```

The example uses CAMB in the active Python environment and evaluates one fixed cosmology. A successful run prints `chi2_sne_rp.CompressedSN = 22.8582` (approximately). Cobaya’s “No sampled parameters requested!” warning is expected for this fixed-point evaluation. Users with an existing Cobaya theory backend can install with `python -m pip install .`. Julia is needed only for regenerating compressed measurements.

## Choose your supernova compilation

**For the Pantheon+ analysis in the compression paper, select `pantheonplus_original`.** The companion dark-energy paper uses distances with revised low-redshift bias corrections and the original Pantheon+ covariance. That recalibrated product is outside this release. Both versions use the same knot redshifts and overlap in observations. Use the product matching the analysis you want to reproduce. [Original release](https://github.com/PantheonPlusSH0ES/DataRelease) · [Revised low-redshift distances](https://github.com/tjhoyt/panplus_CorrectedLowZ)

| Cobaya dataset | Measurements entering the fit | Covariance used | Reference |
|---|---|---|---|
| `pantheon` | 1,048 rows, zcmb > 0.01, corrected mb | Systematic covariance plus diagonal dmb² | [Scolnic et al.](https://arxiv.org/abs/1710.00845) |
| `pantheonplus_original` | 1,590 of 1,701 rows, zHD > 0.01, m_b_corr | Original STAT+SYS | [Brout et al.](https://arxiv.org/abs/2202.04077) |
| `des_dovekie` | All 1,820 rows, zHD and MU | Inverse of the supplied STAT+SYS precision matrix | [Popovic et al.](https://arxiv.org/abs/2511.07517) |
| `union3` | All 22 Union3 bins, zcmb and mb | Published binned magnitude covariance | [Rubin et al.](https://arxiv.org/abs/2311.12098) |

The four full-precision [product files](src/sne_rp/data/) carry the source URLs pinned to specific revisions, SHA-256 checksums, column names, selection, row counts and paper table labels. For Union3, the pinned files are the Cobaya distribution of the binned catalog. Sample combinations require a model of their overlap and cross-covariance.

## Example 2 — Add supernovae to an existing analysis

Merge this entry into the existing `likelihood` block of a CMB or BAO configuration. Keep that analysis's cosmological parameters and sampler. Here the selected compilation is DES-Dovekie.

```yaml
likelihood:
  sne_rp.CompressedSN:
    dataset: des_dovekie
```

The theory backend must supply angular diameter distances in Mpc and H(0) in km/s/Mpc. The magnitude zero point is marginalized. The likelihood contributes −χ²/2 up to a constant independent of cosmology. At fixed dimensionless expansion history H₀ cancels.

## Example 3 — Reproduce a published product

Initialize the compression environment with Julia 1.12 or later in the 1.x series (tested with 1.12.4). Run the following from the cloned repository with the Python environment above active.

```sh
julia --project=compression -e 'using Pkg; Pkg.instantiate()'
python scripts/reproduce.py pantheonplus_original --output rebuilt/pantheonplus.toml
```

The script downloads and verifies the catalog and covariance, selects the observations, runs the Julia compressor and compares every knot mean and covariance entry with the shipped product. The rebuilt file retains the dataset identifier and verified input provenance, including source revisions, SHA-256 checksums and selection cuts. Expect **1,590 selected rows**. To reproduce all four:

```sh
for sample in pantheon pantheonplus_original des_dovekie union3; do
  python scripts/reproduce.py "$sample" --output "rebuilt/$sample.toml"
done
```

Downloads are cached in `inputs/<dataset>/`. For offline use, populate that directory with the two files named in the product's provenance fields, or pass `--inputs /path/to/cache`. Both modes verify file checksums before fitting.

## Example 4 — Compress your own Hubble diagram

Try the complete workflow from the repository root with the Python environment from Example 1 active:

```sh
julia --project=compression -e 'using Pkg; Pkg.instantiate()'
mkdir -p rebuilt
julia --project=compression compression/compress.jl examples/toy/sn.tsv examples/toy/covariance.tsv examples/toy/knots.tsv rebuilt/toy.toml
cobaya-run examples/toy/evaluate.yaml -o chains/toy
```

This synthetic example has 12 redshifts, three free knots, and correlated distance errors. The YAML reads `rebuilt/toy.toml` relative to the working directory. The example cosmology gives χ² ≈ **14.9312** for these synthetic inputs.

For your own catalog, prepare three numeric text files with whitespace separators and no headers.

| File | Contents |
|---|---|
| `sn.tsv` | One observation per row: redshift and standardized distance modulus (or corrected apparent magnitude with a common unknown offset). Apply survey-specific corrections and cuts first. |
| `covariance.tsv` | The positive-definite statistical + systematic covariance of those measurements, in mag², in exactly the same row order. Supply the full square matrix. |
| `knots.tsv` | Positive, increasing free knot redshifts, one per line. Set the final knot at or above the largest observation redshift. |

```sh
julia --project=compression compression/compress.jl sn.tsv covariance.tsv knots.tsv custom.toml
```

Use the resulting file in an existing Cobaya configuration:

```yaml
likelihood:
  sne_rp.CompressedSN:
    product_file: /absolute/path/to/custom.toml
```

## Distance definition and file format

Let u = z/(1+z) and W = 0.223 + 0.186u + 0.245u². For a model with angular diameter distance Dₐ, the predicted knot value is

```text
ln rₚ(z) = ln[H₀ (1+z) Dₐ(z) / (c z)] + W ln(1+z).
```

The compressor fits a **natural cubic spline in redshift** through ln rₚ(0) = 0 and the free knots. Its second derivative vanishes at both endpoints. Endpoint slopes are determined by the fit. All four products have a free first positive knot with no extra prior; DES-Dovekie ends at z = 1.15 and the others at z = 2.27. A free magnitude intercept is fitted jointly and marginalized in the knot covariance.

For an observed magnitude vector $\boldsymbol{\mu}$ with covariance $C$, let $d_i=\mu_i-5\log_{10}z_i-5[1-W(z_i)]\log_{10}(1+z_i)$. The design matrix $A$ has one column $(5/\ln 10)B_k(z_i)$ per free knot, where $B_k$ is its spline basis function, and a final column of ones for the magnitude intercept $\mathcal M$. For the $K$ free knot values $y_k=\ln r_p(z_k^{\rm knot})$, the generalized least-squares estimate and its marginalized covariance are

```math
\begin{aligned}
\hat{\mathbf y} &= \left[(A^\top C^{-1}A)^{-1}A^\top C^{-1}\mathbf d\right]_{1:K},\\
\Sigma_{\mathbf y} &= \left[(A^\top C^{-1}A)^{-1}\right]_{1:K,\,1:K}.
\end{aligned}
```

In format version 1, `z` lists the free redshifts, `mean` contains dimensionless natural-log distances and `covariance` contains the full unscaled covariance, one row per array. Publication tables display rescaled numbers. For example, divide entries headed 10⁴Σ by 10⁴ before using them as covariance. Julia emits the [format declaration](src/sne_rp/format.toml) and the Python reader checks it before evaluating a likelihood. For a custom catalog, preserve the output of the compressor as a unit.

## Tests, citation and reuse

```sh
python -m pip install '.[test]'
julia --project=compression -e 'using Pkg; Pkg.instantiate()'
python -m pytest -q
```

Tests check all four products against the original Julia flat-ΛCDM χ² at three matter densities, verify H₀-scale invariance, and recover the Pantheon Ωₘ constraint of 0.301 ± 0.022. Integration tests exercise CAMB through Cobaya and a Julia-to-Python round trip with a shifted magnitude zero point. The round-trip test requires Julia. The release workflow also rebuilds the four products from their pinned catalogs.

Please cite the [compression paper](https://arxiv.org/abs/2605.19188) and the survey reference above. For software citation use [CITATION.cff](CITATION.cff). Code is available under the [MIT License](LICENSE). The four derived products are available under [CC BY 4.0](DATA-LICENSE.md). Upstream catalogs retain their own terms.
