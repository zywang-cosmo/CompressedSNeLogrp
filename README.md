# Type Ia supernova distance compression

This package provides a Julia distance compressor and a Python likelihood for Cobaya. It includes the four compilations in the compression paper: Pantheon, Pantheon+ (original), DES-Dovekie, and Union3. Each product summarizes the distance measurements as 11 values of the natural logarithm of the rescaled comoving distance, together with their full covariance matrix. All four products use the non-flux-averaged measurements and a free absolute magnitude offset, with no low-redshift soft clamp. The paper validates this compression against full distance-modulus fits for flat ΛCDM, flat CPL, and a five-knot reconstruction of dark energy density.

## Which Pantheon+ version should I use?

**To reproduce the Pantheon+ results in the compression paper, use Pantheon+ (original).** The label “Pantheon+” in that paper refers to the original distance data. The companion dark-energy analysis with CMB-SPA and DESI DR2 uses revised low-redshift distance moduli.

| Analysis to reproduce | Pantheon+ product | Distance data and covariance | Release scope |
|---|---|---|---|
| Supernova compression paper | Pantheon+ (original), identifier `pantheonplus_original` | Original Pantheon+ distance data and original statistical + systematic covariance, with the analysis cut z > 0.01 | Included |
| Companion dark-energy paper | Pantheon+ (recalibrated), reserved identifier `pantheonplus_recalibrated` | Distance moduli with the revised low-redshift bias corrections of Hoyt et al., Appendix F, together with the original Pantheon+ covariance | Not bundled |

Both analyses use the same 11 Pantheon+ knot redshifts. The calibration version matters because changing the input distances changes the inferred knot means. Select one version for a given analysis and use its mean vector with its matching compressed covariance. Combining the two likelihoods would count the same supernova observations twice.

Upstream data: [original Pantheon+ release](https://github.com/PantheonPlusSH0ES/DataRelease) and [revised low-redshift distance moduli](https://github.com/tjhoyt/panplus_CorrectedLowZ).

## Use the likelihood in Cobaya

From the repository root, install with Python 3.11 or later. The example uses the CAMB wheel in the active environment.

```sh
python -m venv .venv
source .venv/bin/activate
python -m pip install '.[example]'
cobaya-run examples/pantheonplus.yaml -o chains/pantheonplus
```

The example evaluates one fixed cosmology. In an existing CMB or BAO configuration, add the following entry under its likelihood block. Install with `python -m pip install .` if your theory provider is already configured. Use only one SN compilation per run unless you explicitly model the overlap and cross-covariance.

```yaml
likelihood:
  sne_rp.CompressedSN:
    dataset: pantheonplus_original
```

| Dataset identifier | Input to compression | Sample selection |
|---|---|---|
| `pantheon` | Pantheon corrected magnitudes and statistical + systematic covariance | CMB-frame redshift > 0.01 |
| `pantheonplus_original` | Original Pantheon+ corrected magnitudes and STAT+SYS covariance | Hubble-diagram redshift > 0.01 |
| `des_dovekie` | DES-Dovekie Hubble diagram and STAT+SYS precision matrix converted to covariance | No extra uncertainty cut |
| `union3` | Union3 binned distances and covariance | Published bins |

For survey provenance see [Pantheon](https://github.com/dscolnic/Pantheon), [Pantheon+](https://github.com/PantheonPlusSH0ES/DataRelease), [DES-Dovekie](https://github.com/des-science/DES-SN5YR), and [Union3](https://github.com/rubind/union3_release).

### Likelihood convention

Each TOML product contains the free knot redshifts (`z`), dimensionless natural-log distances (`mean`), and their full covariance in squared natural-log units (`covariance`, one array per row). The files store full-precision values in native units. The scale factors printed in the paper tables are already removed. DES-Dovekie ends at z = 1.15 and the other products end at z = 2.27.

For each knot, set u = z/(1+z) and W = 0.223 + 0.186u + 0.245u². The predicted mean is ln[H₀ (1+z) Dₐ(z)/(c z)] + W ln(1+z), using angular diameter distance in Mpc and H₀ in km/s/Mpc. Cobaya returns −χ²/2 with the parameter-independent normalization omitted. The nuisance magnitude offset has already been marginalized. At fixed dimensionless expansion history the distance scale cancels.

## Regenerate the Pantheon product

Install Julia (tested with 1.12.4) and initialize the compressor environment. Download the two catalog files from the pinned Pantheon release, then run the example. It reconstructs the total covariance from the systematic matrix and the diagonal magnitude errors, applies the redshift cut and checks all recovered means and covariance entries against the bundled product.

```sh
julia --project=compression -e 'using Pkg; Pkg.instantiate()'
mkdir -p inputs/pantheon
base=https://raw.githubusercontent.com/dscolnic/Pantheon/7eb29dc87ba223b4ec8457cd3cccba1216c36fb7
curl -fL "$base/lcparam_full_long_zhel.txt" -o inputs/pantheon/lcparam_full_long_zhel.txt
curl -fL "$base/sys_full_long.txt" -o inputs/pantheon/sys_full_long.txt
julia --project=compression examples/reproduce_pantheon.jl inputs/pantheon pantheon-fit.toml
```

## Compress a new catalog

Prepare three whitespace-delimited numeric files without headers. Supply (1) a two-column table of redshift and standardized distance modulus or corrected magnitude, (2) the full positive-definite magnitude covariance in the same row order, and (3) a vector of positive, increasing free knot redshifts spanning the observations. The compressor adds the fixed ln rₚ(0) = 0 anchor internally and marginalizes a free intercept. Apply survey-specific corrections and sample cuts before calling it. Choose enough well-constrained knots to resolve the distance curves of interest for your catalog.

```sh
julia --project=compression compression/compress.jl sn.tsv covariance.tsv knots.tsv custom.toml
```

To use the resulting file, replace the dataset option with an absolute path.

```yaml
likelihood:
  sne_rp.CompressedSN:
    product_file: /absolute/path/to/custom.toml
```

## Validation and citation

Run `python -m pip install '.[test]'` and `python -m pytest`. The tests compare all four products against χ² values from the original Julia flat-ΛCDM likelihood at three matter densities and check invariance under rescaling H₀. A one-dimensional integration of the Pantheon likelihood with a uniform prior on Ωₘ from 0.05 to 0.65 reproduces the paper's SN-only constraint, Ωₘ = 0.301 ± 0.022.

Please cite Zhenyuan Wang and Yun Wang, *Lossless Compression of Cosmological Information from Type Ia Supernova Distance Measurements*, together with the survey paper for the product you use. [Compression paper](https://arxiv.org/abs/2605.19188)
