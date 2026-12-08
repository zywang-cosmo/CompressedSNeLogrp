using DataInterpolations: CubicSpline
using DelimitedFiles, LinearAlgebra, TOML

const PRODUCT_FORMAT = TOML.parsefile(joinpath(@__DIR__, "..", "src", "sne_rp", "format.toml"))

"""Fit free ln(r_p) knots and a free magnitude intercept by generalized least squares."""
function compress(z, mu, cov, knots)
    n = length(z)
    n == length(mu) && size(cov) == (n, n) || error("Input dimensions disagree")
    all(isfinite, z) && all(isfinite, mu) && all(isfinite, cov) || error("Nonfinite input")
    !isempty(knots) && all(isfinite, knots) && all(diff([0; knots]) .> 0) ||
        error("Free knots must be positive and strictly increasing")
    all(x -> 0 < x <= last(knots), z) || error("Data outside spline domain")
    isapprox(cov, cov'; rtol=1e-10) || error("Asymmetric covariance")
    design = ones(n, length(knots) + 1)
    grid = [0.0; knots]
    # With only the anchor and one free knot, the natural spline is linear.
    if length(knots) == 1
        design[:, 1] = (5 / log(10)) .* (z ./ only(knots))
    else
        for k in eachindex(knots)
            basis = zeros(length(grid))
            basis[k+1] = 1.0
            design[:, k] = (5 / log(10)) .* CubicSpline(basis, grid).(z)
        end
    end
    u = z ./ (1 .+ z)
    a, b, c = PRODUCT_FORMAT["rescaling_coefficients"]
    w = @. a + b*u + c*u^2
    offset = @. 5*log10(z) + 5*(1-w)*log10(1+z)
    # The intercept absorbs the unknown absolute magnitude. Keeping the knot
    # block of the joint covariance marginalizes that intercept.
    L = cholesky(Symmetric(cov)).L
    whitened = L \ design
    fit = qr(whitened)
    rank(fit.R) == size(design, 2) || error("Input does not constrain all knots")
    coeff = fit \ (L \ (mu - offset))
    rinv = inv(UpperTriangular(fit.R))
    joint_cov = rinv * rinv'
    return Dict("format"=>PRODUCT_FORMAT, "z"=>knots, "mean"=>coeff[1:end-1],
                "covariance"=>[joint_cov[k, 1:end-1] for k in eachindex(knots)])
end

if abspath(PROGRAM_FILE) == @__FILE__
    length(ARGS) == 4 || error("Usage: compress.jl sn.tsv covariance.tsv knots.tsv output.toml")
    obs = readdlm(ARGS[1], Float64)
    size(obs, 2) == 2 || error("Expected columns z and mu")
    product = compress(obs[:,1], obs[:,2], readdlm(ARGS[2], Float64),
                       vec(readdlm(ARGS[3], Float64)))
    open(io -> TOML.print(io, product; sorted=true), ARGS[4], "w")
end
