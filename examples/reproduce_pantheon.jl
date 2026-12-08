# Usage: julia --project=compression examples/reproduce_pantheon.jl catalog_dir output.toml
using SHA
include(joinpath(@__DIR__, "..", "compression", "compress.jl"))
length(ARGS) == 2 || error("Expected a Pantheon input directory and an output TOML path")
reference = TOML.parsefile(joinpath(@__DIR__, "..", "src", "sne_rp", "data", "pantheon.toml"))
for kind in ("catalog", "covariance")
    source = reference["provenance"][kind]
    file = joinpath(ARGS[1], basename(source["url"]))
    bytes2hex(open(sha256, file)) == source["sha256"] || error("Checksum mismatch for $file")
end
catalog, header = readdlm(joinpath(ARGS[1], "lcparam_full_long_zhel.txt"); header=true)
column(name) = Float64.(catalog[:, only(findall(==(name), vec(header)))])
z, mb, dmb = column("zcmb"), column("mb"), column("dmb")
raw = vec(readdlm(joinpath(ARGS[1], "sys_full_long.txt"), Float64))
n = length(z)
first(raw) == n || error("Covariance and catalog sizes disagree")
sys = reshape(raw[2:end], n, n)
cov = (sys + sys') / 2 + Diagonal(dmb.^2)
keep = z .> 0.01
knots = [0.05, 0.15, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 1.0, 1.6, 2.27]
product = compress(z[keep], mb[keep], cov[keep,keep], knots)
@assert maximum(abs.(product["mean"] - reference["mean"])) < 1e-9
@assert all(isapprox.(product["covariance"], reference["covariance"]; rtol=1e-8))
product["dataset"] = reference["dataset"]
product["provenance"] = reference["provenance"]
open(io -> TOML.print(io, product; sorted=true), ARGS[2], "w")
println("Reproduced the Pantheon means and covariance using ", count(keep), " observations.")
