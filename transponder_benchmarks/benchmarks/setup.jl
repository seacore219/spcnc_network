# setup.jl — resolve the benchmark environment.
#
# PhasorNetworks (spcnc branch) is not a registered dependency of this repo:
#   - locally it is developed from the sibling checkout ../PhasorNetworks-jl
#     (override with PHASORNETWORKS_PATH),
#   - in CI (or when no sibling exists) it is added from PHASORNETWORKS_URL at
#     PHASORNETWORKS_REF (default: the public GitHub repo, branch spcnc).
#
# The Manifest is not committed: it records a local path in one case and a git
# revision in the other. Every run writes the resolved revision into its
# results (see `provenance()` in common.jl).
#
#     julia --project=benchmarks benchmarks/setup.jl

using Pkg

const SIBLING = normpath(joinpath(@__DIR__, "..", "..", "PhasorNetworks-jl"))
const URL = get(ENV, "PHASORNETWORKS_URL", "https://gitlab.com/spcnc/PhasorNetworks-jl.git")
const REF = get(ENV, "PHASORNETWORKS_REF", "spcnc")

path = get(ENV, "PHASORNETWORKS_PATH", "")
if isempty(path) && !haskey(ENV, "CI") && isdir(SIBLING)
    path = SIBLING
end

if !isempty(path)
    @info "Developing PhasorNetworks from $path"
    Pkg.develop(path = path)
else
    @info "Adding PhasorNetworks from $URL#$REF"
    Pkg.add(url = URL, rev = REF)
end
Pkg.instantiate()
Pkg.precompile()
