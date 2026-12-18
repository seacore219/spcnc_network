# criticality.jl — NEW FILE. Susceptibility and d2 of a network's population activity, used by net10.jl.
#
# Population activity: the run is cut into bins of BIN_NS; ρ(t) = (number of distinct nodes that
# spiked in bin t) / N, i.e. each node binarised per bin, as CriticalityMetrics.jl's
# population_activity does (criticalitymetrics.jl-main/src/binning.jl).
#
# Susceptibility (variance formula), per realization, then averaged over realizations:
#     χ      = N · (⟨ρ²⟩ − ⟨ρ⟩²)                 (fluctuation–response form, e.g. Moretti & Muñoz 2013)
#     χ_norm = N · (⟨ρ²⟩ − ⟨ρ⟩²) / ⟨ρ⟩           (quasicriticality form, Williams-García et al. 2014;
#                                                 Fosque et al. 2021)
#
# d2 ("d2v1"): a line-for-line port of calc_d2v1_loc / calc_kern_loc from the Hengen lab script
# test_d2_crt.py (Charles's upload): z-score the signal, normalised autocorrelation
# acf(k) = Σ x_t x_{t+k} / Σ x_t² (np.correlate 'full', positive lags, divided by lag 0), fit an
# AR(order) kernel φ by Yule–Walker, and
#     d2 = (1 − Σ φ) / √order
# d2 → 0 at criticality (the AR kernel sums to 1, a unit root); white noise gives 1/√order.
# Default order 10, as in that script. A realization with no spikes (flat signal) gives NaN.

using LinearAlgebra: Symmetric

"""ρ(t): fraction of the N nodes that spiked in each bin of width `bin` (ns) over [0, T)."""
function pop_activity(times::AbstractVector, nodes::AbstractVector{<:Integer}, N::Integer, T::Real, bin::Real)
    nb = floor(Int, T / bin)
    hit = falses(N, nb)
    for (t, n) in zip(times, nodes)
        b = floor(Int, t / bin) + 1
        1 <= b <= nb && (hit[n, b] = true)
    end
    vec(sum(hit; dims = 1)) ./ N
end

"""(χ, χ_norm) of one activity series ρ for N nodes; NaN when the series is all zero."""
function susceptibility(rho::AbstractVector, N::Integer)
    m = sum(rho) / length(rho)
    v = sum(abs2, rho) / length(rho) - m^2
    m > 0 ? (N * v, N * v / m) : (NaN, NaN)
end

"""Yule–Walker AR(order) kernel and noise variance, as calc_kern_loc in test_d2_crt.py."""
function ar_kernel(x::AbstractVector, order::Integer)
    n = length(x)
    c0 = sum(abs2, x)
    acf = [sum(x[t] * x[t+k] for t in 1:n-k) / c0 for k in 0:order]     # acf[1] = lag 0 = 1
    R = [acf[abs(i - j) + 1] for i in 1:order, j in 1:order]
    kern = Symmetric(R) \ acf[2:order+1]
    kern, 1 - sum(acf[2:order+1] .* kern)
end

"""d2v1 of a signal (z-scored first, as test_d2_crt.py's main does); NaN for a flat or short signal."""
function d2v1(sig::AbstractVector, order::Integer = 10)
    n = length(sig)
    n >= 2order || return NaN
    m = sum(sig) / n
    s = sqrt(sum(x -> (x - m)^2, sig) / n)          # population std, as scipy.stats.zscore
    s > 0 || return NaN
    kern, _ = ar_kernel((sig .- m) ./ s, order)
    (1 - sum(kern)) / sqrt(order)
end
