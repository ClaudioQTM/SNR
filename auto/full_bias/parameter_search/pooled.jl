"""Paired trajectory bootstrap for the equal-split, finite-bin estimators in SM (S86)–(S94)."""
module Pooled

using Random: Xoshiro, rand!
using Distributions: Multinomial
using Statistics: std
using SHA: sha256

# One key retains both settings and every term needed for the nonlinear estimator.
# Grouping identical tuples preserves the empirical distribution, including covariance.
const Counts = NTuple{6,Int}
const Hist = Dict{Counts,Int}
const HEADER = "single0,pair0,triple0,single_dead,pair_dead,triple_dead,multiplicity"

counts(r) = (sum(r.singles), r.pair_weight, r.triple_weight)
observe(pair) = (counts(pair.zero_dead_time)..., counts(pair.configured_dead_time)...)
combine!(dest::Hist, src::Hist) = merge!(+, dest, src)

# Decisions such as a time-budget exclusion depend on earlier summaries.
# Check them before using the index, including on metadata-only restarts.
function indexrow(fields)
    body = join(fields, ',')
    string(body, ',', bytes2hex(sha256(body)))
end

function readindexrow(line)
    parts = rsplit(line, ','; limit=2)
    length(parts) == 2 && bytes2hex(sha256(parts[1])) == parts[2] ||
        error("Checkpoint index checksum mismatch")
    split(parts[1], ',')
end

function checkentry(key, frequency)
    frequency > 0 && all(>=(0), key) && all(i -> key[i] >= key[i+3], 1:3) ||
        error("Invalid paired counts or frequency")
    for j in (0, 3)
        s, p, t = key[j+1], key[j+2], key[j+3]
        p <= s^2 ÷ 3 && 3t <= s*p && (t==0 || p>=3) || error("Impossible coincidence counts")
    end
    key[3] == key[6] || key[2] > key[5] || error("A lost triple also loses a pair")
end

function savehist(path, h::Hist)
    isempty(h) && error("No trajectories to save")
    mkpath(dirname(path))
    tmp = path * ".part"
    open(tmp, "w") do io
        println(io, HEADER)
        for key in sort!(collect(keys(h)))
            checkentry(key, h[key])
            println(io, join((key..., h[key]), ','))
        end
    end
    digest = bytes2hex(open(sha256, tmp))
    Base.Filesystem.rename(tmp, path)
    digest
end

function loadhist(path, digest)
    data = read(path)
    bytes2hex(sha256(data)) == digest || error("Histogram checksum mismatch: $path")
    io = IOBuffer(data)
    readline(io) == HEADER || error("Incompatible histogram: $path")
    h = Hist()
    for line in eachline(io)
        c = parse.(Int, split(line, ','))
        length(c) == 7 || error("Invalid histogram row")
        key = ntuple(i -> c[i], 6)
        checkentry(key, c[7])
        haskey(h,key) && error("Duplicate histogram row")
        h[key] = c[7]
    end
    isempty(h) && error("Empty histogram")
    h
end

@inline addrow(acc::NTuple{K,Int}, row, f) where K = ntuple(j -> acc[j] + row[j]*f, Val(K))
function totals(keys::Vector{NTuple{K,Int}}, weights) where K
    result = ntuple(_ -> 0, Val(K))
    @inbounds for i in eachindex(keys, weights)
        row, f = keys[i], weights[i]
        result = addrow(result, row, f)
    end
    result
end

# The denominators include N trajectories, floor(T/w) complete bins, and the
# routing probabilities 1, 1/3 and 1/27 for singles, pairs and triples.
function moments(x, T, w, n)
    exposure = n * floor(Int, T/w) * w
    exposure > 0 || error("Expected at least one trajectory and a complete bin")
    one(j) = (x[j+1]/exposure, 3x[j+2]/(exposure*w), 27x[j+3]/(exposure*w^2))
    one(0), one(3)
end
connected((i,p,t)) = t - 3*p*i + 2*i^3

function resamples(h::Dict{NTuple{K,Int},Int}, B, seed) where K
    B >= 2 || throw(ArgumentError("At least two bootstrap replicates required"))
    rows = sort!(collect(keys(h)))
    f = [h[k] for k in rows]
    n = sum(f)
    rng = Xoshiro(seed)
    # Drawing N records with replacement is exactly multinomial sampling of
    # the joint tuple frequencies. One draw supplies all six columns.
    distribution = Multinomial(n, f ./ n)
    weights = similar(f)
    draws = Vector{NTuple{K,Int}}(undef, B)
    for b in eachindex(draws)
        rand!(rng, distribution, weights)
        draws[b] = totals(rows, weights)
    end
    draws
end

function errors(h, T, w, B, seed)
    n = sum(values(h))
    n > 1 || return (NaN, NaN, NaN)
    estimates = [connected.(moments(x,T,w,n)) for x in resamples(h,B,seed)]
    ideal, dead = first.(estimates), last.(estimates)
    # Avoid a tiny positive error for an exactly constant sample.
    sd(x) = all(==(first(x)),x) ? 0.0 : std(x)
    sd(ideal), sd(dead), sd(ideal .- dead)
end

# First-order influence is a diagnostic for the stopping rule only.
# The reported standard errors always use the nonlinear bootstrap above.
function diagnostics(h, T, w, zero_mean, dead_mean)
    function linear((i,p,t), (I,P,G))
        (t-G) - 3I*(p-P) + (6I^2-3P)*(i-I)
    end
    lost2 = lost22 = lost3 = lost32 = affected2 = affected3 = 0
    m2 = m4 = peak = 0.
    for (x, f) in h
        a, b = x[2]-x[5], x[3]-x[6]
        lost2 += a*f
        lost22 += a^2*f
        lost3 += b*f
        lost32 += b^2*f
        affected2 += (a>0)*f
        affected3 += (b>0)*f
        z, d = moments(x,T,w,1)
        u = (linear(z, zero_mean) - linear(d, dead_mean))^2
        peak = max(peak, u)
        m2 += f*u
        m4 += f*u^2
    end
    effective(a,b) = b > 0 ? Float64(a)^2/b : 0.
    (; second=effective(m2,m4), pairs=effective(lost2,lost22), triples=effective(lost3,lost32),
       influence=m2 > 0 ? peak/m2 : Inf, lost2,lost22,lost3,lost32,affected2,affected3)
end

function summarize(h::Hist, T, w; B=1000, seed=12345)
    n = sum(values(h))
    n > 0 || throw(ArgumentError("Empty trajectory ensemble"))
    rows = collect(keys(h))
    z,d = moments(totals(rows, [h[k] for k in rows]), T,w,n)
    ideal,dead = connected(z),connected(d)
    bias = ideal-dead
    triple = z[3]-d[3]
    pair = -3*(z[2]*z[1]-d[2]*d[1])
    cube = 2*(z[1]^3-d[1]^3)
    ideal_se,dead_se,bias_se = errors(h,T,w,B,seed)
    rel = n > 1 && bias != 0 ? bias_se/abs(bias) : Inf
    (;n,ideal,dead,bias,ideal_se,dead_se,bias_se,triple,pair,cube,rel,diagnostics(h,T,w,z,d)...)
end

function passed(s, limits)
    0 < s.rel <= limits["relative_se"] && s.influence <= limits["influence"] &&
        s.second >= limits["second"] && s.pairs >= limits["pairs"] && s.triples >= limits["triples"]
end

# The Python checker reuses only the RNG and multinomial draw. It independently
# normalizes integer totals and reconstructs the connected correlators and SEs.
function replay()
    while !eof(stdin)
        k,B,seed = parse.(Int, split(readline()))
        h = Hist()
        for _ in 1:k
            row = parse.(Int, split(readline()))
            h[ntuple(i->row[i],6)] = row[7]
        end
        for x in resamples(h,B,seed)
            println(join(x, ' '))
        end
        flush(stdout)
    end
end

end # module

if abspath(PROGRAM_FILE) == @__FILE__
    Pooled.replay()
end
