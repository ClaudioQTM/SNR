"""
    bin_average(values)

Average a stationary, permutation-symmetric three-time function over one
fixed bin. The upper triangle stores F(0,u,v) at u=(i-1)w/m, v=(k-1)w/m.
Ordering the three times gives six permutations and a translation range
w-v. In units of w this is 6 ∫₀¹ (1-v) ∫₀ᵛ F(0,wu,wv) du dv.

Use trapezoids in u and Simpson's rule in v. Both outer endpoints have
zero weight. Accumulate in double precision even for Float32 CPU grids.
"""
function bin_average(values::AbstractMatrix{<:Real})
    m = size(values, 1) - 1
    m >= 2 && iseven(m) && size(values, 2) == m+1 ||
        throw(ArgumentError("expected a square grid with an odd number of points ≥ 3"))
    result = 0.0
    for v in 1:m-1
        col = view(values, 1:v+1, v+1)
        inner = (sum(Float64, col) - (Float64(first(col)) + Float64(last(col)))/2) / m
        result += (isodd(v) ? 4 : 2) * (1-v/m) * inner
    end
    return 6 * result / (3m)
end
