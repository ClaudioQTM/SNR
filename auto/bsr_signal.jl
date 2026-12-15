include("fixed_bin.jl")

# All operators use the simulator's column-major vec(rho) convention.
function qrt_operators(model)
    c = model.config
    d = model.dimension
    m = c.atom_count
    sm = [Sim.local_operator(ComplexF64[0 0; 1 0], i, m) for i in 1:m]
    s = sum(sm)
    drive = sqrt(c.beta * c.gamma_total) * c.alpha
    cascade = sum(sm[i]' * sm[j] - sm[j]' * sm[i] for j in 2:m for i in 1:j-1)
    L = -im * drive * Sim.commutator_map(s+s') +
        c.gamma_total * (c.beta/2 * Sim.commutator_map(cascade) +
        (1-c.beta) * sum(Sim.dissipator_map, sm) + c.beta * Sim.dissipator_map(s))
    a = c.alpha * Matrix{ComplexF64}(I, d, d) - im * sqrt(c.beta*c.gamma_total) * s
    J = Sim.left_right_map(a, a')
    # The unconditioned generator must also be recovered by summing the
    # jump and no-jump terms from the independent trajectory calculation.
    @assert norm(L - ((model.no_jump_map - I)/Sim.time_step(c) + model.jump_map), 1) < 1e-8
    @assert norm(J - model.jump_map) < 1e-12
    @assert norm(L' * Sim.trace_weights(d)) < 1e-11
    @assert norm(L * vec(model.rho_ss)) < 1e-10
    @assert abs(tr(model.rho_ss) - 1) < 1e-12
    return L, J, a
end

# Constant-coefficient QRT. Evaluate exp(hL)x by Horner's method. The
# per-step remainder in the induced 1-norm is <= exp(z) z^13/13!, z<=0.25.
function propagate_grid(L, initial, h, points)
    @assert h * opnorm(L, 1) <= 0.25
    out = Matrix{ComplexF64}(undef, length(initial), points)
    out[:,1] .= initial
    tmp = similar(initial)
    for k in 2:points
        x = view(out, :, k-1)
        y = view(out, :, k)
        copyto!(y, x)
        for p in 12:-1:1
            mul!(tmp, L, y)
            @. y = x + (h/p) * tmp
        end
    end
    return out
end

# Connected Gaussian contribution from the centered two-time correlators
# f(t)=<da(t) da(0)> and c(t)=<da†(t) da(0)>, at delays u, v-u and v.
@inline function gaussian_connected(mu, f, c, i, j, k)
    fi, fj, fk = f[i], f[j], f[k]
    ci, cj, ck = c[i], c[j], c[k]
    constant = ci*cj*conj(ck) + conj(fi)*fj*conj(ck) +
        conj(fi)*fk*conj(cj) + conj(fk)*fj*conj(ci)
    coherent = conj(fi)*(conj(ck)+conj(cj)) + conj(fk)*(conj(ci)+cj) +
        conj(fj)*(ci+ck)
    power = conj(ci)*ck + ci*cj + ck*conj(cj) +
        conj(fi)*fk + conj(fi)*fj + conj(fj)*fk
    return 2real(constant + mu^2 * coherent + abs2(mu) * power)
end

function fixed_bin_signal(model, operators, width)
    L, J, a = operators
    rho = model.rho_ss
    intensity = vec(a' * a)
    mu = tr(a*rho)
    flux = real(model.output_power)
    points = 801
    h = width/(points-1)
    after_first = propagate_grid(L, J*vec(rho), h, points)
    g2 = [dot(intensity, x) for x in eachcol(after_first)]
    single = propagate_grid(L, vec(a*rho), h, points)
    f = [dot(vec(a'), x) - mu^2 for x in eachcol(single)]
    c = [dot(vec(a), x) - abs2(mu) for x in eachcol(single)]

    # For u <= v, G3(0,u,v) = <exp((v-u)L†)I_out, J exp(uL)J rho>.
    observable = propagate_grid(copy(L'), intensity, h, points)
    g3 = observable' * (J * after_first)
    @assert abs(g3[1,1] - tr(model.third_order_intensity*rho)) < 1e-11
    @assert maximum(abs, imag.(g3)) < 1e-10
    if model.config.atom_count == 2
        # Check a nonzero, unequal pair of delays by direct forward regression.
        u, lag = 213, 348
        first = exp(Matrix(L)*(u*h)) * (J*vec(rho))
        second = exp(Matrix(L)*(lag*h)) * (J*first)
        @assert abs(dot(intensity,second) - g3[lag+1,u+1]) < 1e-12
    end
    # The operator regression uses successive gaps u and v-u. Store the
    # upper triangle at absolute delays u and v for the placement weight.
    diff = Matrix{Float64}(undef, points, points)
    ideal, gaussian = similar(diff), similar(diff)
    for i in 1:points, j in 1:(points-i+1)
        k = i+j-1
        ideal[i,k] = real(g3[j,i])
        disconnected = flux * real(g2[i]+g2[j]+g2[k]) - 2flux^3
        gaussian[i,k] = gaussian_connected(mu,f,c,i,j,k) + disconnected
        diff[i,k] = ideal[i,k] - gaussian[i,k]
    end
    # Use the signed difference. Take the absolute value only in the BSR.
    coarse = bin_average(@view diff[1:2:end,1:2:end])
    fine = bin_average(diff)
    ideal801, gaussian801 = bin_average(ideal), bin_average(gaussian)
    @assert isfinite(coarse) && isfinite(fine) && !iszero(fine)
    @assert isapprox(fine, ideal801-gaussian801; rtol=1e-10, atol=1e-14)
    return (; definition="fixed_bin", delta401=coarse, delta801=fine,
            relative_change=abs(coarse-fine)/abs(fine), ideal801, gaussian801)
end

function calculate_signals()
    rows = NamedTuple[]
    for (n,total) in ROWS
        model = build_model(config(n, total, 2))
        operators = qrt_operators(model)
        for width in (2,3)
            s = fixed_bin_signal(model, operators, width)
            push!(rows, (; n, width, flux=real(model.output_power), s...))
            progress(@sprintf("Fixed-bin QRT N=%d w=%d, delta401=%.12g, delta801=%.12g, change=%.4g%%",
                n, width, s.delta401, s.delta801, 100s.relative_change))
        end
    end
    write_results("signals.csv", rows)
    return rows
end
