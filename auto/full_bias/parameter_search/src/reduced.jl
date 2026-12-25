"""
Approximate discrete waiting-time dynamics for the large resonant chains.
Include this file after ../../bias_mechanism/records.jl and call
`a = Reduced.project(prepare(cfg))`, then `table = survival_table(a)`.
Use the original full model for the fixed-bin QRT denominator.

Run `julia -t 1 src/reduced.jl` to test the projection against the unreduced
sparse time-step recursion at both resolutions. Optional positional arguments
select M, power, beta, number of direct reference histories, in that order.
"""
module Reduced

using LinearAlgebra, SparseArrays, Random, Printf

# Reachability in the trace-zero space, starting with one jump from x.
# Since (N+J)x ≈ 0 for a steady state and (N+J)'t = 0, the first no-click
# direction is redundant for both the forward and adjoint constructions.
function krylov(H, J, x, t, rank)
    V = zeros(length(x),rank)
    Z = reshape(x,:,1)
    r = 0
    while r < rank
        W = r == 0 ? J*Z : hcat(H*Z,J*Z)
        U = @view V[:,1:r]
        for _ in 1:2
            W .-= x*(t'*W)
            r > 0 && mul!(W,U,U'*W,-1.,1.)
        end
        f = svd!(W)
        k = min(rank-r,count(>(1e-14),f.S))
        k == 0 && break
        Z = f.U[:,1:k]
        for _ in 1:2
            Z .-= x*(t'*Z)
            r > 0 && mul!(Z,U,U'*Z,-1.,1.)
        end
        Z = Matrix(qr!(Z).Q)
        V[:,r+1:r+k] .= Z
        # Retain the singular weights when growing the next block.
        Z .*= f.S[1:k]'
        r += k
    end
    return V[:,1:r]
end

# Reweight the Krylov directions by how much of the propagated jump
# state reaches them. The two auxiliary matrices here serve only to
# choose a basis. The projected trajectory maps below use the original dt.
function weighted_basis(U, x, t, N, J)
    Y = U - t*(x'*U)
    A = 0.18*(Y'*(N*U)) + I
    C = 0.16*(Y'*(J*U))
    v = Y'*(J*x)
    source = v*v'
    G = copy(source)
    z, tmp = similar(G), similar(G)
    for _ in 1:45
        copyto!(z,source)
        for M in (A,C)
            mul!(tmp,M,G)
            mul!(z,tmp,M',1.,1.)
        end
        G,z = z,G
    end
    f = eigen(Symmetric(G))
    # A fractional power reduces the conditioning penalty from very
    # small eigenvalues of this finite-horizon Gram matrix.
    return (U*f.vectors) .* (max.(f.values,0.).^0.29)'
end

function basis(m, rank, order)
    dt = m.config.total_time/m.config.steps
    p = m.config.alpha^2
    d = m.config.atom_count
    # The FullBias vector packs the upper triangle of a rephased density
    # matrix. Scale its entries by the total bra/ket excitation count.
    w = [1.45^(2d-count_ones(i-1)-count_ones(j-1)) for j=1:2^d for i=1:j]
    N = Diagonal(w)*((m.no_jump-I)/dt)*Diagonal(1 ./ w)
    J = Diagonal(w)*(m.jump/p)*Diagonal(1 ./ w)
    x = w.*m.x0
    t = zeros(length(x))
    t[m.diagonal] .= 1 ./ w[m.diagonal]
    function block(H,K,x,t)
        U = krylov(0.48*H,0.5*K,x,t,rank)
        weighted_basis(U,x,t,H,K)
    end
    right = block(N,J,x,t)
    left = block(copy(N'),copy(J'),t,x)
    # Pair forward jump states with observable directions. Reserve the
    # first coefficient exactly for the trace and the steady-state seed.
    s = svd(left'*right)
    1 <= order <= length(s.S) && s.S[order] > 0 || error("Insufficient projection rank")
    invroot = 1 ./ sqrt.(s.S[1:order])
    B = hcat(x,right*(s.V[:,1:order] .* invroot')) ./ w
    R = hcat(t,left*(s.U[:,1:order] .* invroot')) .* w
    overlap = R'*B
    norm(overlap-I) < 1e-6 || error("Ill-conditioned projection")
    return B, R / transpose(overlap)
end

"""
    project(m; rank=448, order=160)

Map a FullBias prepared model to a two-sided Krylov approximation with
`order+1` coordinates. M=8 is used by the heat maps. The reference moments are passed
through from the full steady state. The compressed dynamics are approximate,
so convergence and conditional probabilities require separate validation.
"""
function project(m; rank=448, order=160)
    m.config.atom_count in (6,7,8) || throw(ArgumentError("Expected M=6, 7 or 8"))
    B,R = basis(m,rank,order)
    dt = m.config.total_time/m.config.steps
    A = R'*((m.no_jump-I)*B) + I
    J = R'*(m.jump*B)
    x = zeros(order+1)
    x[1] = 1.
    # Trace loss per step equals the jump probability. Enforce this
    # scalar identity to working precision after projection.
    norm(A[1,:]+dt*J[1,:]-x,Inf) < 1e-10 || error("Trace identity failed")
    A[1,:] .= x .- dt.*J[1,:]
    maximum(abs,eigvals(A)) < 1 || error("Unstable projected no-click map")
    return (;config=m.config, x0=x, no_jump=A, jump=J, diagonal=1:1,
            flux=J[1,:], reference=m.reference)
end

# Evaluate the exact no-click survival and subsequent jump rate for
# preselected strings. The gap is the number of no-click steps before
# each jump. Calling this with the reduced model evaluates the same
# quantities with the projection.
function conditional(m,gaps)
    x = copy(m.x0)
    y = similar(x)
    h = zeros(2,length(gaps))
    for (i,k) in enumerate(gaps)
        for _ in 1:k
            mul!(y,m.no_jump,x)
            x,y = y,x
        end
        u = sum(view(x,m.diagonal))
        mul!(y,m.jump,x)
        p = sum(view(y,m.diagonal))
        0 < u <= 1+1e-10 && p>0 || error("Invalid survival or jump rate")
        h[1,i],h[2,i] = u,p/u
        x .= y ./ p
    end
    return h
end

# Independent, sequential inverse-survival sampler on the uncompressed
# discrete maps. Draws one uniform per waiting time, including the last
# censored gap. Matched histories test the accelerated search end-to-end.
function direct(m,r)
    rng = Xoshiro(m.config.seed+r)
    u = rand(rng)
    x = copy(m.x0)
    y = similar(x)
    events = Int[]
    dt = m.config.total_time/m.config.steps
    for step in 1:m.config.steps
        mass = sum(view(x,m.diagonal))
        p = dt*dot(m.flux,x)
        0 <= p <= mass || error("Invalid direct emission probability")
        if mass-p < u
            push!(events,step)
            mul!(y,m.jump,x)
            y ./= sum(view(y,m.diagonal))
            u = rand(rng)
        else
            mul!(y,m.no_jump,x)
        end
        x,y = y,x
    end
    return events
end

if abspath(PROGRAM_FILE) == @__FILE__
    include("../../bias_mechanism/records.jl")

    function validate(M,p,beta,steps,n)
        cfg = configuration(atom_count=M, alpha=sqrt(p), beta=beta,
                            total_time=75., steps=steps, detector_dead_time=.15)
        m = prepare(cfg)
        a = project(m)
        table = survival_table(a)
        @printf("M=%d p=%g β=%g dt=%g order=%d\n",M,p,beta,75/steps,length(a.x0)-1)
        for (name,times) in (("ordinary",fill(2.5,6)),
                             ("cluster",[2.5,.1,.125,.125,.005,2.,2.5,5.5,11.5]))
            gaps = round.(Int,times.*(steps/75))
            ref = conditional(m,gaps)
            trial = conditional(a,gaps)
            for j in (4,length(gaps))
                e = maximum(abs,trial[1,1:j]-ref[1,1:j])
                f = maximum(abs,trial[2,1:j]./ref[2,1:j].-1)
                @printf("  %s through %d jumps, max |Δsurvival| %.4g, max rel. rate error %.4g\n",name,j,e,f)
                @assert e < (j==4 ? 1e-6 : 1e-3) && f < (j==4 ? 1e-5 : 1e-2)
            end
        end
        for r in 1:n
            @assert direct(m,r) == waiting_times(a,table,r)
        end
        @printf("  matched %d/%d full histories\n",n,n)
        flush(stdout)
    end

    function main(args)
        BLAS.set_num_threads(1)
        jobs = isempty(args) ? [(m,p,.099,2) for m in (6,7) for p in (.4,.5,.6)] :
            [(parse(Int,args[1]),parse(Float64,args[2]),parse(Float64,args[3]),parse(Int,args[4]))]
        for (m,p,b,n) in jobs, s in (15000,30000)
            validate(m,p,b,s,n)
        end
    end
    main(ARGS)
end

end
