# Reconstruct the singles and cross-detector pairs missing from trajectories_N*.csv.
# Uses the same discrete no-jump map, random streams, splitter and dead-time rule
# as run_bsr.jl. Existing trajectory and theory files are read only.
# Run in SNR/auto with Julia 1.12.7
#   julia --threads 8 connected_bsr.jl 6 --replay   # regenerate counts and report
#   julia connected_bsr.jl 6                         # report from saved counts
#   julia --threads 8 connected_bsr.jl 6 --extend 10000
#   julia connected_bsr.jl 6 --report 10000
# Both signed ratios use ideal minus dead, divided by the same absolute fixed-bin
# delta801. The homodyne reference is held fixed across each paired comparison.
include("run_bsr.jl")

const BLOCK = 256
const Counts = NTuple{3,Int} # sum over channels, sum over distinct pairs, triples
const Record = NTuple{4,Counts} # ideal and dead for w=2, then ideal and dead for w=3

function replay_operators(model)
    # The resonant drive permits a change of phase making rho real symmetric.
    # E expands its independent entries and R recovers the upper triangle.
    d = model.dimension
    phase = [(-im)^(model.config.atom_count-count_ones(i-1)) for i in 1:d]
    ij = [i+(j-1)*d for j in 1:d for i in 1:j]
    u = vec(phase*phase')
    index = reshape(1:d^2,d,d)
    independent = [max(index[i,j],index[j,i]) for i in 1:d,j in 1:d]
    E = sparse(1:d^2,searchsortedfirst.(Ref(ij),vec(independent)),ComplexF64.(u))
    R = sparse(1:length(ij),ij,ComplexF64.(conj.(u[ij])),length(ij),d^2)
    function reduced(A)
        M = R*(A*E)
        @assert iszero(imag(M))
        @assert A*E == E*M
        return dropzeros!(real(M))
    end
    D = reduced(model.no_jump_map) - I
    J = reduced(model.jump_map)
    x = real(R*vec(model.rho_ss))
    @assert norm(E*x-vec(model.rho_ss)) < 1e-13
    trw = real(transpose(E)*Sim.trace_weights(d))
    flux = real(transpose(E)*model.flux_weights)
    @assert norm(transpose(J)*trw-flux,Inf) < 1e-13
    return (; D, J, x, trw, flux, bound=opnorm(D,Inf))
end

# Unnormalized state after s no-click steps is (I+D)^s x. Form the binomial
# terms for BLOCK once, then rescale each by binomial(s,k)/binomial(BLOCK,k).
# This tests every original uniform draw in order, without changing dt.
function emissions(op, cfg, r)
    rng = Xoshiro(cfg.seed+r)
    dt = Sim.time_step(cfg)
    hits = Int[]
    x = copy(op.x)
    V = Matrix{Float64}(undef,length(x),BLOCK+1)
    masses, rates = zeros(BLOCK+1), zeros(BLOCK+1)
    pos = 0
    min_gap = Inf
    while pos < cfg.steps
        V[:,1] = x
        k = 0
        while k < BLOCK
            k += 1
            col = view(V,:,k+1)
            mul!(col,op.D,view(V,:,k))
            col .*= (BLOCK-k+1)/k
            # All following terms are bounded by a geometric series, also
            # for s < BLOCK. Stop only below 1e-19 per state entry.
            q = (BLOCK-k)*op.bound/(k+1)
            q < 1 && norm(col,Inf)*q < 1e-19*(1-q) && break
        end
        for j in 1:k+1
            masses[j] = dot(op.trw,view(V,:,j))
            rates[j] = dt*dot(op.flux,view(V,:,j))
        end
        n = min(BLOCK,cfg.steps-pos)
        s = 0
        while s < n
            mass, rate, c = masses[1], rates[1], 1.0
            for j in 1:min(k,s)
                c *= (s-j+1)/(BLOCK-j+1)
                mass += c*masses[j+1]
                rate += c*rates[j+1]
            end
            p = rate/mass
            @assert mass > 0 && 0 <= p <= 1
            draw = rand(rng)
            min_gap = min(min_gap,abs(draw-p))
            draw < p && break
            s += 1
        end
        c = 1.0
        for j in 1:min(k,s)
            c *= (s-j+1)/(BLOCK-j+1)
            @views x .+= c .* V[:,j+1]
        end
        pos += s
        if s < n
            pos += 1
            push!(hits,pos)
            mul!(view(V,:,1),op.J,x)
            copyto!(x,view(V,:,1))
        end
        x ./= dot(op.trw,x)
    end
    return hits,min_gap
end

function detector_counts(cfg, r, hits)
    dt = Sim.time_step(cfg)
    rng = Xoshiro(cfg.seed+cfg.trajectories+r)
    prev = zeros(Int,3)
    steps = (round(Int,2/dt),round(Int,3/dt))
    bins = ntuple(i->zeros(Int,div(cfg.steps,steps[cld(i,2)]),3),4)
    branches = UInt8[]
    for s in hits
        a = Sim.select_branch(rng,cfg.splitter_probabilities)
        ready = prev[a]==0 || (s-prev[a])*dt > cfg.detector_dead_time
        ready && (prev[a]=s)
        push!(branches,ready ? a : 0)
        for j in 1:2
            b = cld(s,steps[j])
            b > size(bins[2j],1) && continue
            bins[2j-1][b,a] += 1
            ready && (bins[2j][b,a] += 1)
        end
    end
    totals = map(bins) do counts
        pairs = triples = 0
        for (a,b,c) in eachrow(counts)
            pairs += a*b+a*c+b*c
            triples += a*b*c
        end
        (sum(counts),pairs,triples)
    end
    return totals,branches
end

base_count(n) = only(count for (atoms,count) in ROWS if atoms==n)
subdir(n,total) = total==base_count(n) ? "" : "N$(n)_$(total)"
counts_path(n,total) = joinpath(OUT,subdir(n,total),"connected_counts_N$n.csv")

function replay(n,total)
    base = base_count(n)
    @assert total >= base
    rows = samples(n,base)
    @assert length(rows)==base
    cfg = config(n,base,2)
    @assert cfg.splitter_probabilities == (1/3,1/3,1/3)
    settings = read(joinpath(OUT,"settings.txt"),String)
    @assert occursin(bytes2hex(sha256(read(joinpath(@__DIR__,"g3c_SNR_auto.jl")))),settings)
    @assert all(occursin(repr(config(n,base,w)),settings) for w in (2,3))
    model = build_model(cfg)
    op = replay_operators(model)
    records = Vector{Record}(undef,total)
    gaps = fill(Inf,total)
    # A batch consumes two adjacent ranges of 'base' seeds for jumps and
    # splitter choices. Skip both ranges before starting the next batch.
    startrow = total==base ? 1 : base+1
    if total>base
        records[1:base] = read_counts(n,base)
        println("Keeping the first $base trajectories and generating $(total-base) more")
    end
    direct = fill(false,total)  # distinct bytes for concurrent writes
    flush(stdout)
    start = time()
    for first in startrow:500:total
        last = min(first+499,total)
        Threads.@threads :static for id in first:last
            r = id + base*div(id-1,base)
            hits,gaps[id] = emissions(op,cfg,r)
            rec,branches = detector_counts(cfg,r,hits)
            @assert length(hits)==rec[3][1]
            if id<=base
                @assert length(hits)==rows[id][2]
                @assert all(rec[i][3]==rows[id][i+2] for i in 1:4)
            end
            lost = rec[1][3]!=rec[2][3] || rec[3][3]!=rec[4][3]
            if id==startrow || id==total || gaps[id] < 1e-10 || (n==6 && lost)
                ref = Sim.simulate_trajectory(model,r,base,Val(true),Val(true))
                @assert hits==findall(ref.emission_record)
                @assert branches==ref.branch_record[hits]
                @assert rec[1][3]==ref.zero_dead_time_stats.triple_weight
                @assert rec[2][3]==ref.stats.triple_weight
                direct[id] = true
            end
            records[id]=rec
        end
        @printf("Verified %d/%d trajectories in %.1f s, minimum draw gap %.3g\n",
                last,total,time()-start,minimum(view(gaps,1:last)))
        flush(stdout)
    end
    println("Direct checks against the original solver passed for ",findall(direct))
    mkpath(joinpath(OUT,subdir(n,total)))
    replace_file(counts_path(n,total)) do io
        header = ["$(tag)_$(moment)" for tag in ("w2_ideal","w2_dead","w3_ideal","w3_dead")
                  for moment in ("singles","pairs","triples")]
        println(io,"trajectory,",join(header,','))
        for (r,rec) in enumerate(records)
            println(io,r,',',join(Iterators.flatten(rec),','))
        end
    end
    return records
end

function read_counts(n,total)
    raw = readlines(counts_path(n,total))
    @assert length(raw)==total+1
    records = Vector{Record}(undef,total)
    for r in 1:total
        v = parse.(Int,split(raw[r+1],','))
        @assert length(v)==13 && v[1]==r
        records[r] = ntuple(j->(v[3j-1],v[3j],v[3j+1]),4)
    end
    return records
end

function fixed_signal(n,w)
    lines = readlines(joinpath(OUT,"signals.csv"))
    cols = split(first(lines),',')
    v = split(only(line for line in lines if startswith(line,"$n,$w,")),',')
    @assert v[findfirst(==("definition"),cols)]=="fixed_bin"
    return parse(Float64,v[findfirst(==("delta801"),cols)])
end

# Use distinct trajectories in products to avoid finite-sample self-correlations.
# The sum over the three detector pairs estimates P = the same-bin mean of G2.
function terms(s,m)
    i,p,t,ip,ii,iii = s
    pair = -3*(i*p-ip)/(m*(m-1))
    single = 2*(i^3-3i*ii+2iii)/(m*(m-1)*(m-2))
    [i/m,p/m,t/m,pair,single,t/m+pair+single,pair+single]
end

function compare_counts(records,n,w)
    m = length(records)
    cfg = config(n,m,w)
    B = div(cfg.steps,round(Int,w/Sim.time_step(cfg)))
    delta = fixed_signal(n,w)
    vals = zeros(7,2)
    leaveout = zeros(7,m,2)
    for a in 1:2
        moments = zeros(6,m)
        for r in 1:m
            singles,pairs,triples = records[r][2*(w-2)+a]
            i = singles/(B*w)
            p = 3*pairs/(B*w^2)
            t = 27*triples/(B*w^3)
            moments[:,r] .= (i,p,t,i*p,i^2,i^3)
        end
        sums = vec(sum(moments,dims=2))
        vals[:,a] = terms(sums,m)
        for r in 1:m
            leaveout[:,r,a] = terms(sums-moments[:,r],m-1)
        end
    end
    # Delete the same trajectory in both detector records and all moment orders.
    bias = vals[:,1]-vals[:,2]
    se = (m-1)/sqrt(m) .* vec(std(leaveout[:,:,1]-leaveout[:,:,2],dims=2))
    b = bias/abs(delta)
    e = se/abs(delta)
    names = ("I","P","G3","-3IP","2I^3","G3c","G3c_minus_G3")
    components = [(; n,width=w,term=names[j],ideal=vals[j,1],dead=vals[j,2],
                   bias=bias[j],bias_se=se[j]) for j in 1:7]
    summary = (; n,width=w,trajectories=m,bins=B,delta801=delta,
               triples_bsr=b[3],triples_se=e[3],connected_bsr=b[6],connected_se=e[6],
               connected_minus_triples=b[7],difference_se=e[7])
    return summary,components
end

function connected_report(n,total,records)
    base = base_count(n)
    rows = samples(n,base)
    @assert length(rows)==base
    if total>base
        @assert records[1:base]==read_counts(n,base)
        for r in base+1:total
            rec = records[r]
            push!(rows,(r,rec[3][1],rec[1][3],rec[2][3],rec[3][3],rec[4][3]))
        end
    end
    @assert length(rows)==length(records)==total
    for (rec,row) in zip(records,rows)
        @assert all(rec[k][3]==row[k+2] for k in 1:4)
        @assert rec[3][1]==row[2]
        @assert all(all(rec[j].>=rec[j+1]) for j in (1,3))
    end
    results = map((2,3)) do w
        summary,components = compare_counts(records,n,w)
        ref = summarize(rows,(; n,width=w,definition="fixed_bin",
                              delta401=missing,delta801=summary.delta801))
        @assert isapprox(ref.bsr,summary.triples_bsr,atol=1e-10)
        @assert isapprox(ref.se,summary.triples_se,atol=1e-10)
        println(summary)
        foreach(println,components)
        (summary,components)
    end
    dir = subdir(n,total)
    write_results(joinpath(dir,"connected_bsr_N$n.csv"),first.(results))
    write_results(joinpath(dir,"connected_terms_N$n.csv"),vcat(last.(results)...))
end

if abspath(PROGRAM_FILE)==@__FILE__
    BLAS.set_num_threads(1)
    n = isempty(ARGS) ? 6 : parse(Int,ARGS[1])
    base = base_count(n)
    total = length(ARGS)==3 ? parse(Int,ARGS[3]) : base
    records = if length(ARGS)==3 && ARGS[2]=="--extend" && total>base
        replay(n,total)
    elseif length(ARGS)==2 && ARGS[2]=="--replay"
        replay(n,total)
    elseif length(ARGS)<=1 || (length(ARGS)==3 && ARGS[2]=="--report" && total>=base)
        read_counts(n,total)
    else
        error("Use connected_bsr.jl [n [--replay | --extend total | --report total]]")
    end
    connected_report(n,total,records)
end
