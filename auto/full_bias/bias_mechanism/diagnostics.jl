include("records.jl")

# Fixed-bin QRT signals. See ../../bsr_signal.jl and ../bsr_check.md.
const SIGNAL = Dict(2.0=>0.001158872943743907,3.0=>0.0009317284358472083)

function record_terms(i,p,t)
    (i,p,t,i*p,i^2,i^3)
end

function row_terms(x,r)
    (record_terms(x[1,r],x[2,r],x[3,r])...,record_terms(x[4,r],x[5,r],x[6,r])...)
end

function one_side(total,n)
    i,p,t,ip,ii,iii = total
    # Symmetric unbiased products of ensemble means across distinct records.
    ipU = (i*p-ip)/(n*(n-1))
    iiiU = (i^3-3i*ii+2iii)/(n*(n-1)*(n-2))
    return (I=i/n,P=p/n,T=t/n,minus3IP=-3ip/n,twocube=2iii/n,
            plugin=(t-3ip+2iii)/n, distinct=t/n-3ipU+2iiiU,
            mean_cube=iii/n, pair_excess=3*(ip-iii)/n,
            ensemble=t/n-3*(i/n)*(p/n)+2*(i/n)^3)
end

function contrasts(total,n,exposure)
    z = one_side(total[1:6],n)
    d = one_side(total[7:12],n)
    delta = NamedTuple{keys(z)}(values(z) .- values(d))
    # Counterfactual independent per-click thinning with matched mean retention.
    # Condition on the original record before averaging over the thinning.
    eta = d.I/z.I
    thin = (1-eta^3)*z.plugin -
           6eta^2*(1-eta)*(total[5]/n-z.P)/exposure -
           2eta*(1-eta)*(1-2eta)*z.I/exposure^2
    return (; delta..., lossI=1-eta, lossP=delta.P/z.P, lossT=delta.T/z.T,
            reduction=delta.T-delta.plugin, both=delta.T+delta.plugin,
            finite=delta.plugin-delta.distinct,
            thinT=(1-eta^3)*z.T, thinC=(1-eta^3)*z.distinct, thinPlugin=thin,
            excess=delta.plugin-thin)
end

function analysis(x,cfg)
    n = size(x,2)
    w = cfg.bin_width
    exposure = floor(cfg.total_time/w)*w
    total = mapreduce(r->row_terms(x,r), (a,b)->a.+b, 1:n)
    z = one_side(total[1:6],n)
    d = one_side(total[7:12],n)
    println("Ideal = ",z,"\nFiltered = ",d)
    b = contrasts(total,n,exposure)
    # Paired delete-one jackknife, deleting a matched pair from every term.
    # Welford sums avoid storing a matrix of pseudo-values.
    means = zero.(values(b))
    sums = means
    for r in 1:n
        v = values(contrasts(total .- row_terms(x,r),n-1,exposure))
        change = v .- means
        means = means .+ change ./ r
        sums = sums .+ change .* (v .- means)
    end
    se = NamedTuple{keys(b)}(sqrt.((n-1)/n .* sums))
    @assert isapprox(b.T,b.plugin+b.mean_cube+b.pair_excess,atol=1e-13)
    i,p,t,j,q,u = eachrow(x)
    A = t .- u
    L = @. -3*(i*p-j*q) + 2*(i^3-j^3)
    D = A .+ L
    @assert isapprox(b.plugin,mean(D),atol=1e-13)
    @assert isapprox(se.plugin,std(D)/sqrt(n),rtol=1e-8,atol=1e-13)
    @assert isapprox(se.reduction,std(L)/sqrt(n),rtol=1e-8,atol=1e-13)
    println("w = $w, tau = $(cfg.detector_dead_time), R = $n")
    for name in keys(b)
        @printf("%14s  % .10g +/- %.7g",String(name),b[name],se[name])
        if !(name in (:I,:P,:lossI,:lossP,:lossT))
            @printf("   /|DeltaS| = % .7f +/- %.7f",b[name]/SIGNAL[w],se[name]/SIGNAL[w])
        end
        println()
    end
    println("changed singles, pairs, triples = ",(count(i.>j),count(p.>q),count(A.>0)))
    println("negative, positive connected differences = ",(count(<(0),D),count(>(0),D)))
    println("corr(T,lower terms) = ",cor(A,L))
    println("mean connected contributions with and without lost triples = ",
            (sum(D[A.>0])/n,sum(D[A.==0])/n))
    if isfinite(b.T) && b.T > 1.96se.T
        # Fieller set for the ratio E[D_C]/E[D_T] using paired sample covariance.
        c = 1.96^2/n
        aa = mean(A)^2-c*var(A)
        bb = mean(A)*mean(D)-c*cov(A,D)
        cc = mean(D)^2-c*var(D)
        h = sqrt(bb^2-aa*cc)
        println("Connected/raw fraction and Fieller interval = ",
                (b.plugin/b.T,(bb-h)/aa,(bb+h)/aa))
    end
    println()
    flush(stdout)
    return b,se
end

function run_checks(histories; seed, widths=(2.,3.), taus=(0.15,))
    for w in widths, tau in taus
        cfg = settings(width=w,tau=tau,runs=length(histories),seed=seed)
        data = measurements(histories,cfg)
        b,se = analysis(data,cfg)
        if w==2 && tau==0.15 && length(histories)==5000 && seed==1234
            @assert b.plugin ≈ 0.00022405089530728642
            @assert b.T ≈ 0.0014047297297297297
        end
    end
end

if abspath(PROGRAM_FILE)==@__FILE__
    run_checks(original_histories();seed=1234)
    if "--replicate" in ARGS
        cfg = settings(runs=200_000,seed=9_000_000)
        histories = additional_histories(cfg)
        run_checks(histories;seed=cfg.seed,widths=(2.,),taus=(0.05,0.15,0.30))
        run_checks(histories;seed=cfg.seed,widths=(3.,))
    end
end
