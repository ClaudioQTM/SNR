"""Independent ordinary histories at the M=7,8 map minima and a high-drive check.

Run with julia -t6 analysis/trajectory_checks.jl. Add --weighted for a
separate importance-sampling check of the ordinary second moments.
"""
module TrajectoryChecks

include("../src/sampler.jl")
include("../src/reduced.jl")

const BLOCK = 250_000
const JOBS = ((7,45,10,8_000_000), (8,45,9,16_000_000),
              (8,65,10,4_000_000), (8,95,10,1_000_000))

function model(M, p, beta)
    cfg = configuration(atom_count=M, alpha=sqrt(p), beta=beta, total_time=75.,
                        steps=30_000, bin_width=2., detector_dead_time=.15)
    m = Reduced.project(prepare(cfg); order=96)
    @assert norm((m.no_jump + .0025*m.jump)*m.x0 - m.x0) < 1e-10
    m
end

function simulate(io, M, ip, ib, n)
    p, beta = ip/100, ib/100
    # Separate the streams from both existing archives and the reference runs.
    seed = 2^62 + (M*10000 + ip*100 + ib)*10^8
    @assert n < 10^8 && n % BLOCK == 0
    m = model(M,p,beta)
    tab = fasttable(m)
    for start in 1:BLOCK:n
        samples = batch((m,), (tab,), seed, start:start+BLOCK-1, false)
        for i in 1:2
            w, tau = OBS[i]
            s = NamedTuple{FIELDS}(samples[i].v)
            @assert s.n == s.sw == s.sw2 == BLOCK && s.d2 == s.direct2
            @assert abs(s.d - (s.t + s.pair + s.cube)) < 1e-12*BLOCK
            println(io, join((M,p,beta,w,tau,.0025,96,seed,start,BLOCK,
                s.d,s.d2,s.d4,samples[i].maxd,s.t,s.tt,s.affected1,s.affected3),','))
        end
        if (start-1+BLOCK) % 1_000_000 == 0
            println((M,p,beta), " completed ", start-1+BLOCK, " / ", n)
            flush(io)
            flush(stdout)
        end
    end
end

# The proposal in sampler.jl oversamples short waiting times. For the physical
# second moment take E_q[weight * D^2]. E_q[(weight * D)^2] has a different use.
function weighted(io, M, ip, ib, n)
    p, beta = ip/100, ib/100
    seed = 2^62 + 2^60 + (M*10000 + ip*100 + ib)*10^8
    m = model(M,p,beta)
    tab = survival_table(m)
    block = 25_000
    @assert n < 10^8 && n % block == 0
    for start in 1:block:n
        k = Threads.nthreads()
        sums = zeros(8,2,k)
        Threads.@threads :static for j in 1:k
            buf = workspace(m)
            for r in start+j-1:k:start+block-1
                obs, weight, _ = onerecord!(buf,m,tab,seed+r,true)
                @assert 0 < weight <= 4
                for i in 1:2
                    x = weight * obs[i].D
                    y = weight * obs[i].D^2
                    sums[1,i,j] += weight
                    sums[2,i,j] += weight^2
                    sums[3,i,j] += x
                    sums[4,i,j] += y
                    sums[5,i,j] += x^2
                    sums[6,i,j] += x*y
                    sums[7,i,j] += y^2
                    sums[8,i,j] = max(sums[8,i,j],y)
                end
            end
        end
        for i in 1:2
            w, tau = OBS[i]
            vals = sum(sums[1:7,i,:], dims=2)
            println(io, join((M,p,beta,w,tau,.0025,96,seed,start,block,
                              vals...,maximum(sums[8,i,:])),','))
        end
        flush(io)
    end
end

function main(args)
    BLAS.set_num_threads(1)
    @assert isempty(args) || args == ["--weighted"]
    tilted = !isempty(args)
    path = joinpath(OUT, tilted ? "trajectory_weighted.csv" : "trajectory_checks.csv")
    open(path*".part", "w") do io
        cols = tilted ? "sw,sw2,x,y,xx,xy,yy,maxy" : "d,d2,d4,maxd,t,tt,affected1,affected3"
        println(io,"M,p,beta,w,tau,dt,order,seed,first,n,"*cols)
        for (M,ip,ib,n) in JOBS
            println("Starting ", (M,ip,ib))
            flush(stdout)
            if tilted
                # At p=.95 one draw supplied 14.5% of the width-2
                # second moment in the first million weighted samples.
                @time weighted(io, M,ip,ib,ip == 95 ? 4_000_000 : 1_000_000)
            else
                @time simulate(io, M,ip,ib,n)
            end
        end
    end
    Base.Filesystem.rename(path*".part", path)
end

if abspath(PROGRAM_FILE) == @__FILE__
    main(ARGS)
end
end
