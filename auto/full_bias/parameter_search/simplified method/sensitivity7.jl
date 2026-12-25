# Compare the estimated bias itself under two bases and identical draws.
# The alternative uses the original, unpolished steady state throughout.
include("paths.jl")
include("historical_maps.jl")
function compare_basis(p,b,wanted)
    dt=.0025
    m,order=checked_maps(7,p,b,dt)
    full=prepare(m.config)
    alt=Reduced.project(full;rank=352,order=160)
    K=kernel(m,dt)
    H=kernel(alt,dt)
    seed=parse(UInt64,bytes2hex(sha256("basis:7:$p:$b"))[1:15],base=16)
    map(2:3) do w
        A=Buffers(K); B=Buffers(H)
        c=settings(K,w,dt); d=settings(H,w,dt)
        r=Xoshiro(seed); s=Xoshiro(seed)
        x=[sum(sample(r,K,A,c)) for _ in 1:wanted]
        y=[sum(sample(s,H,B,d)) for _ in 1:wanted]
        delta=x-y
        join((7,p,b,w,order,352,160,wanted,seed,mean(x),mean(y),mean(delta),std(delta)/sqrt(wanted)),",")
    end
end
function main()
    file=joinpath(MAP_RESULTS, "sensitivity7.csv")
    open(file,"w") do io
        println(io,"M,p,beta,w,order,alt_rank,alt_order,n,seed,production,alternative,shift,se_shift")
        for (p,b) in ((.05,.09),(.05,.1),(.45,.1))
            for line in compare_basis(p,b,16384)
                println(io,line); println(line)
            end
            flush(io); flush(stdout)
        end
    end
end
if abspath(PROGRAM_FILE)==@__FILE__
    main()
end
