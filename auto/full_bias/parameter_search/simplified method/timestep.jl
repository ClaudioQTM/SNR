# Check timestep sensitivity with matched random streams, independently
# of the main production blocks. Also compare to the earlier benchmark.
include("run.jl")
function compare(M,p,b,n)
    fine=kernel(first(checked_maps(M,p,b,.0025)),.0025)
    coarse=kernel(first(checked_maps(M,p,b,.005)),.005)
    lines=Vector{String}(undef,2)
    Threads.@threads for w=2:3
        a=settings(fine,w,.0025); b0=settings(coarse,w,.005)
        A=Buffers(fine); B=Buffers(coarse)
        seed=parse(UInt64,bytes2hex(sha256("resolution:$M:$p:$b"))[1:15],base=16)
        # Re-seed each pair so a branch near a bin boundary cannot desynchronize later draws.
        x=[sample(Xoshiro(seed+i),fine,A,a) for i in 1:n]
        y=[sample(Xoshiro(seed+i),coarse,B,b0) for i in 1:n]
        boot=seedof("$M:$p:$b","resolution")
        u=[bias(a.ideal,t) for t in bootstrap(x,boot)]
        v=[bias(b0.ideal,t) for t in bootstrap(y,boot)]
        h=bias(a.ideal,average(x))
        g=bias(b0.ideal,average(y))
        lines[w-1]=join((M,p,b,w,n,seed,h,std(u),g,std(v),
              h-g,std(u.-v),cor(u,v)),",")
    end
    lines
end
function main()
    mkpath(POOLED)
    check_sources(;initialize=true)
    dest=joinpath(POOLED, "full_timestep.csv")
    header="M,p,beta,w,n,seed,fine,se_fine,coarse,se_coarse,shift,se_shift,correlation"
    rows=isfile(dest) ? readlines(dest) : [header]
    @assert first(rows)==header
    for (M,p,b) in ((6,.05,.1),(6,.24,.0999),(4,.24,.0999),(2,.24,.0999),
                    (2,.95,.01),(4,.45,.05),(6,.95,.1),
                    (7,.24,.0999),(7,.05,.1),(7,.45,.05),(7,.95,.01),(7,.95,.1),(7,.45,.1))
        all(w -> any(line -> startswith(line,"$M,$p,$b,$w,"), rows),2:3) && continue
        near_zero = p==.05 || (M==7 && p==.45 && b==.1)
        out=compare(M,p,b,near_zero ? 524288 : 65536)
        append!(rows,out)
        foreach(println,out);flush(stdout)
        open(dest*".tmp","w") do io
            foreach(x->println(io,x),rows)
        end
        Base.Filesystem.rename(dest*".tmp",dest)
    end
end
if abspath(PROGRAM_FILE) == @__FILE__
    main()
end
