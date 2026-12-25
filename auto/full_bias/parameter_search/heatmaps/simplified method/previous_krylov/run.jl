include("paths.jl")
include("checked_maps.jl")
const DIR=joinpath(MAP_RESULTS, "blocks")
const ATOMS=(2,4,6,7,8)
const HEAD="M,p,beta,w,dt,order,stage,first,n,seed,seconds,d,d2,d4,maxd,triple,triple2,pair,cube"
const VERSION_KEY=bytes2hex(sha256(read(joinpath(@__DIR__,"tagged.jl"))))
function draw(K,c,n,seed)
    buf=Buffers(K)
    rng=Xoshiro(seed)
    d=d2=d4=mx=t=t2=p=z=0.
    for i=1:n
        a,b,e=sample(rng,K,buf,c)
        y=a+b+e
        d+=y; d2+=y*y; d4+=y^4; mx=max(mx,abs(y))
        t+=a; t2+=a*a; p+=b; z+=e
    end
    @assert isfinite(d4) && d2>0
    (d,d2,d4,mx,t,t2,p,z)
end
function stats(rows,stage)
    n=0; s=v=q=t=u=mx=0.
    for row in rows[2:end]
        cols=split(row,',')
        cols[7]==stage || continue
        @assert parse(Int,cols[8])==n+1
        n+=parse(Int,cols[9])
        a,b,c,m,x,y=parse.(Float64,cols[12:17])
        s+=a; v+=b; q+=c; mx=max(mx,m); t+=x; u+=y
    end
    n==0 && return (;n,ok=false,target=65536)
    rel=sqrt(max(0.,(n*v-s*s)/(n-1)))/abs(s)
    ok=0<rel<=.1 && q>0 && u>0 && v^2>=30q && t^2>=30u && mx^2<=.1v
    target=max(16384,ceil(Int,min(1e9,n*(rel/.08)^2)))
    (;n,ok,target)
end
function point(M,p,b,dt=.0025)
    dt==.0025 || error("Use timestep.jl for the paired resolution study")
    M in ATOMS && p in [i/100 for i in 5:10:95] && b in [j/100 for j in 1:10] || error("Expected a heat-map grid point")
    key=join((M,p,b,dt),"_")
    paths=[joinpath(DIR,"$(key)_$w.csv") for w=2:3]
    rows=[isfile(path) ? readlines(path) : [HEAD] for path in paths]
    for (w,r) in zip(2:3,rows)
        @assert first(r)==HEAD
        for line in r[2:end]
            fields=split(line,',')
            @assert length(fields)==19 && parse.(Float64,fields[1:5])==[M,p,b,w,dt]
            stage,k=fields[7:8]
            @assert stage in ("main","pilot")
            @assert parse(UInt64,fields[10])==parse(UInt64,bytes2hex(sha256("map:$VERSION_KEY:$key:$stage:$k"))[1:15],base=16) "Stale or corrupt block"
        end
    end
    all(r->stats(r,"main").ok,rows) && return
    m,order=checked_maps(M,p,b,dt)
    K=kernel(m,dt)
    for (w,path,r) in zip(2:3,paths,rows)
        c=settings(K,w,dt)
        for stage in ("pilot","main")
            while true
                info=stats(r,stage)
                stage=="pilot" && info.n>=65536 && break
                stage=="main" && info.ok && break
                k=info.n+1
                target=info.n==0 && stage=="main" ? stats(r,"pilot").target : info.target
                n=clamp(target-info.n, max(16384,min(info.n,262144)),262144)
                seed=parse(UInt64,bytes2hex(sha256("map:$VERSION_KEY:$key:$stage:$k"))[1:15],base=16)
                sec=@elapsed a=draw(K,c,n,seed)
                push!(r,join((M,p,b,w,dt,order,stage,k,n,seed,sec,a...),","))
                open(path*".tmp","w") do io
                    foreach(x->println(io,x),r)
                end
                Base.Filesystem.rename(path*".tmp",path)
            end
        end
    end
    println(string("Done ",key," ",[stats(r,"main").n for r in rows])); flush(stdout)
end
function main(args)
    mkpath(DIR)
    if !isempty(args)
        for (M,p,b,dt) in Iterators.partition(args,4)
            point(parse(Int,M),parse(Float64,p),parse(Float64,b),parse(Float64,dt))
        end
        return
    end
    jobs=[(M,i/100,j/100) for i in 5:10:95 for j in 10:-1:1 for M in ATOMS]
    start=time()
    done=Threads.Atomic{Int}(0)
    Threads.@threads :greedy for args in jobs
        point(args...)
        n=Threads.atomic_add!(done,1)+1
        if n%10==0
            minutes=(time()-start)*(length(jobs)-n)/(60n)
            @printf("%d/%d settings checked, roughly %.1f minutes remaining at current average\n",n,length(jobs),minutes)
        end
    end
end
if abspath(PROGRAM_FILE)==@__FILE__
    main(ARGS)
end
