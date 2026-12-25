# Discrete inverse survival sampling. All times are in units of 1/Gamma_tot.
using LinearAlgebra, Random, Statistics, Printf, SHA, Dates
include("../../bias_mechanism/records.jl")
const OUT = joinpath(dirname(@__DIR__), "results")
const OBS = ((2,0.15),(3,0.15),(2,0.25),(3,0.25))

function model_for(M,p,beta,steps)
    @assert steps in (15000,30000) && 0 < beta < .1 && p>0
    prepare(configuration(atom_count=M,alpha=sqrt(p),beta=beta,total_time=75.,
        steps=steps, bin_width=2., detector_dead_time=.15))
end

# Cache the first event and base-32 powers for ordinary trajectories.
function fasttable(m)
    tab=survival_table(m)
    steps=m.config.steps
    # Tabulate the first-hit posterior and the first-hit survival function.
    firstx=similar(tab.Q)
    s=Vector{Float64}(undef,steps+1)
    x=copy(m.x0)
    y=similar(x)
    s[1]=1.
    for k in 1:steps
        q=view(firstx,:,k)
        mul!(q,m.jump,x)
        mass=sum(view(q,m.diagonal))
        mass>0 || error("first jump has nonpositive probability")
        q ./= mass
        mul!(y,m.no_jump,x)
        x,y=y,x
        s[k+1]=sum(view(x,m.diagonal))
    end
    @assert issorted(s;rev=true)
    # k<32768. Write A^k in base 32 and combine J with the last factor.
    function blocks(base)
        a=[Matrix{Float64}(I,size(base))]
        for i in 1:31
            push!(a,last(a)*base)
        end
        a
    end
    low=[m.jump*v for v in blocks(tab.powers[1])]
    mid=blocks(tab.powers[6])
    high=blocks(tab.powers[11])
    return (;tab.Q,firstx,s,low,mid,high)
end

# The likelihood ratio belongs to an entire trajectory, including its last,
# right-censored waiting time. The splitters keep their usual law. For pilots,
# tilt up to three post-emission gaps and marginalize the random start.
function path!(events, ratios, m, table, seed, tilt, x, y)
    empty!(events)
    rng=Xoshiro(seed)
    steps=m.config.steps
    left=steps
    nstart=max(1,round(Int,75*m.reference.intensity))
    start=tilt && rand(rng) < .75 ? rand(rng,1:nstart) : typemax(Int)÷2
    tilt && fill!(view(ratios,1:nstart+2),1.)
    copyto!(x,m.x0)
    Q=table.Q
    if hasproperty(table,:firstx)
        @assert !tilt
        u=rand(rng)
        u<=last(table.s) && return 1.
        k=searchsortedlast(table.s,u; rev=true)
        push!(events,k)
        left-=k
        copyto!(x,view(table.firstx,:,k))
    end
    while left>0
        u=rand(rng)
        j=length(events)
        if tilt && 1<=j<=nstart+2
            a = min(left,steps÷500)  # 0.15
            b = min(left,steps÷25)   # 3
            Fa=1-dot(x,view(Q,:,a+1))
            Fb=1-dot(x,view(Q,:,b+1))
            0 < Fa <= Fb+1e-12 && Fb <= 1+1e-12 || error("bad conditional CDF: $Fa $Fb")
            if start<=j<start+3
                t=rand(rng)
                u = t < .3 ? 1-u*Fa : t < .6 ? 1-u*Fb : u
            end
            # If no event happens by the record end, only the 0.4 component remains.
            ratios[j]=.4 + (u>1-Fa ? .3/Fa : 0.) + (u>1-Fb ? .3/Fb : 0.)
        end
        u <= dot(x,view(Q,:,left+1)) && break
        lo,hi = 0,left
        while hi-lo>1
            mid=(hi+lo)÷2
            if dot(x,view(Q,:,mid+1)) < u
                hi=mid
            else
                lo=mid
            end
        end
        left-=hi
        push!(events,steps-left)
        left==0 && break
        if hasproperty(table,:firstx)
            hi5=lo>>10
            mid5=(lo>>5)&31
            if hi5!=0
                mul!(y,table.high[hi5+1],x)
                x,y=y,x
            end
            if mid5!=0
                mul!(y,table.mid[mid5+1],x)
                x,y=y,x
            end
            mul!(y,table.low[(lo&31)+1],x)
        else
            k=lo
            while k>0
                mul!(y,table.powers[trailing_zeros(k)+1],x)
                x,y=y,x
                k &= k-1
            end
            mul!(y,m.jump,x)
        end
        mass=sum(view(y,m.diagonal))
        mass>0 && isfinite(mass) || error("invalid jump probability")
        y ./= mass
        x,y=y,x
    end
    tilt || return 1.
    h=0.
    for k in 1:nstart
        h+=ratios[k]*ratios[k+1]*ratios[k+2]
    end
    return inv(.25+.75*h/nstart)
end

# For each click in a bin, add the number of other arms' earlier singles
# and their product. This counts each cross-arm pair/triple once.
@inline function addclick(c,a)
    i=mod1(a+1,3)
    j=mod1(a+2,3)
    return Base.setindex(c,c[a]+1,a),c[i]+c[j],c[i]*c[j]
end
function counts(hits,arms,steps,w,dead)
    bins=75÷w
    ws=steps÷75*w
    z=(0,0,0)
    prev=z
    ni=pi=ti=nd=pd=td=bin=0
    c=d=z
    for i in eachindex(hits)
        k=hits[i]
        b=cld(k,ws)
        b>bins && break
        if b!=bin
            bin=b
            c=d=z
        end
        a=arms[i]
        c,dp,dt=addclick(c,a)
        ni+=1; pi+=dp; ti+=dt
        if prev[a]==0 || k-prev[a]>dead
            prev=Base.setindex(prev,k,a)
            d,dp,dt=addclick(d,a)
            nd+=1; pd+=dp; td+=dt
        end
    end
    L=bins*w
    terms=(27*(ti-td)/(L*w^2), -9*(pi*ni-pd*nd)/(L^2*w),2*(ni^3-nd^3)/L^3)
    return (; terms, D=sum(terms), lost=(ni-nd,pi-pd,ti-td), ideal=ti)
end

function observe(events,steps,seed,arms)
    rng=Xoshiro(seed)
    resize!(arms,length(events))
    for i in eachindex(events)
        arms[i]=FullBias.Sim.select_branch(rng,(1/3,1/3,1/3))
    end
    return map(OBS) do (w,tau)
        counts(events,arms,steps,w,round(Int,tau*steps/75))
    end
end

# Sufficient statistics for ordinary/weighted estimates and a matched dt contrast.
# E_q[w D^2] predicts the ordinary per-record second moment. E_q[(w D)^2]
# instead characterizes the sampling error of the weighted pilot itself.
const FIELDS=(:n,:sw,:sw2,:hits,:ideal3,:lost1,:lost2,:lost3,:affected1,:affected2,:affected3,
    :prob3,:d,:d2,:direct2,:d4,:t,:pair,:cube,:tt,:pp,:cc,:tp,:tc,:pc,:shift,:shift2,:nshift)
struct Accum
    v::NTuple{length(FIELDS),Float64}
    maxd::Float64
end
Accum()=Accum(ntuple(i->0.,length(FIELDS)),0.)
Base.:+(a::Accum,b::Accum)=Accum(a.v .+ b.v,max(a.maxd,b.maxd))
function add!(acc,offset,obs,wt,nhits,coarse=obs)
    for j in 1:4
        o=obs[j]
        t,p,c=wt .* o.terms
        v=wt*o.D
        shift=v-wt*coarse[j].D
        a,b,f=o.lost
        row=(1.,wt,wt^2,wt*nhits,wt*o.ideal,wt*a,wt*b,wt*f,
             Float64(a>0),Float64(b>0),Float64(f>0),wt*(f>0),v,v^2,wt*o.D^2,v^4,
             t,p,c,t*t,p*p,c*c,t*p,t*c,p*c,shift,shift^2,Float64(shift!=0))
        acc[offset+j]=acc[offset+j]+Accum(row,abs(v))
    end
end
function workspace(m)
    (;events=Int[],arms=Int[],ratios=zeros(max(1,round(Int,75*m.reference.intensity))+2),
      x=copy(m.x0),y=similar(m.x0))
end
function onerecord!(buf,m,tab,seed,tilt)
    wt=path!(buf.events,buf.ratios,m,tab,seed,tilt,buf.x,buf.y)
    obs=observe(buf.events,m.config.steps,seed+1_000_000_000_000,buf.arms)
    return obs,wt,length(buf.events)
end
function batch(models,tables,seed,span,tilt)
    @assert !(tilt && length(models)>1)
    k=min(Threads.nthreads(),length(span))
    sums=[fill(Accum(),4length(models)) for _ in 1:k]
    Threads.@threads :static for j in 1:k
        acc=sums[j]
        buf=map(workspace,models)
        for r in first(span)+j-1:k:last(span)
            coarse,wt,n=onerecord!(buf[1],models[1],tables[1],seed+r,tilt)
            add!(acc,0,coarse,wt,n)
            if length(models)==2
                fine,wf,nf=onerecord!(buf[2],models[2],tables[2],seed+r,false)
                add!(acc,4,fine,wf,nf,coarse)
            end
        end
    end
    return reduce(+,sums)
end
