# Monte Carlo over marked emission times. The unconditional propagator sums
# all unmarked jump/no-jump trajectories, including clicks on dead arms.
include("../../g3c_SNR_full_bias_optimized.jl")
using .FullBias, LinearAlgebra, Random, Statistics, Printf, SHA
BLAS.set_num_threads(1)

function dense_kernel(m,dt)
    length(m.x0)<=256 || error("Use the sparse kernel for large chains")
    T=Matrix(m.no_jump+dt*m.jump)
    J=Matrix(m.jump)
    x=m.x0
    t=zeros(length(x)); t[m.diagonal].=1.
    f=dot(t,J*x)
    @assert norm(T*x-x)<1e-10 && norm(T'*t-t)<1e-10
    # front[:,g] includes two marked emissions separated by g steps.
    # back[:,g] closes the last gap. Unobserved steps number g-1.
    n=m.config.steps
    front=zeros(length(x),n); back=similar(front)
    y=J*x; z=J'*t
    first=copy(y)
    two=zeros(n)
    tmp=similar(x)
    for i=1:n
        two[i]=dot(z,first)
        mul!(view(front,:,i),J,y)
        back[:,i].=z
        mul!(tmp,T,y); y,tmp=tmp,y
        mul!(tmp,T',z); z,tmp=tmp,z
    end
    function digits(A)
        v=[Matrix{Float64}(I,size(A))]
        for i=1:31
            push!(v,last(v)*A)
        end
        v
    end
    low=[J*A for A in digits(T)]
    mid=digits(T^32); high=digits(T^1024)
    (;front,back,two,low,mid,high,f)
end

# Strictly ordered, distinct emission steps. J is a rate, not a probability.
@inline function density(K,t,n,x,y)
    @inbounds begin
        n==1 && return K.f
        gap=t[2]-t[1]
        n==2 && return K.two[gap]
        a=view(K.front,:,gap)
        z=view(K.back,:,t[n]-t[n-1])
        n==3 && return dot(z,a)
        copyto!(x,a)
        for i=3:n-1
            j=t[i]-t[i-1]-1
            h=j>>10; m=(j>>5)&31
            if h>0
                mul!(y,K.high[h+1],x); x,y=y,x
            end
            if m>0
                mul!(y,K.mid[m+1],x); x,y=y,x
            end
            mul!(y,K.low[(j&31)+1],x); x,y=y,x
        end
        dot(z,x)
    end
end

mutable struct Buffers{X}
    t::Vector{Int}
    chain::Vector{Int}
    offsets::Vector{Int}
    x::X
    y::Vector{Float64}
end
Buffers(K)=Buffers(zeros(Int,32),zeros(Int,32),zeros(Int,32),zeros(size(K.front,1)),zeros(size(K.front,1)))

# All times within an arm chain decrease by 1..d. For two chains
# on one arm, stop the later expansion at the earlier click's recovery.
@inline function legal(k,s,a,extent,d)
    for i=1:k
        s[i]>extent[i] || return false
        for j=1:i-1
            if a[i]==a[j]
                (s[i]-extent[i]>s[j]+d || s[j]-extent[j]>s[i]+d) || return false
            end
        end
    end
    true
end

# Physical model forbids simultaneous clicks. Independent arms allow them.
# Integrate each potential cross-arm tie by fixing the later chain's tag
# conditional on the other tags; count ties only at their first occurrence.
@inline function ties(buf,n,k,g,s,a,extent,c)
    C=buf.chain; O=buf.offsets
    v=0.
    @inbounds for j=2:n
        b=C[j]
        for i=1:j-1
            m=C[i]
            a[b]==a[m] && continue
            t=s[m]-O[i]+O[j]
            1<=t<=c.N || continue
            b<=g && (t-1)÷c.W != (s[1]-1)÷c.W && continue
            h=Base.setindex(s,t,b)
            legal(k,h,a,extent,c.d) || continue
            first=true
            for l=2:j, r=1:l-1
                l==j && r>=i && continue
                if h[C[l]]-O[l]==h[C[r]]-O[r]
                    first=false
                end
            end
            first && (v+=1.0/(b<=g ? c.W : c.N))
        end
    end
    v
end

# Insert times in ascending order. A tie contributes zero physical density.
@inline function physical(K,buf,s,n)
    t=buf.t
    @inbounds for i=1:n
        u=s[buf.chain[i]]-buf.offsets[i]
        j=i
        while j>1 && u<t[j-1]
            t[j]=t[j-1]
            j-=1
        end
        j>1 && u==t[j-1] && return 0.,false
        t[j]=u
    end
    density(K,t,n,buf.x,buf.y),true
end

# Sample one positive total number of predecessor clicks and a uniform
# weak composition across tags, with exact inverse probability weights.
@inline function predecessors(rng,K,buf,c,k)
    a=(1,2,3)
    x=rand(rng,1:c.N)
    start=(x-1)÷c.W*c.W
    s=(x,start+rand(rng,1:c.W),start+rand(rng,1:c.W))
    ratio=.14
    l=1
    while rand(rng)<ratio
        l+=1
    end
    n=k+l
    if n>length(buf.t)
        resize!(buf.t,n); resize!(buf.chain,n); resize!(buf.offsets,n)
    end
    # Stars and bars: choose k-1 distinct separator positions.
    h=k==1 ? l+1 : rand(rng,1:n-1)
    j=n
    if k==3
        j=rand(rng,1:n-2); j+=(j>=h)
        h,j=minmax(h,j)
    end
    sizes=(h,j-h,n-j)
    extent=(0,0,0)
    b=0
    @inbounds for i=1:k
        o=0
        for u=1:sizes[i]
            u>1 && (o+=rand(rng,1:c.d))
            b+=1; buf.chain[b]=i; buf.offsets[b]=o
        end
        extent=Base.setindex(extent,o,i)
    end
    v=0.
    if legal(k,s,a,extent,c.d)
        p,ok=physical(K,buf,s,n)
        ok && (v=p-K.f^n)
    end
    v-=K.f^n*ties(buf,n,k,k,s,a,extent,c)
    choices=k==3 ? (l+2)*(l+1)÷2 : k==2 ? l+1 : 1
    sign=isodd(l) ? 1. : -1.
    v*sign*choices*(c.d*c.dt/3)^l/((1-ratio)*ratio^(l-1))
end

# Exact ideal moments for the discrete stationary process. Distinct marked
# steps have multiplicity k!; W-span counts placements in one complete bin.
function ideal_moments(K,W)
    buf=Buffers(K)
    pair=triple=0.
    for g in 1:W-1
        pair+=(W-g)*density(K,(1,g+1),2,buf.x,buf.y)
        for h in 1:W-g-1
            triple+=(W-g-h)*density(K,(1,g+1,g+h+1),3,buf.x,buf.y)
        end
    end
    (K.f,2pair/W^2,6triple/W^3)
end

# Single-arm renewal reference. Distinct arms of this auxiliary process
# are independent, so their joint counts factorize inside each bin.
function settings(K,w,dt;bins=75÷w,d=round(Int,.15/dt))
    W=round(Int,w/dt); N=bins*W
    @assert d>=0 && W*dt≈w && bins>=1
    f=K.f
    r=zeros(N)
    busy=0.
    for t in 1:N
        r[t]=(f*dt/3)*(1-busy)
        busy+=r[t]
        t>d && (busy-=r[t-d])
    end
    arm=3 .* vec(sum(reshape(r,W,bins),dims=1)) ./ w
    base=ntuple(k->f^k-mean(x->x^k,arm),3)
    (;base,N,W,d,dt,ideal=ideal_moments(K,W))
end

# Each independent draw estimates losses in (I,G2,G3), in that order.
@inline function sample(rng,K,buf,c)
    c.d==0 && return (0.,0.,0.)
    ntuple(k->c.base[k]+predecessors(rng,K,buf,c,k),3)
end

# C(ideal)-C(ideal-loss). Factor differences of products and cubes
# to avoid subtracting two large, nearly equal disconnected terms.
connected((i,p,t))=t-3p*i+2i^3
function components((i,p,t),(di,dp,dt))
    j=i-di
    (dt,-3*(p*di+j*dp),2di*(i*i+i*j+j*j))
end
bias(z,h)=sum(components(z,h))
