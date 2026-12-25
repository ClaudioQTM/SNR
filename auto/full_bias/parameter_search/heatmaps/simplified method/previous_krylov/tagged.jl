# Monte Carlo over marked emission times. The unconditional propagator sums
# all unmarked jump/no-jump trajectories, including clicks on dead arms.
include("../../g3c_SNR_full_bias_optimized.jl")
using .FullBias, LinearAlgebra, Random, Statistics, Printf, SHA
include("../src/reduced.jl")
BLAS.set_num_threads(1)

function maps(M,p,b,dt)
    @assert 0<b<=.1 && 0<p<1
    m=prepare(configuration(atom_count=M,alpha=sqrt(p),beta=b,total_time=75.,
                            steps=round(Int,75/dt),detector_dead_time=.15))
    M<6 && return m,0
    for order in (b>=.07 ? (96,64,48,40,32,24,16) : (48,40,32,24,16))
        try
            return Reduced.project(m;order),order
        catch err
            err isa ErrorException && occursin(r"rank|projection|Unstable",err.msg) || rethrow()
        end
    end
    error("No stable projection for $p, $b")
end

function kernel(m,dt)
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

# Control variate: three independent Bernoulli arms of rate f/3. Compute
# their finite-record answer by renewal, including startup and bin edges.
function independent(f,dt,w,d; bins=75÷w)
    L=bins*w; W=round(Int,w/dt); N=bins*W
    a=f*dt/3
    F=zeros(3,N+1)
    for i=1:N
        j=max(1,i-d)
        u,v,z=F[1,j],F[2,j],F[3,j]
        F[1,i+1]=(1-a)*F[1,i]+a*(u+1)
        F[2,i+1]=(1-a)*F[2,i]+a*(v+2u+1)
        F[3,i+1]=(1-a)*F[3,i]+a*(z+3v+3u+1)
    end
    # Store P(click) and E[N through this step * 1(click)].
    r=zeros(N); q=zeros(N); sr=sq=0.
    T=P=b=bn=0.
    u,v,z=F[:,end]
    for i=1:N
        r[i]=a*(1-sr)
        q[i]=r[i]+a*(F[1,i]-sq)
        b+=r[i]; bn+=q[i]+r[i]*F[1,max(1,N-i-d+1)]
        sr+=r[i]; sq+=q[i]
        if i>d
            sr-=r[i-d]; sq-=q[i-d]
        end
        if i%W==0
            T+=b^3
            P+=3*(2bn*b+b^2*u)
            b=bn=0.
        end
    end
    (27T/(L*w^2),-9P/(L^2*w),2*(3z+18v*u+6u^3)/L^3)
end

# k distinct labelled clicks in a factorial monomial. g tags in the first
# bin group, others anywhere. Codes 1:6 = T, P3, C3, P2, C2, C1.
function settings(K,w,dt;bins=75÷w,d=round(Int,.15/dt))
    L=bins*w; W=round(Int,w/dt); N=bins*W
    base=independent(K.f,dt,w,0;bins) .- independent(K.f,dt,w,d;bins)
    (;base,N,W,d,dt,coef=(1.,-3.,2.,-6/L,6/L,2/L^2))
end

mutable struct Buffers
    t::Vector{Int}
    chain::Vector{Int}
    offsets::Vector{Int}
    x::Vector{Float64}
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

# For ideal products forbidden by two close tags on one arm, sample one
# offending pair explicitly, then divide by the number of such pairs.
@inline function blocked(rng,K,buf,c,code)
    k=code==5 ? 2 : 3
    pairs=code==2 ? 2 : k==2 ? 1 : 3
    
    # By symmetry all candidate pairs have the same conditional distribution.
    x=rand(rng,1:c.N); y=x+rand(rng,1:c.d)*ifelse(rand(rng,Bool),1,-1)
    1<=y<=c.N || return 0.
    z=code==2 ? (x-1)÷c.W*c.W+rand(rng,1:c.W) : rand(rng,1:c.N)
    same=code!=2 && rand(rng,1:3)==1
    mult=1
    if k==3 && same
        (x==z || y==z) && return 0.
        mult+=(abs(x-z)<=c.d)+(abs(y-z)<=c.d)
    end
    t=buf.t
    t[1],t[2]=minmax(x,y)
    if k==3
        t[3]=max(t[2],z)
        t[2]=min(t[2],max(t[1],z))
        t[1]=min(t[1],z)
    end
    v=k==3 && (x==z || y==z) ? K.f^k : density(K,t,k,buf.x,buf.y)
    if k==3 && !same
        v-=K.f^k*(code==2 ? (1+((x-1)÷c.W==(y-1)÷c.W))/c.W : 2/c.N)
    end
    (v-K.f^k)*(pairs*2c.d/(3c.N*mult))
end

# Sample one positive total number of predecessor clicks and a uniform
# weak composition across tags, with exact inverse probability weights.
@inline function predecessors(rng,K,buf,c,code)
    k=code<=3 ? 3 : code<=5 ? 2 : 1
    g=code==1 ? 3 : code==2 || code==4 ? 2 : 1
    a=(1,g>=2 ? 2 : rand(rng,1:3),g==3 ? 3 : rand(rng,1:3))
    x=rand(rng,1:c.N)
    start=(x-1)÷c.W*c.W
    s=(x,g>=2 ? start+rand(rng,1:c.W) : rand(rng,1:c.N),
       g==3 ? start+rand(rng,1:c.W) : rand(rng,1:c.N))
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
    v-=K.f^n*ties(buf,n,k,g,s,a,extent,c)
    choices=k==3 ? (l+2)*(l+1)÷2 : k==2 ? l+1 : 1
    sign=isodd(l) ? 1. : -1.
    v*sign*choices*(c.d*c.dt/3)^l/((1-ratio)*ratio^(l-1))
end

@inline function sample(rng,K,buf,c)
    v=c.base
    for i=1:6
        h=predecessors(rng,K,buf,c,i)
        if i==2 || i==3 || i==5
            h+=blocked(rng,K,buf,c,i)
        end
        j=i==1 ? 1 : i==2 || i==4 ? 2 : 3
        v=Base.setindex(v,v[j]+c.coef[i]*h,j)
    end
    v
end
