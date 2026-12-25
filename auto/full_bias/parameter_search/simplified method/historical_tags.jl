# Legacy finite-record products for the archived projection sensitivity studies only.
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
@inline function old_predecessors(rng,K,buf,c,code)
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
        h=old_predecessors(rng,K,buf,c,i)
        if i==2 || i==3 || i==5
            h+=blocked(rng,K,buf,c,i)
        end
        j=i==1 ? 1 : i==2 || i==4 ? 2 : 3
        v=Base.setindex(v,v[j]+c.coef[i]*h,j)
    end
    v
end
