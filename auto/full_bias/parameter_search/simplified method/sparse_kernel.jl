# Multitime correlation tables. All evolution acts on the full packed
# density (or observable). No reduced time-step or jump operator is formed.
using SparseArrays

# T=(1-q)I+qB. Tabulate T^g by the binomial theorem, with g the
# number of unmarked steps. No continuous-time replacement of T^g.
function gap_grid(n,dt,degree)
    q=6dt
    nodes=round.(Int,[n*(1-cospi(i/degree))/2 for i=0:degree])
    @assert all(diff(nodes).>0)
    kmax=min(n,ceil(Int,n*q+12sqrt(n*q)+50))
    weights=zeros(kmax+1,degree+1)
    for (i,g) in enumerate(nodes)
        v=exp(g*log1p(-q))
        weights[1,i]=v
        for k=1:min(g,kmax)
            v*=((g-k+1)*q)/((1-q)*k)
            weights[k+1,i]=v
        end
        @assert abs(sum(view(weights,:,i))-1)<5e-13
        view(weights,:,i) ./= sum(view(weights,:,i))
    end
    # Barycentric interpolation on the actual integer nodes.
    a=[1/prod((x-y)/n for y in nodes if y!=x) for x in nodes]
    W=zeros(length(a),n+1)
    for g=0:n
        i=searchsortedfirst(nodes,g)
        if nodes[i]==g
            W[i,g+1]=1
        else
            @views W[:,g+1].=a./(g.-nodes)
            @views W[:,g+1]./=sum(W[:,g+1])
        end
    end
    (;weights,W,q)
end

# Factor a table along its time indices for storage. The left factor has
# all physical coordinates. Its columns are propagated separately in full
# space. The right factor contains only functions of the elapsed gaps.
function split_table(X,tol)
    f=svd!(X)
    k=count(>(tol),f.S)
    @assert k>0
    f.U[:,1:k].*f.S[1:k]',f.Vt[1:k,:]
end
function curves!(Q,B,v,grid)
    @views begin
        Q[:,1].=v
        for j=2:size(Q,2)
            mul!(Q[:,j],B,Q[:,j-1])
        end
    end
    Q*grid.weights
end

function two_gaps(B,J,v,grid,tol)
    Q=zeros(length(v),size(grid.weights,1))
    first=curves!(Q,B,v,grid)
    U,C=split_table(J*first,tol)
    # Factor the second-gap curves in blocks to avoid one very wide SVD.
    # Keep the tabulated coefficients in the time variables, not states.
    blocks=Matrix{Float64}[]
    coeff=Matrix{Float64}[]
    for j in axes(U,2)
        F=curves!(Q,B,view(U,:,j),grid)
        A,D=split_table(F,tol/10)
        push!(blocks,A)
        push!(coeff,D)
    end
    V,H=split_table(reduce(hcat,blocks),tol)
    D=zeros(size(V,2),size(U,2),size(grid.W,1))
    i=0
    for (j,P) in enumerate(coeff)
        r=size(P,1)
        @views mul!(D[:,j,:],H[:,i+1:i+r],P)
        i+=r
    end
    (;first,U,C=C*grid.W,V,D)
end

struct FullKernel
    f::Float64
    two::Vector{Float64}
    three::Matrix{Float64}
    left::Matrix{Float64}
    right::Matrix{Float64}
    middle::Array{Float64,3}
    left2::Array{Float64,3}
    right2::Array{Float64,3}
    five::Matrix{Float64}
    front::Matrix{Float64}
    back::Matrix{Float64}
    B::SparseMatrixCSC{Float64,Int}
    J::SparseMatrixCSC{Float64,Int}
    W::Matrix{Float64}
    q::Float64
    power::Float64
end

function sparse_kernel(m,dt;degree=100,tol=2e-13,verbose=false)
    x=copy(m.x0)
    t=zeros(length(x)); t[m.diagonal].=1.
    T=m.no_jump+dt*m.jump
    @assert norm(T*x-x)<1e-10 && norm(T'*t-t)<1e-10
    M=m.config.atom_count
    p=m.config.alpha^2
    # Scale bra/ket coordinates reversibly to resolve small high-excitation
    # components. Scale each J by incident power and undo it in density().
    a=clamp(p^(-.5),1.4,3.)
    w=[a^(2M-count_ones(i-1)-count_ones(j-1)) for j=1:2^M for i=1:j]
    grid=gap_grid(m.config.steps,dt,degree)
    B=dropzeros!(Diagonal(w)*((T-I)/grid.q+I)*Diagonal(1 ./ w))
    J=Diagonal(w)*(m.jump/p)*Diagonal(1 ./ w)
    x .*= w; t ./= w
    # Suppress residuals of the initial full steady-state solve, especially
    # for low flux where several consecutive jumps select very small entries.
    for _=1:360
        x=B*x
    end
    x ./= dot(t,x)
    @assert norm(B*x-x)<1e-10
    v=J*x; u=J'*t
    f=dot(t,v)*p
    @assert abs(f-m.reference.intensity)<1e-10
    L=two_gaps(B,J,v,grid,tol)
    R=two_gaps(copy(B'),copy(J'),u,grid,tol)
    W=grid.W
    two=W'*(L.first'*u)
    three=(L.U'*R.first)*W
    # R.U' * T^g * L.U, contracted without propagating a projected map.
    middle=reshape((R.U'*L.V)*reshape(L.D,size(L.V,2),:),size(R.U,2),size(L.U,2),:)
    front=J*L.V; back=J'*R.V
    five=R.V'*front
    verbose && println("time ranks ",(size(L.U,2),size(R.U,2),size(L.V,2),size(R.V,2)))
    middle=reshape(reshape(middle,:,size(W,1))*W,size(R.U,2),size(L.U,2),:)
    FullKernel(f,two,three,L.C,R.C,middle,L.D,R.D,five,front,back,B,J,W,grid.q,p)
end

mutable struct GapBuffers
    a::Vector{Float64}
    b::Vector{Float64}
    left::Vector{Float64}
    right::Vector{Float64}
    tmp::Vector{Float64}
end
function Buffers(K::FullKernel)
    d=size(K.front,1)
    aux=GapBuffers(zeros(size(K.front,2)),zeros(size(K.back,2)),zeros(d),zeros(d),zeros(d))
    Buffers(zeros(Int,32),zeros(Int,32),zeros(Int,32),aux,zeros(d))
end

# Combine the two time indices. Do not store a dense array for every
# possible pair of integer delays.
@inline function contract!(out,D,v,w)
    fill!(out,0.)
    @inbounds for j in eachindex(w)
        c=w[j]
        iszero(c) && continue
        for i in eachindex(v)
            a=v[i]*c
            @simd for k in eachindex(out)
                out[k]+=a*D[k,i,j]
            end
        end
    end
    out
end

# Uncached interior gaps in long sequences use the full sparse matrices.
function advance!(out,B,x,y,g,q)
    z=exp(g*log1p(-q))
    @. out=z*x
    for k=1:g
        mul!(y,B,x)
        x,y=y,x
        z*=((g-k+1)*q)/((1-q)*k)
        @. out+=z*x
        k>g*q && z<1e-18 && break
    end
    out
end

@inline function density(K::FullKernel,t,n,aux,y)
    n==1 && return K.f
    @inbounds begin
        first=t[2]-t[1]
        n==2 && return K.two[first]*K.power^2
        last=t[n]-t[n-1]
        u=view(K.left,:,first)
        if n==3
            return dot(view(K.three,:,last),u)*K.power^3
        end
        v=view(K.right,:,last)
        n==4 && return dot(v,view(K.middle,:,:,t[3]-t[2]),u)*K.power^4
        contract!(aux.a,K.left2,u,view(K.W,:,t[3]-t[2]))
        contract!(aux.b,K.right2,v,view(K.W,:,t[n-1]-t[n-2]))
        n==5 && return dot(aux.b,K.five,aux.a)*K.power^5
        mul!(aux.left,K.front,aux.a)
        mul!(aux.right,K.back,aux.b)
        for i=4:n-2
            advance!(aux.tmp,K.B,aux.left,y,t[i]-t[i-1]-1,K.q)
            i<n-2 && mul!(aux.left,K.J,aux.tmp)
        end
        dot(aux.right,aux.tmp)*K.power^n
    end
end
