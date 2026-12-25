# Integrate the delay triangle independently with Gauss-Legendre nodes,
# including the point near a cancellation where the relative grid change is large.
using LinearAlgebra, Printf
include("../scripts/signals.jl")
const F = SearchSignals.FullBias
BLAS.set_num_threads(1)

function gl_integral(m,ops,width,n)
    L,J,a=ops
    jac=SymTridiagonal(zeros(n),[k/sqrt(4k^2-1) for k in 1:n-1])
    x,V=eigen(jac)
    nodes=(x.+1)./2
    weights=V[1,:].^2
    # v/w and u/v independently in (0,1). The third time lag is v-u.
    v=width.*nodes
    u=nodes*v'
    lag=v'.-u
    times=sort!(unique!(vcat([0.],v,vec(u),vec(lag))))
    index=Dict(t=>i for (i,t) in enumerate(times))
    mu=tr(a*m.rho_ss)
    Iop=vec(a'*a)
    flux=real(m.output_power)
    function advance(G,initial)
        # Use the same generator with irregular time spacing, independently
        # evaluating exp(h G)x by an 18-term forward Taylor expansion.
        result=zeros(ComplexF64,length(initial),length(times))
        y=copy(initial)
        z=similar(initial)
        tmp=similar(initial)
        result[:,1].=y
        normG=opnorm(G,1)
        for k in 2:length(times)
            gap=times[k]-times[k-1]
            sub=max(1,ceil(Int,gap*normG/.5))
            for _ in 1:sub
                copyto!(z,y)
                for j in 1:18
                    mul!(tmp,G,z)
                    @. z=(gap/(sub*j))*tmp
                    y .+= z
                end
            end
            result[:,k].=y
        end
        result
    end
    A=advance(L,J*vec(m.rho_ss))
    lag_op=advance(copy(L'),Iop)
    single=advance(L,vec(a*m.rho_ss))
    g2=real.(vec(Iop'*A))
    f=vec(vec(a')'*single) .- mu^2
    c=vec(vec(a)'*single) .- abs2(mu)
    JA=J*A
    total=0.
    for j in 1:n,i in 1:n
        r,s,t=index[u[i,j]],index[lag[i,j]],index[v[j]]
        g3=real(dot(view(lag_op,:,s),view(JA,:,r)))
        d=g3-flux*(g2[r]+g2[s]+g2[t])+2flux^3-F.gaussian_connected(mu,f,c,r,s,t)
        total+=6*nodes[j]*(1-nodes[j])*weights[i]*weights[j]*d
    end
    return total
end
function main()
    dir=dirname(SearchSignals.CSV)
    ready=readlines(joinpath(dir,"signals.csv"))[2:end]
    open(joinpath(dir,"gauss_check.csv"),"w") do io
        println(io,"M,p,beta,w,S801,GL10,GL16,grid_relative_change,GL_relative_change")
        for (M,p,beta) in [(4,.12,.0999); [(m,.24,.0999) for m in (2,4,6,7)]]
            model=F.Sim.build_model(F.configuration(atom_count=M,alpha=sqrt(p),beta=beta,steps=15000))
            ops=F.qrt_operators(model)
            m=SearchSignals.reference(model,ops)
            for w in (2,3)
                row=only(filter(s->startswith(s,"$M,$p,$beta,$w,"),ready))
                original=parse(Float64,split(row,',')[6])
                a=gl_integral(m,ops,w,10)
                z=gl_integral(m,ops,w,16)
                diff=abs(original/z-1)
                @assert sign(original)==sign(z) && diff<.001
                @assert abs(a/z-1)<1e-5
                println(io,join((M,p,beta,w,original,a,z,diff,abs(a/z-1)),','))
                flush(io)
            end
        end
    end
end
main()
