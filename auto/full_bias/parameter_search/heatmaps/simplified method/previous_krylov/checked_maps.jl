include("tagged.jl")

# At low flux, a tiny steady-state residual can be amplified in the
# biorthogonal coordinates. Polish the full steady state before building
# the basis if the default projection fails the stationarity test.
function checked_maps(M,p,b,dt)
    # At p=.05 the eight-atom map failed stationarity for β=.07,.09,.10.
    # At β=.08 it passed, but refinement improved the burst probe as well.
    if M==8 && p==.05 && b in (.07,.08,.09,.10)
        full=prepare(configuration(atom_count=M,alpha=sqrt(p),beta=b,total_time=75.,
                                  steps=round(Int,75/dt),detector_dead_time=.15))
    else
        m,order=maps(M,p,b,dt)
        M>=7 || return m,order
        norm((m.no_jump+dt*m.jump)*m.x0-m.x0)<1e-10 && return m,order
        full=prepare(m.config)
    end
    L=(full.no_jump-I)/dt+full.jump
    x=copy(full.x0)
    for _ in 1:500
        x .+= 0.1 .* (L*x)
    end
    x ./= sum(x[full.diagonal])
    @assert norm(x-full.x0)<1e-10 && norm(L*x)<norm(L*full.x0)
    refined=Reduced.project((;full...,x0=x);rank=448,order=160)
    @assert norm((refined.no_jump+dt*refined.jump)*refined.x0-refined.x0)<1e-10
    return refined,160
end
