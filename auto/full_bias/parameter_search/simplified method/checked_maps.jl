include("tagged.jl")
include("sparse_kernel.jl")

function checked_maps(M,p,b,dt)
    @assert M in (2,4,6,7) && 0<b<=.1 && 0<p<1
    cfg=configuration(atom_count=M,alpha=sqrt(p),beta=b,total_time=75.,
                      steps=round(Int,75/dt),detector_dead_time=.15)
    m=prepare(cfg)
    @assert length(m.x0)==(2^M)*(2^M+1)÷2
    return m,0
end

kernel(m,dt) = length(m.x0)<=256 ? dense_kernel(m,dt) : sparse_kernel(m,dt)
