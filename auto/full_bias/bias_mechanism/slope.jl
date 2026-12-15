# First derivative at zero dead time for the stationary continuous-time
# output. The detector model starts ready. Boundary effects enter at O(tau^2).
include("records.jl")

# Bin propagators F_k and V_k are the derivatives with respect to z of
# exp[w(L + z J + y J^2)] and its first y derivative, at z=y=0.
# z marks ordinary ideal emissions. y inserts one coincident ordered pair.
# This is an insertion of a density, not a two-photon jump in the simulation.
function bin_maps(m,w)
    J = Matrix(m.jump)
    L = Matrix(m.no_jump-I)/FullBias.Sim.time_step(m.config) + J
    @assert norm(L*m.x0) < 1e-10
    d = length(m.x0)
    rows(k) = k*d+1:(k+1)*d
    A = zeros(7d,7d)
    for k in 0:6
        A[rows(k),rows(k)] = L
        if k in (1,2,3,5,6)
            A[rows(k),rows(k-1)] = (k%4)*J
        end
        if k>=4
            A[rows(k),rows(k-4)] = J^2
        end
    end
    U = exp(w*A)
    return ntuple(k -> U[rows(k-1),rows(0)],7)
end

function slope(m,w)
    F,F1,F2,F3,V,V1,V2 = bin_maps(m,w)
    bins = floor(Int,m.config.total_time/w)
    time = w*bins
    arm = 1/3
    trv(x) = sum(view(x,m.diagonal))
    flux = trv(F1*m.x0)/w
    pair = trv(F2*m.x0)/w^2
    triple = trv(F3*m.x0)/w^3
    conn = triple-3flux*pair+2flux^3
    @assert flux ≈ m.reference.intensity
    @assert trv(V*m.x0)/w ≈ m.reference.G2
    # Before the pair insertion, accumulate the record count factorial
    # moments and the sum of within-bin ordered pair counts S and its product N*S.
    x = m.x0
    blank() = zero(x)
    x1,x2,x3,s,ns = ntuple(_->blank(),5)
    # The inserted pair can be in any bin b. Count only the remaining photons.
    # Integrate 1,N,(N)_2,S,n_b,(n_b)_2,N*n_b against the insertion.
    a,a1,a2,asum,b,b2,nb = ntuple(_->blank(),7)
    for j in 1:bins
        nb = F*nb+F1*b+V1*x1+(V2+V1)*x
        b2 = F*b2+V2*x
        b = F*b+V1*x
        asum = F*asum+F2*a+V*s+V2*x
        a2 = F*a2+2*(F1*a1)+F2*a+V*x2+2*(V1*x1)+V2*x
        a1 = F*a1+F1*a+V*x1+V1*x
        a = F*a+V*x
        ns = F*ns+F1*s+F2*x1+(F3+2F2)*x
        s = F*s+F2*x
        x3 = F*x3+3*(F1*x2+F2*x1)+F3*x
        x2 = F*x2+2*(F1*x1)+F2*x
        x1 = F*x1+F1*x
        x = F*x
    end
    @assert norm(x-m.x0) < 1e-9
    @assert trv(a)/time ≈ m.reference.G2
    @assert trv(s)/(time*w) ≈ pair
    plugin = triple-3trv(ns)/(time^2*w)+2trv(x3+3x2+x1)/time^3
    # Derivatives of ideal minus registered values, per unit dead time.
    dI = arm*trv(a)/time
    dP = 2arm*trv(b)/(time*w)
    dT = 3arm*trv(b2)/(time*w^2)
    dIP = arm*trv(asum+2nb+6b)/(time^2*w)
    dI3 = arm*trv(3a2+12a1+7a)/time^3
    dpop = dT-3*(flux*dP+pair*dI)+6flux^2*dI
    dplug = dT-3dIP+2dI3
    # Population decomposition. Integrals are over all three bin times.
    # K2(t,s) = G2(t,s)-I^2. For fixed t, integrate K2(t,s) over s.
    # Use powers of the same generator via exp of a block matrix for the primitive.
    J = Matrix(m.jump)
    L = Matrix(m.no_jump-I)/FullBias.Sim.time_step(m.config) + J
    d = length(m.x0)
    H = [L J; zeros(d,d) L]
    function primitive(t)
        v = exp(t*H)*[zero(m.x0);m.x0]
        return trv(J*view(v,1:d)) - t*flux^2
    end
    # Gauss-Legendre quadrature for avg_t (avg_s K2(t,s))^2.
    k = 16
    jacobi = SymTridiagonal(zeros(k),[j/sqrt(4j^2-1) for j=1:k-1])
    nodes,vecs = eigen(jacobi)
    k22 = sum(vecs[1,i]^2*((primitive(w*(1+t)/2)+primitive(w*(1-t)/2))/w)^2
              for (i,t) in enumerate(nodes))
    d3 = 3arm*2flux*conn
    d22 = 3arm*2k22
    d4 = dpop-d3-d22
    return (;flux,pair,triple,conn,plugin,dI,dP,dT,dIP,dI3,dpop,dplug,d3,d22,d4)
end

if abspath(PROGRAM_FILE)==@__FILE__
    model = prepare(settings())
    # Null control with the same ideal flux. At beta=0 the transmitted field
    # is coherent, with independent Poisson streams before filtering.
    poisson = prepare(configuration(atom_count=1,beta=0.,alpha=sqrt(model.reference.intensity)))
    for w in (2.,3.)
        y = slope(model,w)
        @assert isapprox(y.triple, w==2 ? 0.027695428185635234 : 0.028175236823053028;rtol=2e-6)
        @show w y
        tau = model.config.detector_dead_time
        @show tau .* (y.dT,-3y.dIP,2y.dI3,y.dplug)
        @show tau .* (y.d3,y.d22,y.d4,y.dpop)
        @assert abs(y.dT-3y.dIP+2y.dI3-y.dplug)<1e-13
        z = slope(poisson,w)
        time = w*floor(75/w)
        @assert abs(z.conn) < 1e-12 && abs(z.dpop) < 1e-12
        @assert z.plugin ≈ 2z.flux/time^2
        @assert z.dT ≈ z.flux^4
        @assert z.dplug ≈ (14/3)*z.flux^2/time^2
        @show tau .* (z.dT,z.dpop,z.dplug)
    end
end
