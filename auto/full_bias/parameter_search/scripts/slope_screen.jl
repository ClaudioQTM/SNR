# Independent approximation to help guide the direct trajectory allocations.
# Use the finite-duration derivative at zero dead time, never for acceptance.
include("../../bias_mechanism/slope.jl")
function btest(row)
    # Keep the four-atom comparison on the original coarse design.
    p,b=parse.(Float64,row[2:3])
    b in (.08,.09,.095,.099) && p in (.005,.01,.02,.03,.04,.05,.06,.08,.10,.125,.15,.2,.25,.3,.4,.5)
end
function main()
    dir=joinpath(dirname(@__DIR__), "results")
    dest=joinpath(dir,"slopes.csv")
    saved=Dict{String,String}()
    if isfile(dest)
        for row in readlines(dest)[2:end]
            saved[join(split(row,',')[1:4],",")]=row
        end
    end
    open(dest*".part","w") do io
        println(io,"M,p,beta,w,first_order_bsr")
        for line in readlines(joinpath(dir,"signals.csv"))[2:end]
            row=split(line,',')
            m=parse(Int,row[1])
            (m==2 || (m==4 && btest(row))) || continue
            key=join(row[1:4],",")
            if haskey(saved,key)
                println(io,saved[key])
                continue
            end
            p,b,w,_,s=parse.(Float64,row[2:6])
            cfg=configuration(atom_count=m,alpha=sqrt(p),beta=b,steps=15000,bin_width=w)
            z=slope(prepare(cfg),w)
            println(io,key,",",.15*z.dplug/abs(s))
        end
    end
    Base.Filesystem.rename(dest*".part",dest)
end
main()
