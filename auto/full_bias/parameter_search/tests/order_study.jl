include("../scripts/run.jl")
function ordertest(M,p,b,steps)
    m=model_for(M,p,b,steps)
    orders=(40,64,80,96,112,160)
    models=[Reduced.project(m;order) for order in orders]
    for (label,times) in (("ordinary",fill(2.5,6)),("loss",[2.5,.1,.125,.125,.005,2.,2.5,5.5,11.5]))
        gaps=round.(Int,times.*(steps/75))
        ref=Reduced.conditional(m,gaps)
        for (j,model) in enumerate(models)
            z=Reduced.conditional(model,gaps)
            e=maximum(abs,z[1,:]-ref[1,:])
            f=maximum(abs,z[2,:]./ref[2,:].-1)
            f4=maximum(abs,z[2,1:4]./ref[2,1:4].-1)
            @printf("%d %.4f %.4f %d %s order=%3d max_survival=%.3g max_rate=%.3g rate4=%.3g\n",M,p,b,steps,label,orders[j],e,f,f4)
        end
        flush(stdout)
    end
    for model in models
        buf=workspace(model)
        tab=fasttable(model)
        n=25000
        t=@elapsed for r in 1:n
            onerecord!(buf,model,tab,r,false)
        end
        println("order=",length(model.x0)-1," seconds/M = ",t*1e6/n)
        flush(stdout)
    end
end
ordertest(7,.25,.0999,15000)
