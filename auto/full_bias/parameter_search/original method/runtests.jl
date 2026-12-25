using Test, Statistics
include("run.jl")
using .Trajectories: FullBias, record
BLAS.set_num_threads(1)

@testset "Independent count reconstruction and pooled connected estimator" begin
    @test length(unique(base_seed(k...) for k in GRID)) == length(GRID) == 300
    @test minimum(diff(sort([base_seed(k...) for k in GRID])))==2STRIDE
    @test_throws ErrorException base_seed(7,45,10)
    for m in ATOMS
        n = m==2 ? 24 : m==4 ? 4 : 1
        job = setup(m,95,10;seed=1234,offset=n)
        firstrecord = record(job,1)
        h = batch(job,1,n)
        @test h == batch(job,1,n;threads=1)
        for (i,cfg) in enumerate(job.configs)
            @test cfg.total_time/cfg.steps==.005
            model = (; job.model..., config=cfg)
            records = [FullBias.simulate_trajectory(model,r;records=true) for r in 1:n]
            x = first(records)
            @test firstrecord[i]==Pooled.observe(x)
            @test x.zero_dead_time.number_of_bins == (i==1 ? 37 : 25)
            @test x.zero_dead_time.discarded_time == (i==1 ? 1. : 0.)
            if i==1
                hits,_ = FullBias.propagate(model,1)
                @test hits==findall(x.emission_record)
                y = FullBias.route(hits,job.configs[2],1,true)
                @test y[2]==x.branch_record && y[3]==x.branch_record_zero_dead_time
            end
            function connected(branch)
                counts = [FullBias.three_photon_coincidence_counter(getproperty(r,branch),cfg)
                          for r in records]
                intensity = mean(r.intensity_apparent for r in counts)
                mean(r.G3_apparent for r in counts) - 3*mean(r.G2_apparent for r in counts)*intensity +
                    2*intensity^3
            end
            ideal = connected(:branch_record_zero_dead_time)
            dead = connected(:branch_record)
            s = Pooled.summarize(h[i],75,i+1)
            @test s.ideal ≈ ideal atol=1e-13
            @test s.dead ≈ dead atol=1e-13
            @test s.bias ≈ ideal-dead atol=1e-13
            if m==2
                old = mean(FullBias.connected_G3(r.zero_dead_time) -
                           FullBias.connected_G3(r.configured_dead_time) for r in records)
                @test !isapprox(s.bias,old;atol=1e-9)
                @test 0 < s.bias_se < hypot(s.ideal_se,s.dead_se)
            elseif n==1
                @test isnan(s.bias_se) && !Pooled.passed(s,LIMITS)
            end
        end
    end
end

@testset "Paired histograms and restart" begin
    key=(2,95,10)
    job=setup(key...)
    full=batch(job,1,160)
    mktempdir() do dir
        path = blockpath(dir,key)
        v="a"^64
        for (start,n) in ((1,40),(41,120))
            point=loadpoint(path,key,v)
            @test point.n==start-1
            s=commit(path,key,v,point,batch(job,start,n;threads=1),n,.5)
            if start==41
                for i in 1:2
                    ref = Pooled.summarize(full[i],75,i+1)
                    @test s[i].bias==ref.bias && s[i].bias_se==ref.bias_se
                    @test s[i].lost2>0 && s[i].lost3>0
                end
            end
        end
        p=loadpoint(path,key,v)
        @test p.n==160 && p.blocks==2 && p.total==full
        saved = readlines(path)
        damaged = copy(saved)
        fields = split(saved[2], ',')
        fields[findfirst(==("influence"),split(HEADER,','))] = "0.001"
        damaged[2] = join(fields, ',')
        write(path,join(damaged,'\n')*"\n")
        @test_throws ErrorException loadpoint(path,key,v;restore=false)
        write(path,join(saved,'\n')*"\n")
        @test_throws ErrorException loadpoint(path,key,"b"^64)
        @test_throws AssertionError loadpoint(path,(2,85,10),v)
        open(io->println(io,"corrupt"),histpath(path,2,1),"a")
        @test_throws ErrorException loadpoint(path,key,v)
    end
end

@testset "Four-hour cutoff, precision and influence" begin
    bad = (;rel=Inf,influence=Inf,second=0.,pairs=0.,triples=0.)
    good = (;bad...,rel=.09,influence=.09)
    slow = (;good...,rel=2.)
    @test decision(good,1.)==:resolved
    @test decision(bad,1.)==:pending
    @test decision(bad,14400.)==:skipped
    @test decision(slow,10.)==:pending
    @test decision(slow,36.)==:pending
    @test decision(slow,37.)==:skipped
    @test decision((;slow...,influence=.11),37.)==:pending
    @test decision((;good...,rel=0.),1.)==:pending
    status = updated((:pending,:pending),(slow,bad),37.)
    @test status == (:skipped,:pending)
    @test !finished((;status))
    @test updated(status,(good,good),40.) == (:skipped,:resolved)
    @test finished((;status=(:resolved,:skipped)))
    @test finished((;status=(:skipped,:skipped)))
end
