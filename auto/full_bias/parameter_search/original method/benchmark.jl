include("trajectories.jl")
using .Trajectories: setup, batch, atomicwrite, OUT, DT, STEPS
using LinearAlgebra, Printf

function main()
    BLAS.set_num_threads(1)
    mkpath(OUT)
    rows = ["M,p,beta,dt,steps,threads,n,setup_seconds,seconds,records_per_second,peak_rss_bytes"]
    threads = Threads.nthreads()
    # Compile preparation and measurement outside the timing window.
    batch(setup(2,45,10;seed=2^60),1,threads)
    for (i,(m,ip)) in enumerate(((2,45),(4,45),(6,45),(6,5)))
        seed = 2^60 + (i<<40)
        t = @elapsed job = setup(m,ip,10;seed,offset=2^39)
        warm = @elapsed batch(job,1,threads)
        n = threads*clamp(ceil(Int,3/max(warm,1e-5)),2,1000)
        elapsed = @elapsed result = batch(job,threads+1,n)
        @assert all(h->sum(values(h))==n,result)
        push!(rows,join((m,ip/100,.10,DT,STEPS,threads,n,t,elapsed,n/elapsed,Sys.maxrss()),','))
        atomicwrite(joinpath(OUT,"benchmark.csv")) do io
            foreach(row->println(io,row),rows)
        end
        println(last(rows))
        flush(stdout)
    end
end
main()
