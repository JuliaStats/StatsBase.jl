# Compare revisions with the same Julia version and dependencies:
# julia --project=/path/to/checkout /path/to/ordered_sampling.jl
using StatsBase, Random, Statistics

function sampling_batch(f, rng, repetitions)
    start = time_ns()
    for _ in 1:repetitions
        f(rng)
    end
    return (time_ns() - start) / repetitions
end

function benchmark_ordered_sampling(N, k, R)
    population = 1:N
    x = Vector{Int}(undef, k)
    f(rng) = sample!(rng, population, x; replace=false, ordered=true)
    rng = R(314)
    f(rng) # compile before measuring
    first = sampling_batch(f, rng, 1)
    repetitions = clamp(floor(Int, 3e6 / max(first, 1)), 1, 10000)
    sampling_batch(f, rng, repetitions) # warm up the batch
    elapsed = median([sampling_batch(f, rng, repetitions) for _ in 1:5])
    allocated = @allocated f(rng)
    @assert issorted(x) && allunique(x) && all(in(population), x)
    return elapsed, allocated
end

cases = ((10, 1), (10, 5), (1000, 8), (1000, 500), (10000, 10000),
         (1_000_000, 31), (2047, 32), (2048, 32),
         (1_000_000, 1000), (100_000_000, 1000),
         (10_000_000, 10000), (100_000_000, 10000))

println("# Julia ", VERSION, "; StatsBase: ", pathof(StatsBase))
println("rng\tpopulation\tsample\tns_per_call\tallocated_bytes")
for R in (Xoshiro, MersenneTwister), (N, k) in cases
    elapsed, allocated = benchmark_ordered_sampling(N, k, R)
    println(nameof(R), '\t', N, '\t', k, '\t', round(elapsed; digits=1), '\t', allocated)
end
