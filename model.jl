module BeeModel

using Random
export Parameters, Brood, Gamma, reproduction_signals, dispersal_signals, simulate

"""Model parameters; theta_RI and Theta_RI distinguish ordinary and resistant females."""
Base.@kwdef struct Parameters
    alpha::Float64 = 0.0
    beta::Float64 = 0.0
    gamma::Float64 = 0.0
    delta::Float64 = 1.0
    theta_DP::Float64 = 5.8
    theta_RI::Float64 = 1.0
    Theta_RI::Float64 = 1.0
    eta::Float64 = 30.0
    lambda::Float64 = 1.0
    b::Float64 = 0.5
end

Base.@kwdef struct Brood
    n_stages::Int = 150
    development_time::Float64 = 30.0
    larval_stages::UnitRange{Int} = 25:100
end

"""Sigmoid response Gamma, or the hard threshold used for Figure 3."""
@inline function Gamma(sigma, theta, eta=30.0; response=:sigmoid)
    response == :step && return Float64(sigma >= theta)
    response == :sigmoid || throw(ArgumentError("response must be :sigmoid or :step"))
    sigma <= 0 && return 0.0
    return 1 / (1 + exp(eta * (theta - sigma)))
end

"""Reproductive-inhibition stimuli for residents and a newly emerging female."""
@inline function reproduction_signals(R, N, L, p::Parameters)
    sigma_RI_R = (N > 1 ? p.alpha * (R - 1) / (N - 1) : 0.0) + p.beta * L
    sigma_RI_P = (N > 1 ? p.alpha * R / (N - 1) : 0.0) + p.beta * L
    sigma_RI_new = (N > 0 ? p.alpha * R / N : 0.0) + p.beta * L
    return (R=sigma_RI_R, P=sigma_RI_P, new=sigma_RI_new)
end

"""Dispersal stimuli from nestmates and from reproductive inhibition."""
@inline function dispersal_signals(R, N, p::Parameters)
    sigma = reproduction_signals(R, N, 0, p)
    return (R=p.delta * (N - 1) + p.gamma * sigma.R,
            P=p.delta * (N - 1) + p.gamma * sigma.P,
            new=p.delta * N + p.gamma * sigma.new)
end

@inline function switching_rates(x, L, p::Parameters; response=:sigmoid)
    R1, P1, R2, P2 = x
    sigma = reproduction_signals(R1 + R2, sum(x), L, p)
    return (p.lambda * Gamma(sigma.R, p.theta_RI, p.eta; response) * R1,
            p.lambda * Gamma(sigma.R, p.Theta_RI, p.eta; response) * R2,
            p.lambda * (1 - Gamma(sigma.P, p.theta_RI, p.eta; response)) * P1,
            p.lambda * (1 - Gamma(sigma.P, p.Theta_RI, p.eta; response)) * P2)
end

function validate(p, brood, initial, t_max, dt)
    @assert length(initial) == 4 && all(x -> x isa Integer && x >= 0, initial)
    @assert sum(initial) > 0 && isfinite(t_max) && t_max > 0 && isfinite(dt) && dt > 0
    @assert all(x -> isfinite(x) && x >= 0,
                (p.alpha, p.beta, p.gamma, p.delta, p.theta_DP, p.theta_RI, p.Theta_RI, p.b))
    @assert isfinite(p.eta) && p.eta > 0 && isfinite(p.lambda) && p.lambda > 0
    @assert brood.n_stages > 0 && isfinite(brood.development_time) && brood.development_time > 0
    @assert 1 <= first(brood.larval_stages) <= last(brood.larval_stages) <= brood.n_stages
end

function sample_times(t_max, dt)
    times = collect(0.0:dt:t_max)
    times[end] < t_max && push!(times, Float64(t_max))
    return times
end

@inline function choose_event(rng, rates, total)
    u, cumulative = rand(rng) * total, 0.0
    for i in eachindex(rates)
        cumulative += rates[i]
        u < cumulative && return i
    end
    return findlast(>(0), rates)
end

function remove_random!(rng, pool)
    j = rand(rng, eachindex(pool))
    id = pool[j]
    pool[j] = pool[end]
    pop!(pool)
    return id
end

"""
Simulate an open nest by Gillespie sampling. Initial counts are (R1, P1, R2, P2).
Types 1 and 2 have thresholds theta_RI and Theta_RI; offspring have theta_RI.
Returns sampled counts, larvae, total brood, and final egg counts by female.
"""
function simulate(p=Parameters(); initial=(1, 0, 0, 0), brood=Brood(),
                  t_max=100.0, dt=0.5, seed=1, response=:sigmoid)
    validate(p, brood, initial, t_max, dt)
    Gamma(0.0, p.theta_RI, p.eta; response)
    rng = Xoshiro(seed)
    x = collect(initial)
    pools = [Int[] for _ in 1:4]
    eggs = Int[]
    for k in 1:4, _ in 1:x[k]
        push!(eggs, 0)
        push!(pools[k], length(eggs))
    end
    ns = brood.n_stages
    stages = zeros(Int, ns)
    maturation = ns / brood.development_time
    rates = zeros(ns + 12)
    times = sample_times(t_max, dt)
    counts = Matrix{Int}(undef, length(times), 4)
    larvae, total_brood = zeros(Int, length(times)), zeros(Int, length(times))
    t, j = 0.0, 1
    transitions = ((1, 2), (3, 4), (2, 1), (4, 3))
    dispersers = (2, 4, 1, 3)

    while j <= length(times)
        R, N = x[1] + x[3], sum(x)
        L = sum(@view stages[brood.larval_stages])
        sigma_RI = reproduction_signals(R, N, L, p)
        sigma_DP = dispersal_signals(R, N, p)
        join = 1 - Gamma(sigma_DP.new, p.theta_DP, p.eta; response)
        inhibited_new = Gamma(sigma_RI.new, p.theta_RI, p.eta; response)
        for k in 1:ns-1
            rates[k] = maturation * stages[k]
        end
        mature = maturation * stages[ns]
        rates[ns] = mature * join * inhibited_new
        rates[ns+1] = mature * join * (1 - inhibited_new)
        rates[ns+2] = mature * (1 - join)
        rates[ns+3:ns+6] .= switching_rates(x, L, p; response)
        for (k, pool) in enumerate(dispersers)
            sigma = pool in (1, 3) ? sigma_DP.R : sigma_DP.P
            rates[ns+6+k] = p.lambda * Gamma(sigma, p.theta_DP, p.eta; response) * x[pool]
        end
        rates[ns+11], rates[ns+12] = p.b * x[1], p.b * x[3]
        total = sum(rates)
        next_t = total > 0 ? t + randexp(rng) / total : Inf
        while j <= length(times) && times[j] <= min(next_t, t_max)
            counts[j, :] = x
            larvae[j], total_brood[j] = L, sum(stages)
            j += 1
        end
        j > length(times) && break
        event = choose_event(rng, rates, total)
        if event < ns
            stages[event] -= 1
            stages[event+1] += 1
        elseif event <= ns + 2
            stages[ns] -= 1
            if event != ns + 2
                pool = event == ns ? 2 : 1
                push!(eggs, 0)
                push!(pools[pool], length(eggs))
                x[pool] += 1
            end
        elseif event <= ns + 6
            source, target = transitions[event - ns - 2]
            push!(pools[target], remove_random!(rng, pools[source]))
            x[source] -= 1
            x[target] += 1
        elseif event <= ns + 10
            pool = dispersers[event - ns - 6]
            remove_random!(rng, pools[pool])
            x[pool] -= 1
        else
            pool = event == ns + 11 ? 1 : 3
            eggs[rand(rng, pools[pool])] += 1
            stages[1] += 1
        end
        t = next_t
    end
    R, P = counts[:, 1] + counts[:, 3], counts[:, 2] + counts[:, 4]
    return (time=times, counts=counts, R=R, P=P, N=R + P,
            L=larvae, brood=total_brood, eggs=eggs)
end

end
