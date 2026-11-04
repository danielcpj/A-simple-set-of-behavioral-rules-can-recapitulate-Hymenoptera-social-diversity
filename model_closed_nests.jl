module ClosedNestModel

using Random
include(joinpath(@__DIR__, "model.jl"))
using .BeeModel: Parameters, Brood, Gamma, reproduction_signals, switching_rates,
                validate, sample_times, choose_event, remove_random!
export Parameters, Brood, simulate, adult_rates, simulate_adults

"""Adults whose current stimulus reaches their reproductive-inhibition threshold."""
function inhibited_count(x, L, p)
    sigma = reproduction_signals(x[1] + x[3], sum(x), L, p)
    return x[1] * (sigma.R >= p.theta_RI) + x[2] * (sigma.P >= p.theta_RI) +
           x[3] * (sigma.R >= p.Theta_RI) + x[4] * (sigma.P >= p.Theta_RI)
end

"""Closed nest; track_eggs records individual output without changing the trajectory."""
function simulate(p=Parameters(); initial=(9, 0, 1, 0), brood=Brood(),
                  t_max=260.0, dt=0.5, seed=1, response=:step, track_eggs=false)
    validate(p, brood, initial, t_max, dt)
    Gamma(0.0, p.theta_RI, p.eta; response)
    rng = Xoshiro(seed)
    x = collect(initial)
    identity_rng = Xoshiro(seed + 800_000_000_000)
    pools = [Int[] for _ in 1:4]
    eggs = Int[]
    if track_eggs
        for k in 1:4, _ in 1:x[k]
            push!(eggs, 0)
            push!(pools[k], length(eggs))
        end
    end
    ns = brood.n_stages
    stages, rates = zeros(Int, ns), zeros(ns + 6)
    maturation = ns / brood.development_time
    times = sample_times(t_max, dt)
    counts = Matrix{Int}(undef, length(times), 4)
    larvae, inhibited = zeros(Int, length(times)), zeros(Int, length(times))
    transitions = ((1, 2), (3, 4), (2, 1), (4, 3))
    t, j = 0.0, 1

    while j <= length(times)
        L = sum(@view stages[brood.larval_stages])
        for k in 1:ns
            rates[k] = maturation * stages[k]
        end
        rates[ns+1:ns+4] .= switching_rates(x, L, p; response)
        rates[ns+5], rates[ns+6] = p.b * x[1], p.b * x[3]
        total = sum(rates)
        next_t = total > 0 ? t + randexp(rng) / total : Inf
        ni = inhibited_count(x, L, p)
        while j <= length(times) && times[j] <= min(next_t, t_max)
            counts[j, :] = x
            larvae[j], inhibited[j] = L, ni
            j += 1
        end
        j > length(times) && break
        event = choose_event(rng, rates, total)
        if event <= ns
            stages[event] -= 1
            event < ns && (stages[event+1] += 1)
        elseif event <= ns + 4
            source, target = transitions[event - ns]
            if track_eggs
                push!(pools[target], remove_random!(identity_rng, pools[source]))
            end
            x[source] -= 1
            x[target] += 1
        else
            stages[1] += 1
            if track_eggs
                pool = event == ns + 5 ? 1 : 3
                eggs[rand(identity_rng, pools[pool])] += 1
            end
        end
        t = next_t
    end
    R, P = counts[:, 1] + counts[:, 3], counts[:, 2] + counts[:, 4]
    return (time=times, counts=counts, R=R, P=P, N=R + P, L=larvae,
            n_inhibited=inhibited, eggs=eggs)
end

"""Adult switching rates at beta=0 for N-1 ordinary females and one focal female."""
function adult_rates(p=Parameters(); N=6)
    @assert N >= 2 && p.beta == 0
    validate(p, Brood(), (0, N - 1, 0, 1), 1.0, 1.0)
    rates = Vector{NTuple{4,Float64}}(undef, 2N)
    for R2 in 0:1, R1 in 0:N-1
        rates[R1 + 1 + N * R2] = switching_rates((R1, N - 1 - R1, R2, 1 - R2), 0, p)
    end
    return rates
end

function poisson_count(rng, exposure)
    count, t = 0, randexp(rng)
    while t <= exposure
        count += 1
        t += randexp(rng)
    end
    return count
end

function choose_ordinary(rng, roles, reproductive, count)
    k = rand(rng, 1:count)
    for i in 1:length(roles)-1
        if roles[i] == reproductive
            k -= 1
            k == 0 && return i
        end
    end
    error("Individual roles disagree with population counts")
end

"""
Exact adult process at beta=0, starting with all females non-reproductive.
Weight observations by holding times; sample eggs conditional on reproductive residence.
"""
function simulate_adults(rates; N=6, b=0.5, burn=50.0, window=500.0, seed=1, eggs=true)
    @assert N >= 2 && length(rates) == 2N && b >= 0 && burn >= 0 && window > 0
    rng = Xoshiro(seed)
    roles, entered, residence = falses(N), zeros(N), zeros(N)
    R1, R2, t = 0, 0, 0.0
    stop, integral_R, integral_focal = burn + window, 0.0, 0.0
    n_entries, n_exits = 0, 0
    while t < stop
        q = rates[R1 + 1 + N * R2]
        total = sum(q)
        event_time = total > 0 ? t + randexp(rng) / total : Inf
        duration = max(0.0, min(event_time, stop) - max(t, burn))
        integral_R += duration * (R1 + R2)
        integral_focal += duration * R2
        event_time >= stop && break
        event = choose_event(rng, q, total)
        if event_time >= burn
            event <= 2 ? (n_exits += 1) : (n_entries += 1)
        end
        if eggs
            id = event == 1 ? choose_ordinary(rng, roles, true, R1) :
                 event == 3 ? choose_ordinary(rng, roles, false, N - 1 - R1) : N
            if event <= 2
                residence[id] += max(0.0, event_time - max(entered[id], burn))
                roles[id] = false
            else
                entered[id], roles[id] = event_time, true
            end
        end
        R1 += event == 1 ? -1 : event == 3 ? 1 : 0
        R2 += event == 2 ? -1 : event == 4 ? 1 : 0
        t = event_time
    end
    egg_counts = zeros(Int, N)
    S_max = NaN
    if eggs
        for i in 1:N
            roles[i] && (residence[i] += max(0.0, stop - max(entered[i], burn)))
        end
        egg_rng = Xoshiro(seed + 800_000_000_000)
        egg_counts .= [poisson_count(egg_rng, b * r) for r in residence]
        sum(egg_counts) > 0 && (S_max = maximum(egg_counts) / sum(egg_counts))
    end
    return (mean_R=integral_R / window, prob_focal=integral_focal / window,
            switch_rate=(n_entries + n_exits) / window, S_max=S_max, eggs=egg_counts)
end

end
