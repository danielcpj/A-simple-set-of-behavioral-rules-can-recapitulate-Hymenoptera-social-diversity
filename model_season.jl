module SeasonModel

using Random
export Parameters, Season, Brood, Gamma, availability, season_stimulus, simulate

"""Model parameters, named as in model.jl (one female type; brood feedback is off, beta = 0)."""
Base.@kwdef struct Parameters
    alpha::Float64 = 0.0
    beta::Float64 = 0.0
    gamma::Float64 = 0.0
    delta::Float64 = 1.0
    theta_DP::Float64 = 1.0
    theta_RI::Float64 = 1.0
    eta::Float64 = 30.0
    lambda::Float64 = 1.0
    b::Float64 = 0.5
end

"""Season of length S; availability falls over about 4w days; runs last until S + tail * w."""
Base.@kwdef struct Season
    S::Float64 = 35.0
    w::Float64 = 5.0
    tau::Float64 = 2.0
    tail::Float64 = 10.0
end

Base.@kwdef struct Brood
    n_stages::Int = 150
    development_time::Float64 = 30.0
    larval_stages::UnitRange{Int} = 25:100
end

"""Foraging availability F(t), which drops to one half at t = S."""
availability(t, s::Season) = 1 / (1 + exp((t - s.S) / s.w))

"""Seasonal contribution to the dispersal stimulus, tau * (1 - F(t))."""
season_stimulus(t, s::Season) = s.tau * (1 - availability(t, s))

"""Sigmoid response Gamma, identical to model.jl."""
@inline function Gamma(sigma, theta, eta=30.0)
    sigma <= 0 && return 0.0
    return 1 / (1 + exp(eta * (theta - sigma)))
end

"""Reproductive-inhibition stimuli (beta = 0) for residents and a newly emerging female."""
@inline function reproduction_signals(R, N, p::Parameters)
    sigma_R = N > 1 ? p.alpha * (R - 1) / (N - 1) : 0.0
    sigma_P = N > 1 ? p.alpha * R / (N - 1) : 0.0
    sigma_new = N > 0 ? p.alpha * R / N : 0.0
    return (R=sigma_R, P=sigma_P, new=sigma_new)
end

"""Erlang(k, rate) by the Marsaglia-Tsang gamma sampler (exact for k >= 1)."""
function erlang(rng, k::Int, rate)
    k == 0 && return 0.0
    d = k - 1 / 3
    c = 1 / sqrt(9d)
    while true
        x = randn(rng)
        v = 1 + c * x
        v <= 0 && continue
        v = v^3
        log(rand(rng)) < 0.5 * x^2 + d - d * v + d * log(v) && return d * v / rate
    end
end

function heap_push!(h, x)
    push!(h, x)
    i = length(h)
    while i > 1
        parent = i >> 1
        h[parent] <= x && break
        h[i] = h[parent]
        i = parent
    end
    h[i] = x
    return h
end

function heap_pop!(h)
    top, last = h[1], pop!(h)
    n = length(h)
    if n > 0
        i = 1
        while 2i <= n
            child = 2i
            child < n && h[child+1] < h[child] && (child += 1)
            h[child] >= last && break
            h[i] = h[child]
            i = child
        end
        h[i] = last
    end
    return top
end

function validate(p, season, brood, initial, t_max, dt)
    @assert p.beta == 0 "Brood feedback is not modelled here: beta must be 0"
    @assert length(initial) == 2 && all(x -> x isa Integer && x >= 0, initial) && sum(initial) > 0
    @assert isfinite(t_max) && t_max > 0 && isfinite(dt) && dt > 0
    @assert all(x -> isfinite(x) && x >= 0, (p.alpha, p.gamma, p.delta, p.theta_DP, p.theta_RI, p.b))
    @assert isfinite(p.eta) && p.eta > 0 && isfinite(p.lambda) && p.lambda > 0
    @assert season.S >= 0 && season.w > 0 && season.tau > 0 && season.tail >= 0
    @assert brood.n_stages > 0 && isfinite(brood.development_time) && brood.development_time > 0
    @assert 1 <= first(brood.larval_stages) <= last(brood.larval_stages) <= brood.n_stages
end

"""
Simulate one open nest over one season. Initial counts are (R, P); brood starts empty.
Adults disperse at rate lambda * Gamma(sigma_DP, theta_DP) and an emerging female joins
with probability 1 - Gamma(sigma_DP_new, theta_DP), where
    sigma_DP = delta * (N - 1) + gamma * sigma_RI + tau * (1 - F(t)),
    sigma_DP_new = delta * N + gamma * sigma_RI_new + tau * (1 - F(t)).
Brood development does not depend on the nest (beta = 0), so each egg's passage through the
stages is drawn when it is laid and its emergence is scheduled. Dispersal, whose rate changes
with time, is sampled exactly by thinning at the bound lambda * N.

R_disp and P_disp are the counts just before the first resident disperses, at time t_disp;
if nobody disperses, they are the counts at t_max and t_disp is NaN. N_max is the peak
group size. With record = true, counts are also sampled every dt days.
"""
function simulate(p::Parameters=Parameters(); season=Season(), brood=Brood(), initial=(1, 0),
                  t_max=season.S + season.tail * season.w, dt=0.5, record=false, seed=1)
    validate(p, season, brood, initial, t_max, dt)
    times = record ? collect(0.0:dt:t_max) : Float64[]
    record && times[end] < t_max && push!(times, Float64(t_max))
    return run(Xoshiro(seed), p, season, brood, initial, Float64(t_max), times, record)
end

function run(rng, p, season, brood, initial, t_max, times, record)
    rate = brood.n_stages / brood.development_time
    k_before = first(brood.larval_stages) - 1
    k_larval = last(brood.larval_stages) - first(brood.larval_stages) + 1
    k_after = brood.n_stages - last(brood.larval_stages)
    R, P = initial
    t, N_max, t_peak, eggs, emerged = 0.0, R + P, 0.0, 0, 0
    R_disp, P_disp, t_disp = -1, -1, NaN
    emergence = Float64[]
    larva_in, larva_out = Float64[], Float64[]
    n = length(times)
    R_rec, P_rec, B_rec = zeros(Int, n), zeros(Int, n), zeros(Int, n)
    j = 1

    while true
        N = R + P
        sigma_RI = reproduction_signals(R, N, p)
        lay = p.b * R
        to_P = p.lambda * Gamma(sigma_RI.R, p.theta_RI, p.eta) * R
        to_R = p.lambda * (1 - Gamma(sigma_RI.P, p.theta_RI, p.eta)) * P
        leave_bound = p.lambda * N
        total = lay + to_P + to_R + leave_bound
        t_markov = total > 0 ? t + randexp(rng) / total : Inf
        t_emerge = isempty(emergence) ? Inf : emergence[1]
        t_next = min(t_markov, t_emerge)
        while j <= n && times[j] <= min(t_next, t_max)
            R_rec[j], P_rec[j], B_rec[j] = R, P, eggs - emerged
            j += 1
        end
        t_next > t_max && break
        t = t_next
        if t_emerge <= t_markov
            heap_pop!(emergence)
            emerged += 1
            sigma_DP = p.delta * N + p.gamma * sigma_RI.new + season_stimulus(t, season)
            if rand(rng) >= Gamma(sigma_DP, p.theta_DP, p.eta)
                rand(rng) < Gamma(sigma_RI.new, p.theta_RI, p.eta) ? (P += 1) : (R += 1)
            end
        else
            u = rand(rng) * total
            if u < lay
                eggs += 1
                d_in = erlang(rng, k_before, rate)
                d_out = d_in + erlang(rng, k_larval, rate)
                heap_push!(emergence, t + d_out + erlang(rng, k_after, rate))
                if record
                    push!(larva_in, t + d_in)
                    push!(larva_out, t + d_out)
                end
            elseif u < lay + to_P
                R -= 1
                P += 1
            elseif u < lay + to_P + to_R
                P -= 1
                R += 1
            else
                from_R = u - lay - to_P - to_R < p.lambda * R
                sigma_DP = p.delta * (N - 1) + p.gamma * (from_R ? sigma_RI.R : sigma_RI.P) +
                           season_stimulus(t, season)
                if rand(rng) < Gamma(sigma_DP, p.theta_DP, p.eta)
                    if R_disp < 0
                        R_disp, P_disp, t_disp = R, P, t
                    end
                    from_R ? (R -= 1) : (P -= 1)
                end
            end
        end
        if R + P > N_max
            N_max, t_peak = R + P, t
        end
    end

    if R_disp < 0
        R_disp, P_disp = R, P
    end
    stats = (N_max=N_max, t_peak=t_peak, N_end=R + P, eggs=eggs,
             R_disp=R_disp, P_disp=P_disp, t_disp=t_disp)
    record || return stats
    sort!(larva_in)
    sort!(larva_out)
    L = [searchsortedlast(larva_in, s) - searchsortedlast(larva_out, s) for s in times]
    return (; time=times, R=R_rec, P=P_rec, N=R_rec + P_rec, brood=B_rec, L, stats...)
end

end
