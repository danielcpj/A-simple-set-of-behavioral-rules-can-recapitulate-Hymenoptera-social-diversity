module Figure2bcf

using TOML, SHA
include(joinpath(@__DIR__, "model_season.jl"))
using .SeasonModel

const SETTINGS = Dict{String,Any}(
    "alphas" => [0.0, 3.0], "theta_DP" => 1.0, "tau" => 2.0, "w" => 5.0, "tail" => 10.0,
    "theta_RI" => 1.0, "eta" => 30.0, "lambda" => 1.0, "b" => 0.5, "beta" => 0.0, "gamma" => 0.0,
    "n_stages" => 150, "development_time" => 30.0, "larval_first" => 25, "larval_last" => 100,
    "tolerance_min" => 0.1, "tolerance_max" => 6.0, "tolerance_step" => 0.05,
    "S_min" => 20.0, "S_max" => 60.0, "S_step" => 0.2, "colonies" => 50_000, "seed" => 20261209,
    "example_alpha" => 3.0, "example_tolerance" => 5.0, "example_S" => 35.0, "example_dt" => 0.05,
    "example_seeds" => [20264768, 20262045],   # Nest 1 (stays solitary), Nest 2 (becomes social)
)
const TYPES = ("OneR_NoP", "OneR_WithP", "ManyR_NoP", "ManyR_WithP")

grid(lo, step, hi) = round.(lo:step:hi; digits=10)
social_type(R, P) = R == 0 ? 0 : R == 1 ? (P == 0 ? 1 : 2) : (P == 0 ? 3 : 4)

function parameters(settings, alpha, tolerance)
    return Parameters(; alpha, delta=settings["theta_DP"] / tolerance, theta_DP=settings["theta_DP"],
                      beta=settings["beta"], gamma=settings["gamma"], theta_RI=settings["theta_RI"],
                      eta=settings["eta"], lambda=settings["lambda"], b=settings["b"])
end

brood(settings) = Brood(; n_stages=settings["n_stages"], development_time=settings["development_time"],
                        larval_stages=settings["larval_first"]:settings["larval_last"])

"""Grid points (S, theta_DP / delta), S outermost; the index of a point sets its seeds."""
function grid_points(settings)
    tolerances = grid(settings["tolerance_min"], settings["tolerance_step"], settings["tolerance_max"])
    seasons = grid(settings["S_min"], settings["S_step"], settings["S_max"])
    return [(S, tolerance) for S in seasons for tolerance in tolerances]
end

"""Classify every colony just before its first resident disperses (or at the end of the run)."""
function grid_point(settings, alpha, points, k)
    S, tolerance = points[k]
    p = parameters(settings, alpha, tolerance)
    season = Season(; S, w=settings["w"], tau=settings["tau"], tail=settings["tail"])
    n, bd = settings["colonies"], brood(settings)
    counts = zeros(Int, 5)
    sum_N = sum_R = sum_max = 0.0
    for colony in 1:n
        r = simulate(p; season, brood=bd, seed=settings["seed"] + 1_000_003 * k + colony)
        counts[social_type(r.R_disp, r.P_disp) + 1] += 1
        sum_N += r.R_disp + r.P_disp
        sum_R += r.R_disp
        sum_max += r.N_max
    end
    return Any[S, tolerance, p.delta, sum_N / n, sum_R / n, sum_max / n,
               (counts[i+1] / n for i in 1:4)..., n, counts...]
end

function save_table(path, header, rows)
    open(path, "w") do io
        println(io, join(header, ','))
        foreach(row -> println(io, join(row, ',')), rows)
    end
end

"""Generate the social-type grids of Figure 2b (alpha = 0) and 2c (alpha = 3)."""
function run_grids(settings, out)
    points = grid_points(settings)
    header = ["S", "tolerance", "delta", "mean_N", "mean_R", "mean_N_max", ("prop_$t" for t in TYPES)...,
              "n_runs", "n_NoR", ("n_$t" for t in TYPES)...]
    for alpha in settings["alphas"]
        rows = Vector{Vector{Any}}(undef, length(points))
        Threads.@threads :greedy for k in eachindex(points)
            rows[k] = grid_point(settings, alpha, points, k)
        end
        save_table(joinpath(out, "Figure2bc_alpha$(round(Int, alpha)).csv"), header, rows)
        println("Grid for alpha = $alpha complete.")
    end
end

"""Record the two example nests of Figure 2f up to the end of the season."""
function run_examples(settings, out)
    S = settings["example_S"]
    p = parameters(settings, settings["example_alpha"], settings["example_tolerance"])
    season = Season(; S, w=settings["w"], tau=settings["tau"], tail=settings["tail"])
    rows = Vector{Any}[]
    for (nest, seed) in enumerate(settings["example_seeds"])
        r = simulate(p; season, brood=brood(settings), dt=settings["example_dt"], record=true, seed)
        for i in eachindex(r.time)
            r.time[i] <= S && push!(rows, Any[nest, seed, r.time[i], r.R[i], r.P[i]])
        end
    end
    save_table(joinpath(out, "Figure2f_examples.csv"), ["nest", "seed", "time", "R", "P"], rows)
    println("Examples complete.")
end

"""Run the grids and/or the examples ("grids", "examples" or "all") and write the settings."""
function run(part="all")
    settings = copy(SETTINGS)
    out = joinpath(@__DIR__, "data")
    mkpath(out)
    part in ("all", "grids") && run_grids(settings, out)
    part in ("all", "examples") && run_examples(settings, out)

    settings["julia_version"] = string(VERSION)
    settings["analysis_sha256"] = bytes2hex(sha256(read(@__FILE__)))
    settings["model_season_sha256"] = bytes2hex(sha256(read(joinpath(@__DIR__, "model_season.jl"))))
    open(joinpath(out, "Figure2bcf_settings.toml"), "w") do io
        TOML.print(io, settings; sorted=true)
    end
end

end

if abspath(PROGRAM_FILE) == @__FILE__
    Figure2bcf.run(isempty(ARGS) ? "all" : ARGS[1])
end
