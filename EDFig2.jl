module EDFig2

using Statistics, TOML, SHA
include(joinpath(@__DIR__, "model_closed_nests.jl"))
using .ClosedNestModel

const SETTINGS = Dict{String,Any}(
    "N" => 6, "theta_RI" => 1.0, "Theta_RI_panel_c" => 2.0,
    "eta" => 30.0, "lambda" => 1.0, "b" => 0.5, "beta" => 0.0,
    "burn" => 50.0, "window" => 500.0, "seed" => 20261011,
    "alpha_points_lines" => 500, "alpha_points_heatmap" => 250, "Theta_RI_points" => 100,
    "colonies_lines" => 500, "colonies_heatmap" => 200,
)

function alpha_grid(n)
    values = exp.(range(log(1.0), log(50.0); length=n))
    values[1], values[end] = 1.0, 50.0
    return values
end

function summarize(results, metrics; standard_errors=true)
    values = Float64[]
    for metric in metrics
        samples = [getproperty(result, metric) for result in results]
        all(isfinite, samples) || error("Undefined metric: $metric")
        push!(values, mean(samples))
        standard_errors && push!(values, std(samples) / sqrt(length(samples)))
    end
    return values
end

function run_grid(points, n_colonies, metrics, settings; eggs, seed_offset=0, standard_errors=true)
    N, burn, window = settings["N"], settings["burn"], settings["window"]
    seed = settings["seed"]
    rows = Vector{Vector{Float64}}(undef, length(points))
    Threads.@threads for point in eachindex(points)
        alpha, Theta_RI = points[point]
        p = Parameters(; alpha, Theta_RI, theta_RI=settings["theta_RI"],
                       eta=settings["eta"], lambda=settings["lambda"], b=settings["b"])
        rates = adult_rates(p; N)
        results = [simulate_adults(rates; N, b=p.b, burn, window, eggs,
                   seed=seed + seed_offset + 1_000_003point + colony) for colony in 1:n_colonies]
        rows[point] = vcat([alpha, Theta_RI], summarize(results, metrics; standard_errors))
    end
    return rows
end

function save_table(path, rows, metrics; standard_errors=true)
    header = ["alpha", "Theta_RI"]
    for metric in metrics
        push!(header, string(metric))
        standard_errors && push!(header, "se_$(metric)")
    end
    open(path, "w") do io
        println(io, join(header, ','))
        for row in rows
            println(io, join(row, ','))
        end
    end
end

"""Generate the line-panel and heat-map CSVs for Extended Data Figure 2."""
function run()
    settings = copy(SETTINGS)
    @assert settings["beta"] == 0 "Adult-only analysis requires beta = 0"
    out = joinpath(@__DIR__, "data")
    mkpath(out)

    alpha_lines = alpha_grid(settings["alpha_points_lines"])
    points = [(alpha, theta) for theta in (settings["theta_RI"], settings["Theta_RI_panel_c"]) for alpha in alpha_lines]
    metrics = (:mean_R, :prob_focal, :switch_rate, :S_max)
    lines = run_grid(points, settings["colonies_lines"], metrics, settings; eggs=true)
    save_table(joinpath(out, "EDFig2_lines.csv"), lines, metrics)
    println("Line-panel analysis complete.")

    alpha_heatmap = alpha_grid(settings["alpha_points_heatmap"])
    theta_heatmap = range(1.0, 5.0; length=settings["Theta_RI_points"])
    points = [(alpha, theta) for theta in theta_heatmap for alpha in alpha_heatmap]
    metrics = (:mean_R,)
    heatmap = run_grid(points, settings["colonies_heatmap"], metrics, settings;
                       eggs=false, seed_offset=100_000_000_000, standard_errors=false)
    save_table(joinpath(out, "EDFig2_heatmap.csv"), heatmap, metrics; standard_errors=false)

    settings["julia_version"] = string(VERSION)
    settings["analysis_sha256"] = bytes2hex(sha256(read(@__FILE__)))
    for name in ("model", "model_closed_nests")
        settings["$(name)_sha256"] = bytes2hex(sha256(read(joinpath(@__DIR__, "$(name).jl"))))
    end
    open(joinpath(out, "EDFig2_settings.toml"), "w") do io
        TOML.print(io, settings; sorted=true)
    end
    println("Heat-map analysis complete.")
end

end

if abspath(PROGRAM_FILE) == @__FILE__
    EDFig2.run()
end
