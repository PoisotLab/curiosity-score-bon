using SpeciesDistributionToolkit
const SDT = SpeciesDistributionToolkit
using Statistics
import CSV
using CairoMakie

# QC
esri_poly = getpolygon(PolygonData(ESRI, Places))
qc = esri_poly["Place name"=>"Quebec"]

# Get a bbox for QC
bbox = (left = -80., right=-50., bottom=44., top=63.)

# On prend les layers
layers = SDMLayer{Float32}[SDMLayer(raw_sdm; bandnumber=1, bbox...) for raw_sdm in readdir("data/sdm", join=true)]

# Noms des espèces
species = replace.(readdir("data/sdm", join=false), ".tif" => "", "_" => " ")

# Dict pour les SDMs
sdms = Dict(zip(species, layers))

# Curiosity scores
Sc(p; b=1.0) = one(p) - (one(p) - p)^b
Si(p; b=1.0) = ((((p - 0.5)^2.0) - 0.25) / (-0.25))^b

# Visualiser le score
probas = LinRange(0.0, 1.0, 500)
begin
    f = Figure()
    ax = Axis(f[1,1])
    lines!(ax, probas, Sc.(probas; b=0.1))
    lines!(ax, probas, Sc.(probas; b=1.0))
    lines!(ax, probas, Sc.(probas; b=10.0))
    ax = Axis(f[1,2])
    lines!(ax, probas, Si.(probas; b=0.1))
    lines!(ax, probas, Si.(probas; b=1.0))
    lines!(ax, probas, Si.(probas; b=10.0))
    f
end

# Load the network
interactions = CSV.File("data/canadian_thresholded_reconciled.csv")
#interactions = filter(x -> startswith(x.from, "Lynx"), interactions)

preys = unique([int.to for int in interactions])
preds = unique([int.from for int in interactions])

species_pool = unique(vcat(preys, preds))

# Scores
score_coo = []
score_int = []

# Curiosity score for co-occurrence
for prey in preys
    if prey in keys(sdms)
        for pred in preds
            if pred in keys(sdms)
                pair = sdms[prey] * sdms[pred]
                push!(score_coo, Sc.(pair))
                # Get interaction probability
                int = filter(x -> (x.from == pred) & (x.to == prey), interactions)
                push!(score_int, isempty(int) ? 0.0 : only(int).score)
            end
        end
    end
end

# Weighted scores
score = score_coo .* score_int
curiosity = sum(score)
zcurio = (curiosity - mean(curiosity))/std(curiosity)

# Figure
f = Figure()
ax = Axis(f[1, 1], aspect=DataAspect())
hm = heatmap!(ax, zcurio, colormap=:broc, colorrange=(-2, 2))
lines!(ax, qc, color=:black)
Colorbar(f[1, 2], hm)
hidespines!(ax)
f