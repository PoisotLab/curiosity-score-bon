using SpeciesDistributionToolkit
const SDT = SpeciesDistributionToolkit

using BiodiversityObservationNetworks
const BON = BiodiversityObservationNetworks

using Statistics
import CSV
using CairoMakie

# Extraire la map du QC
esri_poly = getpolygon(PolygonData(ESRI, Places))
qc = esri_poly["Place name"=>"Quebec"]

# Get a bbox for QC
bbox = (left = -80., right=-50., bottom=44., top=63.)

# On prend les layers (les aires de distribution de chaque espèce)
layers = SDMLayer{Float32}[SDMLayer(raw_sdm; bandnumber=1, bbox...) for raw_sdm in readdir("data/sdm", join=true)]
[clamp!(layer.grid, 0., 1.) for layer in layers]

# Noms des espèces
species = replace.(readdir("data/sdm", join=false), ".tif" => "", "_" => " ")

# Dict pour les SDMs (on associe les layers au nom d'espèces correspondants)
sdms = Dict(zip(species, layers))
    #Visualiser un exemple du sdm d'une espèce
heatmap(sdms["Odocoileus virginianus"])


# Curiosity scores (les fonctions qu'on va utiliser ultérieurement)
Sc(p; b=1.0) = one(p) - (one(p) - p)^b
Si(p; b=1.0) = ((((p - 0.5)^2.0) - 0.25) / (-0.25))^b

# Visualiser l'attribution des scores selon les valeurs de b
probas = LinRange(0.0, 1.0, 500)
begin
    f = Figure()
    ax = Axis(f[1,1], title="Co-occurrence")
    lines!(ax, probas, Sc.(probas; b=0.1))
    lines!(ax, probas, Sc.(probas; b=1.0))
    lines!(ax, probas, Sc.(probas; b=10.0))
    ax = Axis(f[1,2], title="Interaction")
    lines!(ax, probas, Si.(probas; b=0.1), label="0.1")
    lines!(ax, probas, Si.(probas; b=1.0))
    lines!(ax, probas, Si.(probas; b=10.0), label="10")
    axislegend(ax)
    f
end

# Load the network
interactions = CSV.File("data/canadian_thresholded_reconciled.csv")
interactions = filter(x -> x.to == "Sylvilagus floridanus", interactions)

preys = unique([int.to for int in interactions])
preds = unique([int.from for int in interactions])
species_pool = unique(vcat(preys, preds))
    #??À quoi ça sert d'avoir le species_pool?

# Scores
score_coo = []
score_int = []

# Curiosity score for co-occurrence
for prey in preys
    if prey in keys(sdms)
        for pred in preds
            if pred in keys(sdms)
                pair = sdms[prey] * sdms[pred]
                push!(score_coo, Sc.(pair; b=1.0))
                # Get interaction probability
                int = filter(x -> (x.from == pred) & (x.to == prey), interactions)
                push!(score_int, isempty(int) ? Si(0.0; b=1.0) : Si(only(int).score; b=1.0))
            end
        end
    end
end

# Weighted scores
score = score_coo .* score_int
curiosity = mean(score)

#Comment ça la co-occurence et la curiosity sont quasi pareilles?
#Et est-ce qu'il y a une différence d'échelle?
f = Figure()
ax1 = Axis(f[1,1], title="Co-occurrence", aspect=DataAspect())
hm_coo = heatmap!(ax1, sum(score_coo)/length(score_coo))
ax2 = Axis(f[1,2], title="Curiosity", aspect=DataAspect())
hm_curio = heatmap!(ax2, curiosity)
Colorbar(f[2,1], hm_coo, vertical=false)
Colorbar(f[2,2], hm_curio, vertical=false)
f

f = Figure()
ax = Axis(f[1,1], xlabel="Score cooc.", ylabel="Curiosity")
hb = hexbin!(ax, sum(score_coo)/length(score_coo), curiosity, bins=50)
Colorbar(f[1,2], hb)
f

#Pourquoi est-ce qu'on veut scale le curiosity score?
zcurio = (curiosity - mean(curiosity))/std(curiosity)

    #Voir la différence entre le heatmap de curiosity et zcurio
f = Figure()
ax1 = Axis(f[1,1], title="Curiosity (scaled)", aspect=DataAspect())
heatmap!(ax1, zcurio)
ax2 = Axis(f[1,2], title="Curiosity", aspect=DataAspect())
heatmap!(ax2, curiosity)
f

# Colorbar range
bar_range(x) = maximum(abs.(quantile(x, [0.05, 0.95]))) .* (-1, 1)

# Figure du curiosity score centré-réduit (j'ai ajouté un titre)
f = Figure()
ax = Axis(f[1, 1], aspect=DataAspect(), title="Curiosity score (scaled)")
hm = heatmap!(ax, zcurio, colormap=:roma, colorrange=bar_range(zcurio))
lines!(ax, qc, color=:black)
Colorbar(f[1, 2], hm)
hidespines!(ax)
f

# Figure du curiosity score (j'ai ajouté un titre)
f = Figure()
ax = Axis(f[1, 1], aspect=DataAspect(), title="Curiosity score")
hm = heatmap!(ax, curiosity, colormap=:roma, colorrange=bar_range(curiosity))
lines!(ax, qc, color=:black)
Colorbar(f[1, 2], hm)
hidespines!(ax)
f

# BON

sites = BON.sample(BalancedAcceptance(50), curiosity; inclusion=curiosity)
#sites = BON.sample(BalancedAcceptance(50), zcurio; inclusion=zcurio)
#sites = BON.sample((50), curiosity)

#Pourquoi ici on n'utilise pas zcurio?
f = Figure()
ax = Axis(f[1, 1], aspect=DataAspect())
hm = heatmap!(ax, curiosity, colormap=:navia)
lines!(ax, qc, color=:black)
Colorbar(f[1, 2], hm)
hidespines!(ax)
scatter!(ax, sites.nodes, color=:transparent, strokewidth=2, strokecolor=:white)
f


# Simuler des données d'observation
prey = "Sylvilagus floridanus"
pred = "Procyon lotor"
Pcooc = sdms[pred] * sdms[prey]
Pint = only(filter(x -> (x.from == pred) & (x.to == prey), interactions)).score

bon_success = zeros(Bool, 200)

for i in eachindex(bon_success)
    random_draw = (c -> rand() <= c).(Pcooc) .* (rand() <= Pint)
    int_at_each_site = [random_draw[site...] for site in sites.nodes]
    bon_success[i] = maximum(int_at_each_site)
end

mean(bon_success)

subtypes(BONSampler)