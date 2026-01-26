using SpeciesDistributionToolkit
const SDT = SpeciesDistributionToolkit
using CairoMakie

# Get a polygon for Québec
esri_poly = getpolygon(PolygonData(ESRI, Places))
qc = esri_poly["Place name"=>"Quebec"]

# Check
lines(qc)

# Get a bbox for QC
bbox = (left = -80., right=-50., bottom=44., top=63.)

# QC clipped layers
layers = SDMLayer{Float32}[SDMLayer(raw_sdm; bandnumber=1, bbox...) for raw_sdm in readdir("raw_sdm", join=true)]
mask!(layers, qc)

# Species names
names = replace.(readdir("raw_sdm", join=false), "_model.tif" => "")

# Storage
out_path = joinpath("data", "sdm")
if !ispath(out_path)
    mkpath(out_path)
end

# Create list of interpolated layers
for i in eachindex(names)
    interpolated_layer = trim(coarsen(mean, layers[i], (2, 2)))
    SimpleSDMLayers.save(joinpath(out_path, names[i] * ".tif"), interpolated_layer)
end