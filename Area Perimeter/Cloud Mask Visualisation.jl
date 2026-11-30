using CairoMakie
using NCDatasets

include("../Correlation Dimension/cloud_mask.jl")

period = "midnight"
member = 3
threshold = 0.01

# Load liquid water path data
file = joinpath(homedir(), "CloudBotanyData", "LWP",
    "lwp_$(period)_member_$(member).nc")

cloud = NCDataset(file) do ds
    ds["lwp"][:, :]
end

# Generate binary cloud mask
mask = makeMask(cloud, threshold; below=false)

# Plot
fig = Figure(size=(1200, 600))

ax1 = Axis(fig[1, 1], title="Liquid Water Path", aspect=DataAspect())
hm = heatmap!(ax1, Float32.(cloud); colormap=:viridis, colorrange=(0,0.5))
Colorbar(fig[1, 2], hm; label="LWP (kg/m²)")

ax2 = Axis(fig[1, 3], title="Cloud Mask", aspect=DataAspect())
heatmap!(ax2, Int.(mask); colormap=[:black, :white])

save("cloud_mask_$(period)_member_$(member).png", fig)