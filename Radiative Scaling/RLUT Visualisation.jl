using CairoMakie
using ClimateBase

# Load member 3, hour 40
filename = "Data/dales_radiation_rlut_data.nc"
data = ncread(filename, "rlut")

# Plot
fig = Figure(size=(700, 600))

ax = Axis(fig[1, 1], title="Outgoing Long-wave Radiation", aspect=DataAspect())
hm = heatmap!(ax, Array(data); colormap=:viridis)
Colorbar(fig[1, 2], hm; label="OLR (W/m²)")

save("rlut_hour40_member_3.png", fig)