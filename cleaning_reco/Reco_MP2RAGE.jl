using MRIReco
using MRIFiles
using MRIReco.FFTW
using CairoMakie
using Statistics
using LinearAlgebra
using MriResearchTools 
include("datasets.jl")
include("utils.jl")
include("reconstruction.jl")

session_2905 = Session(
    "2905",
    "20260529_162837_PB_TEST_2905_MBR_PB_TEST_2905_MBR_1_1"
)

raw_path_mp = scan_path(session_2905,7)

# =========================================================
# Load image
# =========================================================

img_mp2rage, img_raw, data, raw_data = reconstruct_mp2rage(raw_path_mp,)

# =========================================================
# Normalize
# =========================================================

img_mp2rage ./= maximum(img_mp2rage)

# =========================================================
# Display
# =========================================================

fig = Figure(size=(1000,500))

ax1 = Axis(fig[1,1], title="TI1")
heatmap!(ax1, img_mp2rage[:,:,1])

ax2 = Axis(fig[1,2], title="TI2")
heatmap!(ax2, img_mp2rage[:,:,2])

display(fig)
save(path_rare * "/MP2RAGE.png", fig)
