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
output_folder = "/workspace_QMRI/PROJECTS_DATA/2026_RECH_bruker_pulseq/plot_reco"


session_1606_gel = Session(
    "1606",
    "20260616_135155_PB_TESTGEL_1606_PB_TESTGEL_1606_1_1"
)

session_1606_souris = Session(
    "1606",
    "20260616_165802_PB_TEST_SOURIS_1606_PB_TEST_SOURIS_1606_1_1"
)

path_rare = scan_path(session_1606_gel,27)

test = splitpath(path_rare)[end-2:end]
out_path = joinpath(output_folder, test[1], test[2], test[3])
mkpath(out_path)

num_polarity=2
etl=8
readout_length = 128
matrix_phase = readout_length


img_tse, img_fft, raw_data, kspace, data, pe_order = reconstruct_rare_mre(path_rare; num_polarity=num_polarity, etl=etl,readout_length=readout_length,matrix_phase=matrix_phase)
# =========================================================
# Normalize
# =========================================================

heatmap(abs.(data[:,:,1,1,1,1]))
heatmap(abs.(kspace[:,:,1,1,1]))
heatmap(abs.(raw_data[:,:]))


img_tse ./= maximum(img_tse)

# =========================================================
# Display
# =========================================================

fig = Figure(size=(1000,500))

ax1 = Axis(fig[1,1], title="1")
heatmap!(ax1, img_tse[:,:,1,1])

ax2 = Axis(fig[1,2], title="2")
heatmap!(ax2, img_tse[:,:,1,2])

display(fig)
save(out_path * "/magnitude.png", fig)

heatmap(angle.(img_fft[:,:,1,1,1]))
heatmap(abs.(img_fft[:,:,1,1,1]))



img_pos = img_fft[:, :, 1, 1, 1]
img_neg = img_fft[:, :, 1, 1, 2]
fig = Figure(size=(1000,500))

ax1 = Axis(fig[1,1], title="pos")
heatmap!(ax1, angle.(img_pos))

ax2 = Axis(fig[1,2], title="neg")
heatmap!(ax2, angle.(img_neg))

display(fig)
save(out_path * "/pos_neg.png", fig)

heatmap(angle.(img_fft[:,:,1,1,1]))
heatmap(abs.(img_fft[:,:,1,1,1]))


# Phase wrappée et magnitude
phase_wrapped = angle.(img_pos .* conj.(img_neg))
magnitude     = abs.(img_pos) .+ abs.(img_neg)  # guide de qualité pour ROMEO

# ROMEO unwrapping 2D
phase_unwrapped = romeo(phase_wrapped; mag=magnitude)

fig = Figure(resolution=(1200, 400))
ax1 = Axis(fig[1,1], title="Phase wrappée")
ax2 = Axis(fig[1,3], title="ROMEO unwrappée")
ax3 = Axis(fig[1,4], title="Magnitude")
hm1 = heatmap!(ax1, phase_wrapped,   colormap=:RdBu, colorrange=(-0.75, 0.75))
Colorbar(fig[1,2], hm1)
heatmap!(ax2, phase_unwrapped, colormap=:RdBu, colorrange=(-0.75, 0.75))
heatmap!(ax3, magnitude, colormap=:viridis)
display(fig)
save(out_path * "/phase_mre.png", fig)
