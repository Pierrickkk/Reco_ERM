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

session_2205_souris = Session(
    "2205",
    "20260522_124012_PB_test_2205b_PB_test_2205b_1_1"
)

path_rare = scan_path(session_2205_souris,16)


path_rare = path_scan
img_tse,img_fft,kspace,raw_data= reconstruct_tse(path_rare; etl=1,readout_length=129,matrix_phase=128)
# =========================================================
# Normalize
# =========================================================

heatmap(abs.(data[:,:,1,1,1,1]))
heatmap(abs.(kspace[:,:,1,1,1]))
heatmap(abs.(raw_data[:,:]))
heatmap(abs.(img_tse[:,:]))

img_tse ./= maximum(img_tse)

# =========================================================
# Display
# =========================================================

fig = Figure(size=(1000,500))

ax1 = Axis(fig[1,1], title="1")
heatmap!(ax1, img_tse[:,:])


display(fig)
#save(path_rare * "/magnitude.png", fig)

heatmap(angle.(img_fft[:,:,1,1,1]))
heatmap(abs.(img_fft[:,:,1,1,1]))



## Phase wrappée et magnitude
#phase_wrapped = angle.(img_pos .* conj.(img_neg))
#magnitude     = abs.(img_pos) .+ abs.(img_neg)  # guide de qualité pour ROMEO
#
## ROMEO unwrapping 2D
#phase_unwrapped = romeo(phase_wrapped; mag=magnitude)
#
#fig = Figure(resolution=(1200, 400))
#ax1 = Axis(fig[1,1], title="Phase wrappée")
#ax2 = Axis(fig[1,3], title="ROMEO unwrappée")
#ax3 = Axis(fig[1,4], title="Magnitude")
#hm1 = heatmap!(ax1, phase_wrapped,   colormap=:RdBu, colorrange=(-0.75, 0.75))
#Colorbar(fig[1,2], hm1)
#heatmap!(ax2, phase_unwrapped, colormap=:RdBu, colorrange=(-0.75, 0.75))
#heatmap!(ax3, magnitude, colormap=:viridis)
#display(fig)
##save(path_rare * "/phase_mre.png", fig)









