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

session_1006_MBR = Session(
    "1006",
    "20261006_150908_PB_Bruker_Pulseq_1007_PB_Bruker_Pulseq_1007_1_1"
)


path_gre = scan_path(session_1006_MBR,11)
# =============
# parameters
# =============
nts=1
rol=128
matrixphase=rol
npolarity=1
channel=1

img_sos, img_fft = reconstruct_gre(path_gre,readout_length=rol,matrix_phase=matrixphase,num_polarity=npolarity,num_ts=nts)



fig = Figure(resolution=(400, 400))
ax1 = Axis(fig[1,1], title="image_job0")
hm = heatmap!(ax1, abs.(img_sos[:,:,1]))

display(fig)
save(path_gre * "/image_job0.png", fig)

#fig = Figure(resolution=(1200, 400))
#ax1 = Axis(fig[1,1], title="Phase wrappée")
#ax2 = Axis(fig[1,3], title="ROMEO unwrappée")
#ax3 = Axis(fig[1,4], title="Magnitude")
#hm1 = heatmap!(ax1, phase_wrapped[:,:,1],   colormap=:RdBu, colorrange=(-0.75, 0.75))
#Colorbar(fig[1,2], hm1)
#heatmap!(ax2, phase_unwrapped[:,:,1], colormap=:RdBu, colorrange=(-0.75, 0.75))
#hm = heatmap!(ax3, magnitude[:,:,1],  colormap=:viridis)
#Colorbar(fig[1,5], hm)
#display(fig)
#save(path_gre * "/phase_mre.png", fig)
