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

session_1606_souris = Session(
    "1606",
    "20260616_165802_PB_TEST_SOURIS_1606_PB_TEST_SOURIS_1606_1_1"
)

session_2905_gel = Session(
    "2905",
    "20260529_130310_PB_TEST_2905_PB_TEST_2905_1_1"
)

session_2205_gel = Session(
    "2205",
    "20260522_103245_PB_test_2205_PB_test_2205_1_1"
)


path_gre = scan_path(session_1006_MBR,7)
# =============
# parameters
# =============
nts=1
rol=128
matrixphase=rol
npolarity=1
channel=1

img_sos, img_fft, phase_wrapped, phase_unwrapped, magnitude = reconstruct_gre_mre(path_gre,readout_length=rol,matrix_phase=matrixphase,num_polarity=npolarity,num_ts=nts,channel_phase=channel)

if nts > 1
    heatmap(abs.(img_sos[:,:,2,1]))

    fig = Figure(resolution=(1200, 400))
    ax1 = Axis(fig[1,1], title="Phase wrappée ts1")
    ax2 = Axis(fig[1,3], title="ROMEO unwrappée ts1")
    ax3 = Axis(fig[1,4], title="Magnitude ts1")
    hm1 = heatmap!(ax1, phase_wrapped[:,:,1],   colormap=:RdBu, colorrange=(-0.75, 0.75))
    Colorbar(fig[1,2], hm1)
    heatmap!(ax2, phase_unwrapped[:,:,1], colormap=:RdBu, colorrange=(-0.75, 0.75))
    hm = heatmap!(ax3, magnitude[:,:,1],  colormap=:viridis)
    Colorbar(fig[1,5], hm)
    display(fig)
    save(path_gre * "/phase_mre.png", fig)
    make_phase_gif(phase_wrapped, phase_unwrapped, magnitude,path_gre)
end







if nts == 1
    heatmap(abs.(img_sos[:,:,2]))

    fig = Figure(resolution=(1200, 400))
    ax1 = Axis(fig[1,1], title="Phase wrappée")
    ax2 = Axis(fig[1,3], title="ROMEO unwrappée")
    ax3 = Axis(fig[1,4], title="Magnitude")
    hm1 = heatmap!(ax1, phase_wrapped[:,:,1],   colormap=:RdBu, colorrange=(-0.75, 0.75))
    Colorbar(fig[1,2], hm1)
    heatmap!(ax2, phase_unwrapped[:,:,1], colormap=:RdBu, colorrange=(-0.75, 0.75))
    hm = heatmap!(ax3, magnitude[:,:,1],  colormap=:viridis)
    Colorbar(fig[1,5], hm)
    display(fig)
    save(path_gre * "/phase_mre.png", fig)
end