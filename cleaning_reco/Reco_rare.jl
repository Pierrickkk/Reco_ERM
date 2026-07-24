using MRIReco
using MRIFiles
using MRIReco.FFTW
using CairoMakie
using Statistics
using LinearAlgebra
using MriResearchTools 
using Plots
include("datasets.jl")
include("utils.jl")
include("reconstruction.jl")
output_folder = "/workspace_QMRI/PROJECTS_DATA/2026_RECH_bruker_pulseq/plot_reco"

FLAG_SAVE = 1


session_1606_gel = Session(
    "1606",
    "20260616_135155_PB_TESTGEL_1606_PB_TESTGEL_1606_1_1"
)

session_1606_souris = Session(
    "1606",
    "20260616_165802_PB_TEST_SOURIS_1606_PB_TEST_SOURIS_1606_1_1"
)

session_2306_gel = Session(
    "2306",
    "20260623_093018_PB_GEL_2306_PB_GEL_2306_1_1"
)

session_2406_gel = Session(
    "2406",
    "20260624_143746_PB_GEL_2406_PB_GEL_2406_1_1"
)

session_3006 = Session(
    "3006",
    "20260630_100906_PB_2can_3006_PB_2can_3006_1_1"
)

session_1007 = Session(
    "1007",
    "20260710_100335_PB_TEST_1007_PB_TEST_1007_1_1"
)

path_rare = scan_path(session_3006,12)

num_polarity=2
etl=4
readout_length = 128
matrix_phase = readout_length
num_ts=4
channel = 1

test = splitpath(path_rare)[end-2:end]
out_path = joinpath(output_folder, test[1], test[2], test[3])
mkpath(out_path)
if num_polarity == 1
    img_tse, img_fft, raw_data, kspace, data, pe_order = reconstruct_rare_mre(path_rare; num_polarity=num_polarity, etl=etl,readout_length=readout_length,matrix_phase=matrix_phase, num_ts=num_ts, channel_phase=channel)
end
if num_polarity == 2
    img_tse, img_fft, raw_data, kspace, data, phase_wrapped, phase_unwrapped, magnitude, pe_order = reconstruct_rare_mre(path_rare; num_polarity=num_polarity, etl=etl,readout_length=readout_length,matrix_phase=matrix_phase, num_ts=num_ts, channel_phase=channel)
end
# =========================================================
# Normalize
# =========================================================



fig = Figure(size = (600, 1400))

ax1 = Axis(fig[1,1], title = "Data")
hm1 = CairoMakie.heatmap!(ax1, abs.(data[:,:,1,1,1,1]))
Colorbar(fig[1,2], hm1)

ax2 = Axis(fig[2,1], title = "K-space")
hm2 = CairoMakie.heatmap!(ax2, abs.(kspace[:,:,1,1,1]))
Colorbar(fig[2,2], hm2)

ax3 = Axis(fig[3,1], title = "Raw data")
hm3 = CairoMakie.heatmap!(ax3, abs.(raw_data))
Colorbar(fig[3,2], hm3)

display(fig)
save(out_path * "/rawdata.png", fig)

img_tse ./= maximum(img_tse)

# =========================================================
# Display
# =========================================================
if num_polarity == 2;
    fig = Figure(size=(1000,500))

    ax1 = Axis(fig[1,1], title="1")
    hm1 = CairoMakie.heatmap!(ax1, img_tse[:,:,1,1])
    Colorbar(fig[1,2], hm1)

    ax2 = Axis(fig[1,3], title="2")
    hm2 = CairoMakie.heatmap!(ax2, img_tse[:,:,1,2])
    Colorbar(fig[1,4], hm2)

    display(fig)
    if FLAG_SAVE >= 1
        save(out_path * "/magnitude.png", fig)
    end


    img_pos = img_fft[:, :, 1, 1, 1]
    img_neg = img_fft[:, :, 1, 1, 2]

    img_pos2 = img_fft[:, :, 2, 1, 1]
    img_neg2 = img_fft[:, :, 2, 1, 2]

    r = Plots.plot(
        xlabel="Readout",
        ylabel="Phase (rad)",
        title="Toutes les lignes",
        legend=true
    )


    Plots.plot!(r, angle.(img_pos[:, 80]), alpha=1,)
    Plots.plot!(r, angle.(img_neg[:, 80]), alpha=1)
    Plots.plot!(r, angle.(img_pos2[:, 80]), alpha=1)
    Plots.plot!(r, angle.(img_neg2[:, 80]), alpha=1)


    display(r)
    save(out_path * "/phase_plot.png", r)






    fig = Figure(size=(1000,500))
    colormaxpos = 0.75
    colorange = (-0.75, 0.75)
    pos_un = romeo(angle.(img_pos[:,:]); mag=abs.(img_pos[:,:]))
    neg_un = romeo(angle.(img_neg[:,:]); mag=abs.(img_neg[:,:]))
    pos2_un = romeo(angle.(img_pos2[:,:]); mag=abs.(img_pos2[:,:]))
    neg2_un = romeo(angle.(img_neg2[:,:]); mag=abs.(img_neg2[:,:]))

    ax1 = Axis(fig[1,1], title="pos")
    hm1 = CairoMakie.heatmap!(ax1, pos_un, colormap=:RdBu, colorrange=(-colormaxpos,colormaxpos))
    Colorbar(fig[1,2], hm1)


    ax2 = Axis(fig[1,3], title="neg")
    hm2 = CairoMakie.heatmap!(ax2, neg_un, colormap=:RdBu, colorrange=(-colormaxpos,colormaxpos))
    Colorbar(fig[1,4], hm2)

    ax3 = Axis(fig[2,1], title="pos2")
    hm3 = CairoMakie.heatmap!(ax3, pos2_un, colormap=:RdBu, colorrange=colorange)
    Colorbar(fig[2,2], hm3)

    ax4 = Axis(fig[2,3], title="neg2")
    hm4 = CairoMakie.heatmap!(ax4, neg2_un, colormap=:RdBu, colorrange=colorange)
    Colorbar(fig[2,4], hm4)

    display(fig)

    if FLAG_SAVE >= 1
        save(out_path * "/pos_neg_phase.png", fig)
    end

    fig = Figure(size=(1000,500))

    ax1 = Axis(fig[1,1], title="pos")
    hm1 = CairoMakie.heatmap!(ax1, abs.(img_pos))

    ax2 = Axis(fig[1,2], title="neg")
    CairoMakie.heatmap!(ax2, abs.(img_neg))

    ax3 = Axis(fig[1,3], title="pos2")
    CairoMakie.heatmap!(ax3, abs.(img_pos2))

    ax4 = Axis(fig[1,4], title="neg2")
    CairoMakie.heatmap!(ax4, abs.(img_neg2))

    display(fig)


    fig = Figure(size=(1000,500))

    ax1 = Axis(fig[1,1], title="pos")
    CairoMakie.heatmap!(ax1, angle.(img_pos))

    ax2 = Axis(fig[1,2], title="neg")
    CairoMakie.heatmap!(ax2, angle.(img_neg))

    ax3 = Axis(fig[1,3], title="pos2")
    CairoMakie.heatmap!(ax3, angle.(img_pos2))

    ax4 = Axis(fig[1,4], title="neg2")
    CairoMakie.heatmap!(ax4, angle.(img_neg2))

    display(fig)





    fig = Figure(size=(1000,500))

    ax1 = Axis(fig[1,1], title="neg pos")
    hm1 = CairoMakie.heatmap!(ax1, angle.(img_neg) - angle.(img_pos))
    Colorbar(fig[1,2], hm1)

    ax2 = Axis(fig[1,3], title="neg neg2")
    hm2 = CairoMakie.heatmap!(ax2, angle.(img_neg) - angle.(img_neg2))
    Colorbar(fig[1,4], hm2)

    ax3 = Axis(fig[1,5], title=" neg pos2")
    hm3 = CairoMakie.heatmap!(ax3, angle.(img_neg) - angle.(img_pos2))
    Colorbar(fig[1,6], hm3)

    ax4 = Axis(fig[1,7], title="neg2")
    CairoMakie.heatmap!(ax4, abs.(img_neg2))

    display(fig)

    if num_ts > 1
        fig = Figure(size=(1200,1200))
        for t in 1:num_ts
            ax1 = Axis(fig[t,1], title = "Wrapped ts$t")
            ax2 = Axis(fig[t,2], title = "Unwrapped ts$t")
            #ax3 = Axis(fig[t,3], title = "Magnitude ts$t")

            CairoMakie.heatmap!(ax1, phase_wrapped[:,:,t], colormap=:RdBu, colorrange=(-0.75,0.75))
            CairoMakie.heatmap!(ax2, phase_unwrapped[:,:,t], colormap=:RdBu, colorrange=(-0.75,0.75))
            #CairoMakie.heatmap!(ax3, magnitude[:,:,t], colormap=:viridis)
        end

        display(fig)
        if FLAG_SAVE >= 1
                make_phase_gif(phase_wrapped, phase_unwrapped, magnitude,out_path)
                save(out_path * "/phase_mre.png", fig)
        end
    end





    #phase_wrapped = angle.(img_pos .* conj.(img_pos2))
    #magnitude     = abs.(img_pos) .+ abs.(img_pos2)  # guide de qualité pour ROMEO
    #
    ## ROMEO unwrapping 2D
    #phase_unwrapped = romeo(phase_wrapped; mag=magnitude)

    if num_ts == 1
        CairoMakie.heatmap!(abs.(img_tse[:,:,1,2]))
        colormax = 3.1415
        fig = Figure(resolution=(1200, 400))
        ax1 = Axis(fig[1,1], title="Phase wrappée")
        ax2 = Axis(fig[1,3], title="ROMEO unwrappée")
        ax3 = Axis(fig[1,4], title="Magnitude")
        hm1 = CairoMakie.heatmap!(ax1, phase_wrapped[:,:,1],   colormap=:RdBu,colorrange=(-colormax,colormax))
        Colorbar(fig[1,2], hm1)
        CairoMakie.heatmap!(ax2, phase_unwrapped[:,:,1], colormap=:RdBu,colorrange=(-colormax,colormax))
        hm = CairoMakie.heatmap!(ax3, magnitude[:,:,1],  colormap=:viridis)
        Colorbar(fig[1,5], hm)
        display(fig)
        if FLAG_SAVE >= 1
            save(out_path * "/phase_mre.png", fig)
        end
    end
end

if num_polarity == 1;
    fig = Figure(size=(1000,500))

    ax1 = Axis(fig[1,1], title="1")
    hm1 = CairoMakie.heatmap!(ax1, img_tse[:,:,1,1])
    Colorbar(fig[1,2], hm1)

    display(fig)
    if FLAG_SAVE >= 1
        save(out_path * "/magnitude.png", fig)
    end


    img_pos = img_fft[:, :, 1, 1, 1]
    img_pos2 = img_fft[:, :, 2, 1, 1]
   

    r = Plots.plot(
        xlabel="Readout",
        ylabel="Phase (rad)",
        title="Toutes les lignes",
        legend=true
    )
    Plots.plot!(r, angle.(img_pos[:, 80]), alpha=1,)
    Plots.plot!(r, angle.(img_pos2[:, 80]), alpha=1)
    display(r)
    save(out_path * "/phase_plot.png", r)






    fig = Figure(size=(1000,500))
    colormaxpos = 0.75
    colorange = (-0.75, 0.75)
    pos_un = romeo(angle.(img_pos[:,:]); mag=abs.(img_pos[:,:]))
    pos2_un = romeo(angle.(img_pos2[:,:]); mag=abs.(img_pos2[:,:]))


    ax1 = Axis(fig[1,1], title="pos")
    hm1 = CairoMakie.heatmap!(ax1, pos_un, colormap=:RdBu, colorrange=(-colormaxpos,colormaxpos))
    Colorbar(fig[1,2], hm1)

    ax2 = Axis(fig[2,1], title="pos2")
    hm2 = CairoMakie.heatmap!(ax2, pos2_un, colormap=:RdBu, colorrange=colorange)
    Colorbar(fig[2,2], hm2)

    display(fig)

    if FLAG_SAVE >= 1
        save(out_path * "/pos_neg_phase.png", fig)
    end

    fig = Figure(size=(1000,500))

    ax1 = Axis(fig[1,1], title="pos")
    hm1 = CairoMakie.heatmap!(ax1, abs.(img_pos))

    ax2 = Axis(fig[1,2], title="pos2")
    CairoMakie.heatmap!(ax2, abs.(img_pos2))

    display(fig)


    fig = Figure(size=(1000,500))

    ax1 = Axis(fig[1,1], title="pos")
    CairoMakie.heatmap!(ax1, angle.(img_pos))

    ax2 = Axis(fig[1,2], title="pos2")
    CairoMakie.heatmap!(ax2, angle.(img_pos2))

    display(fig)





    fig = Figure(size=(1000,500))

    ax1 = Axis(fig[1,1], title="pos2 pos")
    hm1 = CairoMakie.heatmap!(ax1, angle.(img_pos2) - angle.(img_pos))
    Colorbar(fig[1,2], hm1)

    display(fig)
end