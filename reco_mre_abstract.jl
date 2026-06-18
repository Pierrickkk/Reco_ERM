using MRIReco
using MRIFiles
using MRIReco.FFTW
using CairoMakie
using Statistics
using MriResearchTools  # contient romeo et romeoUnwrap

# =========================
# Load Bruker raw data
# =========================

#2105
raw_path = "/workspace_QMRI/PROJECTS_DATA/2026_RECH_bruker_pulseq/22"
#2105
raw_path = "/workspace_QMRI/PROJECTS_DATA/2026_RECH_bruker_pulseq/23"
#2105
raw_path = "/workspace_QMRI/PROJECTS_DATA/2026_RECH_bruker_pulseq/24"
#2105
raw_path = "/workspace_QMRI/PROJECTS_DATA/2026_RECH_bruker_pulseq/25"



##21 matin
##2105
raw_path = "/workspace_QMRI/PROJECTS_DATA/2026_RECH_bruker_pulseq/13"
##2105
raw_path = "/workspace_QMRI/PROJECTS_DATA/2026_RECH_bruker_pulseq/16"
#2105 nomre
raw_path = "/workspace_QMRI/PROJECTS_DATA/2026_RECH_bruker_pulseq/data/exp_raw/2026_RECH_bruker_pulseq/2105/20260521_105636_PB_TEST_2105_PB_TEST_2105_1_1/18"


#2005 gre nomre 128
raw_path = "/workspace_QMRI/PROJECTS_DATA/2026_RECH_bruker_pulseq/data/exp_raw/2026_RECH_bruker_pulseq/2005/20260520_173318_PB_TEST_2005_marc_PB_TEST_2005_marc_1_1/6"
#2005 gre nomre 128
raw_path = "/workspace_QMRI/PROJECTS_DATA/2026_RECH_bruker_pulseq/data/exp_raw/2026_RECH_bruker_pulseq/2005/20260520_173318_PB_TEST_2005_marc_PB_TEST_2005_marc_1_1/9"
#2005 mp2rage
raw_path = "/workspace_QMRI/PROJECTS_DATA/2026_RECH_bruker_pulseq/data/exp_raw/2026_RECH_bruker_pulseq/2005/20260520_162702_PB_TEST_2005_gre_PB_TEST_2005_gre_1_1/13"
#2005 gre mre uni 128 1TS 2yc
raw_path = "/workspace_QMRI/PROJECTS_DATA/2026_RECH_bruker_pulseq/data/exp_raw/2026_RECH_bruker_pulseq/2005/20260520_173318_PB_TEST_2005_marc_PB_TEST_2005_marc_1_1/20"
#2005 gre mre bi 128 4TS 2yc
raw_path = "/workspace_QMRI/PROJECTS_DATA/2026_RECH_bruker_pulseq/data/exp_raw/2026_RECH_bruker_pulseq/2005/20260520_173318_PB_TEST_2005_marc_PB_TEST_2005_marc_1_1/21"
#2005 gre FLASH
raw_path = "/workspace_QMRI/PROJECTS_DATA/2026_RECH_bruker_pulseq/data/exp_raw/2026_RECH_bruker_pulseq/2005/20260520_162702_PB_TEST_2005_gre_PB_TEST_2005_gre_1_1/12"


##2205
raw_path = "/workspace_QMRI/PROJECTS_DATA/2026_RECH_bruker_pulseq/data/exp_raw/2026_RECH_bruker_pulseq/2205/20260522_103245_PB_test_2205_PB_test_2205_1_1/14"



heatmap(angle.(data_fft[:,:,1,1,1]))
heatmap(angle.(data_fft[:,:,1,2,1]))
heatmap(angle.(data_fft[:,:,1,1,2]))
heatmap(angle.(data_fft[:,:,1,2,2]))
heatmap(angle.(data_fft[:,:,1,1,3]))
heatmap(angle.(data_fft[:,:,1,2,3]))
heatmap(angle.(data_fft[:,:,1,1,4]))
heatmap(angle.(data_fft[:,:,1,2,4]))

minus = data_fft[:,:,1,1,1] - data_fft[:,:,1,2,1]
heatmap(angle.(minus))


using NIfTI


#ni = NIVolume((phase_unwrapped))
#niwrite("phase_unwrapped.nii", ni)
#nimag = NIVolume(magnitude)
#niwrite("magnitude.nii", nimag)



#ni2 = niread("phase_unwrapped.nii")

test = niread("/workspace_QMRI/PROJECTS_DATA/2026_RECH_bruker_pulseq/reconstruction/magnitude.nii")

using NIfTI

ni = NIfTI.NIVolume(abs.(test))
niwrite("/workspace_QMRI/PROJECTS_DATA/2026_RECH_bruker_pulseq/reconstruction/test.nii",ni)

heatmap(test)
#0406 RaE 128 60mm ETL1 1000 1ts 7cyc
raw_path_0406_RARE_128_60_1000_etl1_1ts_7cyc = "/workspace_QMRI/PROJECTS_DATA/2026_RECH_bruker_pulseq/data/exp_raw/2026_RECH_bruker_pulseq/0406/20260604_171150_PB_TEST_0406_PB_TEST_0406_1_1/13"
# 1506 Pulseq GRE MRE
raw_path_1506_GRE_1000 = "/workspace_QMRI/PROJECTS_DATA/2026_RECH_bruker_pulseq/data/exp_raw/2026_RECH_bruker_pulseq/1506/20260615_161530_PB_TEST_1506_PB_TEST_1506_1_1/3"
# 1506 Pulseq GRE MRE x
raw_path_1506_GRE_500_x = "/workspace_QMRI/PROJECTS_DATA/2026_RECH_bruker_pulseq/data/exp_raw/2026_RECH_bruker_pulseq/1506/20260615_161530_PB_TEST_1506_PB_TEST_1506_1_1/9"
# 1506 Pulseq GRE MRE y
raw_path_1506_GRE_500_y = "/workspace_QMRI/PROJECTS_DATA/2026_RECH_bruker_pulseq/data/exp_raw/2026_RECH_bruker_pulseq/1506/20260615_161530_PB_TEST_1506_PB_TEST_1506_1_1/14"
# 1606 Pulseq GRE MRE
raw_path_1606_GRE_1000_y = "/workspace_QMRI/PROJECTS_DATA/2026_RECH_bruker_pulseq/data/exp_raw/2026_RECH_bruker_pulseq/1606/20260616_135155_PB_TESTGEL_1606_PB_TESTGEL_1606_1_1/24"

#1606 PULSEQ GRE MRE Souris
raw_path_1606_souris = "/workspace_QMRI/PROJECTS_DATA/2026_RECH_bruker_pulseq/data/exp_raw/2026_RECH_bruker_pulseq/1606/20260616_165802_PB_TEST_SOURIS_1606_PB_TEST_SOURIS_1606_1_1/29"

function reconstruct_gre_mre(
    raw_path;
    readout_length = 128,
    matrix_phase   = 128,
    num_ts         = 1,
    num_polarity   = 2,
    channel_phase  = 1
)

    bruker = BrukerFile(raw_path)

    T = Complex{MRIFiles.acqWordSize(bruker)}

    filename = joinpath(bruker.path, "rawdata.job0")

    num_channels = parse(Int, bruker["PVM_EncNReceivers"][1])

    profile_length = readout_length * num_channels

    total_adc = matrix_phase * num_polarity * num_ts

    # =====================================================
    # Read raw data
    # =====================================================

    raw_data = open(filename, "r") do io
        read!(
            io,
            Array{T,2}(undef,
                       profile_length,
                       total_adc)
        )
    end

    # =====================================================
    # Reshape
    #
    # (RO*Coils , Phase*Polarity*TS)
    #
    # ->
    #
    # (RO, Coil, Polarity, Phase, TS)
    # =====================================================

    data = reshape(
        raw_data,
        readout_length,
        num_channels,
        num_polarity,
        matrix_phase,
        num_ts
    )

    data = permutedims(
        data,
        (1,4,2,3,5)
    )

    # =====================================================
    # FFT
    # =====================================================

    img_fft = fftshift(
        fft(
            fftshift(data,(1,2)),
            (1,2)
        ),
        (1,2)
    )

    # =====================================================
    # SOS magnitude
    # =====================================================

    img_sos = sqrt.(sum(abs2.(img_fft), dims=3))

    img_sos = dropdims(img_sos, dims=3)

    # =====================================================
    # Phase MRE
    # =====================================================

    if num_polarity < 2
        error("Phase extraction requires num_polarity = 2")
    end

    img_pos = img_fft[:,:,channel_phase,1,1]
    img_neg = img_fft[:,:,channel_phase,2,1]

    phase_wrapped = angle.(img_pos .* conj.(img_neg))

    magnitude = abs.(img_pos) .+ abs.(img_neg)

    phase_unwrapped = romeo(
        phase_wrapped;
        mag = magnitude
    )

    return (
        img_sos,
        img_fft,
        phase_wrapped,
        phase_unwrapped,
        magnitude
    )
end
Path_gre = raw_path_1606_souris
img_sos, img_fft, phase_wrapped, phase_unwrapped, magnitude = reconstruct_gre_mre(Path_gre,readout_length = 96,matrix_phase=96)

heatmap(abs.(img_sos[:,:,2]))

fig = Figure(resolution=(1200, 400))
ax1 = Axis(fig[1,1], title="Phase wrappée")
ax2 = Axis(fig[1,3], title="ROMEO unwrappée")
ax3 = Axis(fig[1,4], title="Magnitude")
hm1 = heatmap!(ax1, phase_wrapped,   colormap=:RdBu, colorrange=(-0.75, 0.75))
Colorbar(fig[1,2], hm1)
heatmap!(ax2, phase_unwrapped, colormap=:RdBu, colorrange=(-0.75, 0.75))
hm = heatmap!(ax3, magnitude,  colormap=:viridis)
Colorbar(fig[1,5], hm)
display(fig)
save(Path_gre * "/phase_mre.png", fig)
