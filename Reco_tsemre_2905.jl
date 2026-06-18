using MRIReco
using MRIFiles
using MRIReco.FFTW
using CairoMakie
using Statistics
using LinearAlgebra
using MriResearchTools 


#2205 tse 
raw_path_tse = "/workspace_QMRI/PROJECTS_DATA/2026_RECH_bruker_pulseq/data/exp_raw/2026_RECH_bruker_pulseq/2205/20260522_124012_PB_test_2205b_PB_test_2205b_1_1/17"
# =========================================================
# Paths GEL 2905
# =========================================================

# Pulseq MP2RAGE
raw_path_mp = "/workspace_QMRI/PROJECTS_DATA/2026_RECH_bruker_pulseq/data/exp_raw/2026_RECH_bruker_pulseq/2905/20260529_130310_PB_TEST_2905_PB_TEST_2905_1_1/16"

# Pulseq 2905_mre_bi_128_1000_2ts_10cyc (sans excitation)
raw_path_2905_mre_bi_128_1000_2ts_10cyc = "/workspace_QMRI/PROJECTS_DATA/2026_RECH_bruker_pulseq/data/exp_raw/2026_RECH_bruker_pulseq/2905/20260529_130310_PB_TEST_2905_PB_TEST_2905_1_1/17"

# Pulseq 2905_mre_bi_128_1000_2ts_10cyc (avec excitation)
raw_path_2905_mre_bi_128_500_2ts_10cyc_ex = "/workspace_QMRI/PROJECTS_DATA/2026_RECH_bruker_pulseq/data/exp_raw/2026_RECH_bruker_pulseq/2905/20260529_130310_PB_TEST_2905_PB_TEST_2905_1_1/19"

# Pulseq 2905_mre_bi_128_500_2ts_10cyc (avec excitation)
raw_path_2905_mre_bi_128_500_2ts_10cyc = "/workspace_QMRI/PROJECTS_DATA/2026_RECH_bruker_pulseq/data/exp_raw/2026_RECH_bruker_pulseq/2905/20260529_130310_PB_TEST_2905_PB_TEST_2905_1_1/22"

# Pulseq 2905_mre_bi_128_500_2ts_5cyc (avec excitation)
raw_path_2905_mre_bi_128_500_2ts_5cyc_ex = "/workspace_QMRI/PROJECTS_DATA/2026_RECH_bruker_pulseq/data/exp_raw/2026_RECH_bruker_pulseq/2905/20260529_130310_PB_TEST_2905_PB_TEST_2905_1_1/23"

# =========================================================
# Paths Mouse Brain 2905
# =========================================================
# Pulseq MP2RAGE
raw_path_mp = "/workspace_QMRI/PROJECTS_DATA/2026_RECH_bruker_pulseq/data/exp_raw/2026_RECH_bruker_pulseq/2905/20260529_162837_PB_TEST_2905_MBR_PB_TEST_2905_MBR_1_1/7"

# Pulseq MRERARE 128 30mm 1000 ETL1 TR1000 TE20 (bof)
raw_path_RARE_128_30_1000_etl1 = "/workspace_QMRI/PROJECTS_DATA/2026_RECH_bruker_pulseq/data/exp_raw/2026_RECH_bruker_pulseq/2905/20260529_162837_PB_TEST_2905_MBR_PB_TEST_2905_MBR_1_1/8"

# Pulseq MRERARE 128 30mm 1000 ETL8 TR1000 TE20(bof)
raw_path_RARE_128_30_1000_etl8 = "/workspace_QMRI/PROJECTS_DATA/2026_RECH_bruker_pulseq/data/exp_raw/2026_RECH_bruker_pulseq/2905/20260529_162837_PB_TEST_2905_MBR_PB_TEST_2905_MBR_1_1/10"

# Pulseq 2905 RARE 128 30mm 1000 ETL1 1ts 6cyc TR1000 TE20
raw_path_RARE_128_30_1000_etl1_1ts_6cyc = "/workspace_QMRI/PROJECTS_DATA/2026_RECH_bruker_pulseq/data/exp_raw/2026_RECH_bruker_pulseq/2905/20260529_162837_PB_TEST_2905_MBR_PB_TEST_2905_MBR_1_1/11"

# Pulseq 2905 RARE 128 30mm 1000 ETL1 1ts 7cyc TR1000 TE20
raw_path_RARE_128_30_1000_etl1_1ts_7cyc = "/workspace_QMRI/PROJECTS_DATA/2026_RECH_bruker_pulseq/data/exp_raw/2026_RECH_bruker_pulseq/2905/20260529_162837_PB_TEST_2905_MBR_PB_TEST_2905_MBR_1_1/12"

# Pulseq 2905 RARE 128 30mm 1000 ETL8 1ts 3cyc TR1000 TE20
raw_path_RARE_128_30_1000_etl8_1ts_3cyc = "/workspace_QMRI/PROJECTS_DATA/2026_RECH_bruker_pulseq/data/exp_raw/2026_RECH_bruker_pulseq/2905/20260529_162837_PB_TEST_2905_MBR_PB_TEST_2905_MBR_1_1/13"

# Pulseq 2905 RARE 128 30mm 1000 ETL8 1ts 6cyc TR1000 TE20
raw_path_RARE_128_30_1000_etl8_1ts_6cyc = "/workspace_QMRI/PROJECTS_DATA/2026_RECH_bruker_pulseq/data/exp_raw/2026_RECH_bruker_pulseq/2905/20260529_162837_PB_TEST_2905_MBR_PB_TEST_2905_MBR_1_1/14"


# Pulseq 2905 RARE 128 30mm 500 ETL8 1ts 3cyc TR1000 TE20
raw_path_RARE_128_30_500_etl8_1ts_3cyc = "/workspace_QMRI/PROJECTS_DATA/2026_RECH_bruker_pulseq/data/exp_raw/2026_RECH_bruker_pulseq/2905/20260529_162837_PB_TEST_2905_MBR_PB_TEST_2905_MBR_1_1/15"

# Pulseq 2905 RARE 128 30mm 500 ETL1 1ts 3cyc TR1000 TE20
raw_path_RARE_128_30_500_etl1_1ts_3cyc = "/workspace_QMRI/PROJECTS_DATA/2026_RECH_bruker_pulseq/data/exp_raw/2026_RECH_bruker_pulseq/2905/20260529_162837_PB_TEST_2905_MBR_PB_TEST_2905_MBR_1_1/17"
# Pulseq 2905 RARE 128 30mm 500 ETL8 1ts 3cyc TR1000 TE20
raw_path_RARE_128_30_500_etl8_1ts_3cyc_2 = "/workspace_QMRI/PROJECTS_DATA/2026_RECH_bruker_pulseq/data/exp_raw/2026_RECH_bruker_pulseq/2905/20260529_162837_PB_TEST_2905_MBR_PB_TEST_2905_MBR_1_1/19"


# ============
# 0406 GEl excitation
# ==============
#0406 RaE 128 60mm ETL1 1000 1ts 7cyc
raw_path_0406_RARE_128_60_1000_etl1_1ts_7cyc = "/workspace_QMRI/PROJECTS_DATA/2026_RECH_bruker_pulseq/data/exp_raw/2026_RECH_bruker_pulseq/0406/20260604_171150_PB_TEST_0406_PB_TEST_0406_1_1/10"


# =========================================================
# 1506 GEL excitation
# =========================================================
# Pulseq GRE MRE
raw_path_1506_GRE_1000 = "/workspace_QMRI/PROJECTS_DATA/2026_RECH_bruker_pulseq/data/exp_raw/2026_RECH_bruker_pulseq/1506/20260615_161530_PB_TEST_1506_PB_TEST_1506_1_1/3"
# Bruker nc EPI 1000
raw_path_1506_EPI_1000 = "/workspace_QMRI/PROJECTS_DATA/2026_RECH_bruker_pulseq/data/exp_raw/2026_RECH_bruker_pulseq/1506/20260615_161530_PB_TEST_1506_PB_TEST_1506_1_1/4"
# Pulseq RARE MRE 1000 ETL1 1ts 7cyc
raw_path_1506_RARE_1000_ETL1_1ts_7cyc = "/workspace_QMRI/PROJECTS_DATA/2026_RECH_bruker_pulseq/data/exp_raw/2026_RECH_bruker_pulseq/1506/20260615_161530_PB_TEST_1506_PB_TEST_1506_1_1/5"
# Pulseq RARE MRE 1000 ETL2 1ts 7cyc
raw_path_1506_RARE_1000_ETL2_1ts_7cyc = "/workspace_QMRI/PROJECTS_DATA/2026_RECH_bruker_pulseq/data/exp_raw/2026_RECH_bruker_pulseq/1506/20260615_161530_PB_TEST_1506_PB_TEST_1506_1_1/6"
# Pulseq RARE MRE 1000 ETL8 1ts 7cyc
raw_path_1506_RARE_1000_ETL8_1ts_7cyc = "/workspace_QMRI/PROJECTS_DATA/2026_RECH_bruker_pulseq/data/exp_raw/2026_RECH_bruker_pulseq/1506/20260615_161530_PB_TEST_1506_PB_TEST_1506_1_1/11"
# Pulseq RARE MRE 1000 ETL8 1ts 4cyc
raw_path_1506_RARE_1000_ETL8_1ts_4cyc = "/workspace_QMRI/PROJECTS_DATA/2026_RECH_bruker_pulseq/data/exp_raw/2026_RECH_bruker_pulseq/1506/20260615_161530_PB_TEST_1506_PB_TEST_1506_1_1/12"

# PASSAGE À 500 Hz
# Pulseq GRE MRE x
raw_path_1506_GRE_500_x = "/workspace_QMRI/PROJECTS_DATA/2026_RECH_bruker_pulseq/data/exp_raw/2026_RECH_bruker_pulseq/1506/20260615_161530_PB_TEST_1506_PB_TEST_1506_1_1/9"
# Pulseq GRE MRE y
raw_path_1506_GRE_500_y = "/workspace_QMRI/PROJECTS_DATA/2026_RECH_bruker_pulseq/data/exp_raw/2026_RECH_bruker_pulseq/1506/20260615_161530_PB_TEST_1506_PB_TEST_1506_1_1/14"
# Bruker nc EPI 500
raw_path_1506_EPI_500 = "/workspace_QMRI/PROJECTS_DATA/2026_RECH_bruker_pulseq/data/exp_raw/2026_RECH_bruker_pulseq/1506/20260615_161530_PB_TEST_1506_PB_TEST_1506_1_1/13"
# Pulseq RARE MRE 500 ETL1 1ts 3cyc
raw_path_1506_RARE_500_ETL1_1ts_3cyc = "/workspace_QMRI/PROJECTS_DATA/2026_RECH_bruker_pulseq/data/exp_raw/2026_RECH_bruker_pulseq/1506/20260615_161530_PB_TEST_1506_PB_TEST_1506_1_1/15"
# Pulseq RARE MRE 500 ETL2 1ts 3cyc
raw_path_1506_RARE_500_ETL2_1ts_3cyc = "/workspace_QMRI/PROJECTS_DATA/2026_RECH_bruker_pulseq/data/exp_raw/2026_RECH_bruker_pulseq/1506/20260615_161530_PB_TEST_1506_PB_TEST_1506_1_1/16"
# Pulseq RARE MRE 500 ETL8 1ts 3cyc
raw_path_1506_RARE_500_ETL8_1ts_3cyc = "/workspace_QMRI/PROJECTS_DATA/2026_RECH_bruker_pulseq/data/exp_raw/2026_RECH_bruker_pulseq/1506/20260615_161530_PB_TEST_1506_PB_TEST_1506_1_1/18"

# Pulseq RARE 1606
raw_path_1606 = "/workspace_QMRI/PROJECTS_DATA/2026_RECH_bruker_pulseq/data/exp_raw/2026_RECH_bruker_pulseq/1606/20260616_135155_PB_TESTGEL_1606_PB_TESTGEL_1606_1_1/27"

#1606 PULSEQ RARE MRE Souris
raw_path_1606_souris = "/workspace_QMRI/PROJECTS_DATA/2026_RECH_bruker_pulseq/data/exp_raw/2026_RECH_bruker_pulseq/1606/20260616_165802_PB_TEST_SOURIS_1606_PB_TEST_SOURIS_1606_1_1/20"


# =========================================================
# Reconstruction MP2RAGE Bruker
# =========================================================

function reconstruct_mp2rage(raw_path;
                             readout_length=128,
                             num_phase=128,
                             num_TI=2)

    bruker = BrukerFile(raw_path)

    T = Complex{MRIFiles.acqWordSize(bruker)}

    filename = joinpath(bruker.path, "rawdata.job0")

    num_channels = parse(Int, bruker["PVM_EncNReceivers"][1])

    profile_length = readout_length * num_channels

    # =====================================================
    # Read raw data
    # =====================================================

    raw_data = open(filename, "r") do io
        read!(io,
            Array{T,2}(undef,
                       profile_length,
                       num_phase*num_TI))
    end

    # =====================================================
    # Reshape
    #
    # raw_data :
    # (readout*channels , phase*TI)
    #
    # -->
    #
    # (readout , channels , TI , phase)
    # =====================================================

    data = reshape(
        raw_data,
        readout_length,
        num_channels,
        num_phase,
        num_TI
    )

    # =====================================================
    # Reorder
    #
    # (readout , phase , channels , TI)
    # =====================================================

    data = permutedims(data, (1,3,2,4))

    # =====================================================
    # FFT
    # =====================================================

    img_raw = fftshift(
                fft(
                    fftshift(data),
                    [1,2]
                )
             )

    # =====================================================
    # Sum-of-squares
    # =====================================================

    image_sos = sqrt.(sum(abs.(img_raw).^2, dims=3))

    return dropdims(image_sos, dims=3)
end

# =========================================================
# Load image
# =========================================================

img_mp2rage = reconstruct_mp2rage(raw_path_mp)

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








function reconstruct_rare_mre(raw_path;
    readout_length = 128,
    matrix_phase   = 128,
    etl            = 1,
    num_ts         = 1,
    num_polarity   = 2)

    bruker = BrukerFile(raw_path)

    T = Complex{MRIFiles.acqWordSize(bruker)}

    filename = joinpath(bruker.path, "rawdata.job0")

    num_channels = parse(Int, bruker["PVM_EncNReceivers"][1])

    profile_length = readout_length * num_channels

    nshots = Int(matrix_phase ÷ etl)

    total_adc = matrix_phase * num_ts * num_polarity

    raw_data = open(filename, "r") do io
        read!(io,
            Array{T,2}(undef,
                profile_length,
                total_adc))
    end

    # =====================================================
    # reshape
    # =====================================================

    

    data = reshape(
            raw_data,
            readout_length,
            num_channels,
            etl,
            num_polarity,
            nshots,
            num_ts
        )

    data = permutedims(data, (1,3,2,4,5,6))

    # =====================================================
    # Reconstruction du k-space complet
    # =====================================================

    kspace = zeros(
        ComplexF64,
        readout_length,
        matrix_phase,
        num_channels,
        num_ts,
        num_polarity
    )



    #for ts = 1:num_ts
    #    for pol = 1:num_polarity
    #        for shot = 1:nshots
    #            for echo = 1:etl
    #                #ky = (shot-1)*etl + echo
    #                ky = shot + (echo-1)*nshots 
    #                kspace[:,ky,:,ts,pol] .=
    #                    data[:,:,pol,echo,shot,ts]
    #            end
    #        end
    #    end
    #end


    for echo = 1:etl
        for pol = 1:num_polarity
            for shot = 1:nshots
                for ts = 1:num_ts

                    ky = shot + (echo-1)*nshots

                    kspace[:,ky,:,ts,pol] .=
                        data[:,echo,:,pol,shot,ts]

                end
            end
        end
    end
    heatmap(log.(abs.(kspace[:,:,1,1,1]) .+ 1))
    # =====================================================
    # FFT
    # =====================================================

    img_fft = fftshift(
            fft(
                fftshift(kspace, (1,2)),
                (1,2)
            ),
            (1,2)
          )

    img_sos = sqrt.(sum(abs.(img_fft).^2, dims=3))

    img_sos = dropdims(img_sos, dims=3)

    return img_sos, img_fft, raw_data, kspace,data
end

path_rare = raw_path_1606
img_tse, img_fft, raw_data, kspace, data = reconstruct_rare_mre(path_rare; num_polarity=2, etl=8)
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
save(path_rare * "/magnitude.png", fig)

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
save(path_rare * "/pos_neg.png", fig)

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
save(path_rare * "/phase_mre.png", fig)









function reconstruct_tse(raw_path;
    readout_length = 128,
    matrix_phase   = 128,
    etl            = 8)

    bruker = BrukerFile(raw_path)

    T = Complex{MRIFiles.acqWordSize(bruker)}

    filename = joinpath(bruker.path, "rawdata.job0")

    num_channels = parse(Int, bruker["PVM_EncNReceivers"][1])

    profile_length = readout_length * num_channels

    nshots = matrix_phase ÷ etl

    # =====================================================
    # Read raw data
    # =====================================================

    raw_data = open(filename, "r") do io
        read!(
            io,
            Array{T,2}(
                undef,
                profile_length,
                matrix_phase
            )
        )
    end

    # =====================================================
    # (readout*chan , adc)
    # ->
    # (readout , chan , echo , shot)
    # =====================================================

    data = reshape(
        raw_data,
        readout_length,
        num_channels,
        etl,
        nshots
    )

    # =====================================================
    # Rebuild ordered k-space
    # =====================================================

    kspace = zeros(
        ComplexF64,
        readout_length,
        matrix_phase,
        num_channels
    )

    for shot in 1:nshots
        for echo in 1:etl

            ky = shot + (echo-1)*nshots

            kspace[:,ky,:] .=
                data[:,:,echo,shot]

        end
    end

    # =====================================================
    # FFT
    # =====================================================

    img_fft = fftshift(
        fft(
            fftshift(kspace, (1,2)),
            (1,2)
        ),
        (1,2)
    )

    img_sos = sqrt.(sum(abs2.(img_fft), dims=3))

    return dropdims(img_sos,dims=3),
           img_fft,
           kspace,
           raw_data
end
img_tse,img_fft,kspace,raw_data = reconstruct_tse(raw_path_tse)
heatmap(abs.(raw_data[:,:]))
heatmap(abs.(kspace[:,:,1]))
heatmap(abs.(img_tse[:,:]))


