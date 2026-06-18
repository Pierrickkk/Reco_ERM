using MRIReco
using MRIFiles
using MRIReco.FFTW
using CairoMakie
using Statistics
using LinearAlgebra

# =========================================================
# Paths
# =========================================================

# Pulseq GRE
raw_path_seq = "/workspace_QMRI/PROJECTS_DATA/2026_RECH_bruker_pulseq/data/exp_raw/2026_RECH_bruker_pulseq/2005/20260520_162702_PB_TEST_2005_gre_PB_TEST_2005_gre_1_1/10"

# Bruker FLASH
raw_path_flash = "/workspace_QMRI/PROJECTS_DATA/2026_RECH_bruker_pulseq/data/exp_raw/2026_RECH_bruker_pulseq/2005/20260520_162702_PB_TEST_2005_gre_PB_TEST_2005_gre_1_1/12"


# =========================================================
# Reconstruction function
# =========================================================

function reconstruct_bruker(raw_path; readout_length=128, num_adc=128)

    bruker = BrukerFile(raw_path)

    T = Complex{MRIFiles.acqWordSize(bruker)}

    filename = joinpath(bruker.path, "rawdata.job0")

    num_channels = parse(Int, bruker["PVM_EncNReceivers"][1])

    profile_length = readout_length * num_channels

    raw_data = open(filename, "r") do io
        read!(io, Array{T,2}(undef, profile_length, num_adc))
    end

    data = reshape(raw_data, readout_length, num_channels, num_adc)

    dat_perm = permutedims(data, (1,3,2))

    data_fft = fftshift(
                    fft(
                        fftshift(dat_perm),
                        [1,2]
                    )
                )

    image_sos = sqrt.(sum(abs.(data_fft).^2, dims=3))

    return dropdims(image_sos, dims=3)
end


# =========================================================
# Load images
# =========================================================

img_seq   = reconstruct_bruker(raw_path_seq)
img_flash = reconstruct_bruker(raw_path_flash)

# =========================================================
# ALIGNMENT
# =========================================================
# Sequence is mirrored along Y axis

img_seq_aligned = reverse(img_seq, dims=1)

# Normalize
img_seq_aligned ./= maximum(img_seq_aligned)
img_flash       ./= maximum(img_flash)

# =========================================================
# ROI DEFINITIONS
# =========================================================
# Adjust if needed

# Signal ROI
signal_roi = (
    45:85,
    45:85
)

# Background noise ROI
noise_roi = (
    1:20,
    1:20
)

# Second tissue ROI for CNR
contrast_roi = (
    90:115,
    45:75
)

# =========================================================
# Metrics function
# =========================================================

function compute_metrics(img, signal_roi, noise_roi, contrast_roi)

    signal = img[signal_roi...]
    noise  = img[noise_roi...]
    contrast = img[contrast_roi...]

    mean_signal = mean(signal)
    mean_noise  = mean(noise)
    std_noise   = std(noise)

    mean_contrast = mean(contrast)

    # SNR
    snr = mean_signal / std_noise

    # CNR
    cnr = abs(mean_signal - mean_contrast) / std_noise

    return (
        snr = snr,
        cnr = cnr,
        mean_signal = mean_signal,
        mean_contrast = mean_contrast,
        std_noise = std_noise
    )
end

metrics_seq = compute_metrics(
    img_seq_aligned,
    signal_roi,
    noise_roi,
    contrast_roi
)

metrics_flash = compute_metrics(
    img_flash,
    signal_roi,
    noise_roi,
    contrast_roi
)

# =========================================================
# PRINT RESULTS
# =========================================================

println("========== Pulseq GRE ==========")
println("SNR = ", metrics_seq.snr)
println("CNR = ", metrics_seq.cnr)

println()

println("========== Bruker FLASH ==========")
println("SNR = ", metrics_flash.snr)
println("CNR = ", metrics_flash.cnr)

# =========================================================
# VISUALIZATION
# =========================================================

fig = Figure(size=(1200,600))

ax1 = Axis(fig[1,1], title="Pulseq GRE aligned")
heatmap!(ax1, img_seq_aligned)

# Signal ROI
rect1 = Rect(
    signal_roi[2].start,
    signal_roi[1].start,
    length(signal_roi[2]),
    length(signal_roi[1])
)
wireframe!(ax1, rect1)

# Noise ROI
rect2 = Rect(
    noise_roi[2].start,
    noise_roi[1].start,
    length(noise_roi[2]),
    length(noise_roi[1])
)
wireframe!(ax1, rect2)

# Contrast ROI
rect3 = Rect(
    contrast_roi[2].start,
    contrast_roi[1].start,
    length(contrast_roi[2]),
    length(contrast_roi[1])
)
#wireframe!(ax1, rect3)

ax2 = Axis(fig[1,2], title="Bruker FLASH")
heatmap!(ax2, img_flash)

wireframe!(ax2, rect1)
wireframe!(ax2, rect2)
#wireframe!(ax2, rect3)

display(fig)

# =========================================================
# Plot comparison
# =========================================================

# Difference map
diff_map = abs.(img_seq_aligned .- img_flash)

fig = Figure(size=(1400,500))

ax1 = Axis(fig[1,1], title="Pulseq GRE")
hm1 = heatmap!(ax1, img_seq_aligned)
Colorbar(fig[2,1], hm1, vertical=false)

ax2 = Axis(fig[1,2], title="Bruker FLASH")
hm2 = heatmap!(ax2, img_flash)
Colorbar(fig[2,2], hm2, vertical=false)

ax3 = Axis(fig[1,3], title="Absolute Difference")
hm3 = heatmap!(ax3, diff_map)
Colorbar(fig[2,3], hm3, vertical=false)

display(fig)