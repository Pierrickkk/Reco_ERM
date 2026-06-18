using MRIReco
using MRIFiles
using MRIReco.FFTW
using CairoMakie
using Statistics

# =========================
# Load Bruker raw data
# =========================
raw_path = "/workspace_QMRI/RAWDATA/2026_RECH_bruker_pulseq/20260505_164906_PB_TEST_0505_PB_TEST_0505_1_1/5" #nex 2
raw_path = "/workspace_QMRI/RAWDATA/2026_RECH_bruker_pulseq/20260505_164906_PB_TEST_0505_PB_TEST_0505_1_1/6" #nex 4
raw_path = "/workspace_QMRI/RAWDATA/2026_RECH_bruker_pulseq/20260506_122705_PB_TEST_0605_PB_TEST_0605_1_1/4" #nex 4
raw_path = "/workspace_QMRI/RAWDATA/2026_RECH_bruker_pulseq/20260506_122705_PB_TEST_0605_PB_TEST_0605_1_1/5" #MP2RAGE PAR2
raw_path = "/workspace_QMRI/RAWDATA/2026_RECH_bruker_pulseq/1205/20260512_091342_PB_TEST_1205_02_PB_TEST_1205_02_1_1/9" # nex1
raw_path = "/workspace_QMRI/RAWDATA/2026_RECH_bruker_pulseq/1205/20260512_091342_PB_TEST_1205_02_PB_TEST_1205_02_1_1/10" # nex2
raw_path = "/workspace_QMRI/RAWDATA/2026_RECH_bruker_pulseq/1205/20260512_091342_PB_TEST_1205_02_PB_TEST_1205_02_1_1/11" # nex4
raw_path = "/workspace_QMRI/RAWDATA/2026_RECH_bruker_pulseq/1205/20260512_091342_PB_TEST_1205_02_PB_TEST_1205_02_1_1/12" # GRE nomre notrig
raw_path = "/workspace_QMRI/PROJECTS_DATA/2026_RECH_bruker_pulseq/data/exp_raw/2026_RECH_bruker_pulseq/1805/20260518_115921_PB_TEST_1805_PB_TEST_1805_1_1/37"
raw_path = "/workspace_QMRI/PROJECTS_DATA/2026_RECH_bruker_pulseq/data/exp_raw/2026_RECH_bruker_pulseq/1805/20260518_115921_PB_TEST_1805_PB_TEST_1805_1_1/14"
raw_path = "/workspace_QMRI/PROJECTS_DATA/2026_RECH_bruker_pulseq/data/exp_raw/2026_RECH_bruker_pulseq/1805/20260518_115921_PB_TEST_1805_PB_TEST_1805_1_1/40"
raw_path = "/workspace_QMRI/PROJECTS_DATA/2026_RECH_bruker_pulseq/data/exp_raw/2026_RECH_bruker_pulseq/1805/aprem/20260518_160822_PB_TEST_1805_02_PB_TEST_1805_02_1_1/17"

bruker = BrukerFile(raw_path)

test = recoData(bruker)


# Define complex data type based on acquisition word size
T = Complex{MRIFiles.acqWordSize(bruker)}

filename = joinpath(bruker.path, "rawdata.job0")

# =========================
# Extract acquisition parameters
# =========================

acq_size = MRIFiles.acqSize(bruker)
matrix_size = MRIFiles.pvmMatrix(bruker)
anti_alias = MRIFiles.pvmAntiAlias(bruker)

# Apply anti-aliasing factor
matrix_size = round.(Int, matrix_size .* anti_alias)

# Ensure 3D matrix (pad if needed)
if length(matrix_size) < 3
    tmp = ones(Int, 3)
    tmp[1:length(matrix_size)] .= matrix_size
    matrix_size = tmp
end

# Receiver channels
num_channels = parse.(Int, bruker["PVM_EncNReceivers"])
num_available_channels = MRIFiles.pvmEncAvailReceivers(bruker)

# Readout parameters
#readout_length = acq_size[1]
readout_length = 64
profile_length = readout_length * num_channels

# Number of ADC events (hardcoded here ? could be improved)
num_adc = 64
# =========================
# Read raw k-space data
# =========================
raw_data = open(filename, "r") do io
    read!(io, Array{T,2}( undef, profile_length,64*2*4))
end

heatmap((abs.(raw_data[:,:])))
  # (readout*channels, ADC)
# Reshape into meaningful dimensions:
# (readout, channels, ADC, inversion)
data = reshape(raw_data, 64, num_channels, 2,64,:)
dat_perm = permutedims(data, (1, 4, 2 ,3 , 5)) 
kspace = fftshift(fft(fftshift(dat_perm), [1, 2]))
heatmap(abs.(kspace[:,:,1,1,4]))
# Combine channels using sum-of-squares
image_sos = sqrt.(sum(abs.(kspace).^2, dims=3))
heatmap(abs.(image_sos[:,:,1,1,1]))
# =========================


data = reshape(raw_data, 64, num_channels, num_adc)
data = reshape(raw_data, 64, 4,64, 2)
# Reorder dimensions for FFT:
# (readout, phase, channels, inversion)
data = permutedims(data, (1, 3, 2))
data = permutedims(data, (1, 3, 2, 4))  # (read, phase, chan, nex)
data_avg = dropdims(mean(data, dims=4), dims=4)
# =========================
# FFT reconstruction
# =========================
# Apply centered FFT along readout and phase dimensions
kspace = fftshift(fft(fftshift(data), [1, 2]))
heatmap(abs.(kspace[:,:,4]))
# Combine channels using sum-of-squares
image_sos = sqrt.(sum(abs.(kspace).^2, dims=3))

# =========================
# Visualization
# =========================
heatmap(abs.(data[:,:,2]))

# Quick view of one inversion
heatmap(image_sos[:, :,1])
heatmap(abs.(raw_data[:,:]))
heatmap(abs.(data_avg[:,:,1]))
## Full visualization (TI1 / TI2)
#fig = Figure()

#ax1 = Axis(fig[1, 1], title = "TI1")
#heatmap!(ax1, image_sos[:, :, 1], colormap = :grays)
#hidedecorations!(ax1)

#ax2 = Axis(fig[1, 2], title = "TI2")
#heatmap!(ax2, image_sos[:, :, ], colormap = :grays)
#hidedecorations!(ax2)

#fi