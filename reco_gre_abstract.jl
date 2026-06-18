using MRIReco
using MRIFiles
using MRIReco.FFTW
using CairoMakie
using Statistics

# =========================
# Load Bruker raw data
# =========================

#newfov2 echo1
raw_path = "/workspace_QMRI/PROJECTS_DATA/2026_RECH_bruker_pulseq/data/exp_raw/2026_RECH_bruker_pulseq/1805/20260518_115921_PB_TEST_1805_PB_TEST_1805_1_1/37" #newfov2 echo1
#gre mre bi 4ts 2cyc
raw_path = "/workspace_QMRI/PROJECTS_DATA/2026_RECH_bruker_pulseq/data/exp_raw/2026_RECH_bruker_pulseq/1805/20260518_115921_PB_TEST_1805_PB_TEST_1805_1_1/14" #gre mre bi 4ts 2cyc
#1805 gre no mre 64
raw_path = "/workspace_QMRI/PROJECTS_DATA/2026_RECH_bruker_pulseq/data/exp_raw/2026_RECH_bruker_pulseq/1805/matin_antenne_rat/20260518_115921_PB_TEST_1805_PB_TEST_1805_1_1/11"   
#1805 matin
raw_path = "/workspace_QMRI/PROJECTS_DATA/2026_RECH_bruker_pulseq/data/exp_raw/2026_RECH_bruker_pulseq/1805/20260518_115921_PB_TEST_1805_PB_TEST_1805_1_1/40"   
#1805 aprem
raw_path = "/workspace_QMRI/PROJECTS_DATA/2026_RECH_bruker_pulseq/data/exp_raw/2026_RECH_bruker_pulseq/1805/aprem/20260518_160822_PB_TEST_1805_02_PB_TEST_1805_02_1_1/17"
#1905 1905_gre_mre_64 4ts 2cyc x (dwell bon)
raw_path = "/workspace_QMRI/PROJECTS_DATA/2026_RECH_bruker_pulseq/data/exp_raw/2026_RECH_bruker_pulseq/1905/20260519_113036_PB_TEST_1905_PB_TEST_1905_1_1/10"
#1905 20260519_gre_nomre_64
raw_path = "/workspace_QMRI/PROJECTS_DATA/2026_RECH_bruker_pulseq/data/exp_raw/2026_RECH_bruker_pulseq/1905/20260519_113036_PB_TEST_1905_PB_TEST_1905_1_1/11"
#1905 gre_trig mre 64 1000 4ts 2cyc
raw_path = "/workspace_QMRI/PROJECTS_DATA/2026_RECH_bruker_pulseq/data/exp_raw/2026_RECH_bruker_pulseq/1905/20260519_113036_PB_TEST_1905_PB_TEST_1905_1_1/13"
#1905 aprem gre nomre 64 Seq (sans dwell)
raw_path = "/workspace_QMRI/PROJECTS_DATA/2026_RECH_bruker_pulseq/data/exp_raw/2026_RECH_bruker_pulseq/1905/aprem/20260519_091512_ER_Canceropol_P3c_5x2Gy_day63_ER_Canceropol_P3c_5x2Gy_day63_1_1/20"
#1905 aprem gre mre bi 64 1000 4ts 2cyc x Seq (sans dwell)
raw_path = "/workspace_QMRI/PROJECTS_DATA/2026_RECH_bruker_pulseq/data/exp_raw/2026_RECH_bruker_pulseq/1905/aprem/20260519_091512_ER_Canceropol_P3c_5x2Gy_day63_ER_Canceropol_P3c_5x2Gy_day63_1_1/21"
#1905 gre testgre_nomre_128_seq
raw_path = "/workspace_QMRI/PROJECTS_DATA/2026_RECH_bruker_pulseq/data/exp_raw/2026_RECH_bruker_pulseq/1905/gre/20260519_172328_PB_TEST_1905_gre_PB_TEST_1905_gre_1_1/4"
#1905 gre FLASH
raw_path = "/workspace_QMRI/PROJECTS_DATA/2026_RECH_bruker_pulseq/data/exp_raw/2026_RECH_bruker_pulseq/1905/gre/20260519_172328_PB_TEST_1905_gre_PB_TEST_1905_gre_1_1/5"

#2005 gre testgre_nomre_128_seq_dwell
raw_path = "/workspace_QMRI/PROJECTS_DATA/2026_RECH_bruker_pulseq/data/exp_raw/2026_RECH_bruker_pulseq/2005/20260520_162702_PB_TEST_2005_gre_PB_TEST_2005_gre_1_1/10"
#2005 gre FLASH
raw_path = "/workspace_QMRI/PROJECTS_DATA/2026_RECH_bruker_pulseq/data/exp_raw/2026_RECH_bruker_pulseq/2005/20260520_162702_PB_TEST_2005_gre_PB_TEST_2005_gre_1_1/12"

#2105 GRE 
raw_path = "/workspace_QMRI/PROJECTS_DATA/2026_RECH_bruker_pulseq/20260522b/4"

#2205 gre no mre 
raw_path ="/workspace_QMRI/PROJECTS_DATA/2026_RECH_bruker_pulseq/8"

#2205 gre no mre 
raw_path ="/workspace_QMRI/PROJECTS_DATA/2026_RECH_bruker_pulseq/11"


raw_path = "/workspace_QMRI/PROJECTS_DATA/2026_RECH_bruker_pulseq/2205/9"
bruker = BrukerFile(raw_path)



test = recoData(bruker)


# Define complex data type based on acquisition word size
T = Complex{MRIFiles.acqWordSize(bruker)}

filename = joinpath(bruker.path, "rawdata.job0")

# =========================
# Extract acquisition parameters
# =========================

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
readout_length = 128
profile_length = readout_length * num_channels

# Number of ADC events (hardcoded here ? could be improved)
num_adc = 128

# =========================
# GRE MRE with 4timesteps 2cycles
# =========================
num_ts = 1
num_polarity = 1
#if nomre put to 1

# =========================
# Read raw k-space data
# =========================
raw_data = open(filename, "r") do io
    read!(io, Array{T,2}( undef, profile_length,num_adc*num_polarity*num_ts))
end

heatmap((abs.(raw_data[:,:])))

# Reshape into meaningful dimensions:
data = reshape(raw_data, 128, num_channels,128)
dat_perm = permutedims(data, (1, 3 ,2)) 
heatmap((abs.(dat_perm[:,:,1])))
data_fft = fftshift(fft(fftshift(dat_perm), [1, 2]))
heatmap(abs.(data_fft[:,:,1]))
# Combine channels using sum-of-squares
image_sos = sqrt.(sum(abs.(data_fft).^2, dims=3))
heatmap(abs.(image_sos[:,:,1,1,1]))
heatmap(angle.(data_fft[:,:,1]))