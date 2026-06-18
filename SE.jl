# Reconstruction d'une séquence simple
using MRIReco, MRIFiles, MRIReco.FFTW


#2005 mp2rage
path_raw = "/workspace_QMRI/PROJECTS_DATA/2026_RECH_bruker_pulseq/7"


#2205 mp2rage
path_raw = "/workspace_QMRI/PROJECTS_DATA/2026_RECH_bruker_pulseq/7"

#SE Dwell
path_raw="/workspace_QMRI/PROJECTS_DATA/2026_RECH_bruker_pulseq/data/exp_raw/2026_RECH_bruker_pulseq/2205/20260522_103245_PB_test_2205_PB_test_2205_1_1/6"

#SE Dwell
path_raw="/workspace_QMRI/PROJECTS_DATA/2026_RECH_bruker_pulseq/data/exp_raw/2026_RECH_bruker_pulseq/2205/20260522_124012_PB_test_2205b_PB_test_2205b_1_1/6"
b = BrukerFile(path_raw)



T = Complex{MRIFiles.acqWordSize(b)}
filename = joinpath(b.path, "rawdata.job0")

N = MRIFiles.pvmMatrix(b)
factor_AntiAlias = MRIFiles.pvmAntiAlias(b)

N = round.(Int,N .* factor_AntiAlias)

if length(N) < 3
    N_ = ones(Int,3)
    N_[1:length(N)] .= N
    N = N_
end

numChannel = parse.(Int,b["PVM_EncNReceivers"])
numAvailableChannel = MRIFiles.pvmEncAvailReceivers(b)
readoutLength =128
profileLength = readoutLength*numChannel #MRIFiles.acqSize(b)[1] #Int((ceil(N[1]*numChannel*sizeof(dtype)/1024))*1024/sizeof(dtype)) # number of points + zeros

NADC = 128

I = open(filename,"r") do fd
read!(fd,Array{T,2}(undef, profileLength,
                                NADC))
end

heatmap(abs.(I[:,:]))
I = reshape(I,128,numChannel,NADC)

I2 = permutedims(I,(1,3,2))

I3 = ifftshift(ifft(ifftshift(I2),[1,2]))

using CairoMakie
heatmap(abs.(I3[:,:,4]))

Isos = sqrt.(sum(abs.(I3).^2,dims=3))
heatmap(Isos[:,:,1])



