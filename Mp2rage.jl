# Reconstruction d'une séquence simple
using MRIReco, MRIFiles, MRIReco.FFTW


#2005 mp2rage
path_raw = "/workspace_QMRI/PROJECTS_DATA/2026_RECH_bruker_pulseq/data/exp_raw/2026_RECH_bruker_pulseq/2005/20260520_162702_PB_TEST_2005_gre_PB_TEST_2005_gre_1_1/13"

#2905 MP2RAGE gel
path_raw = "/workspace_QMRI/PROJECTS_DATA/2026_RECH_bruker_pulseq/data/exp_raw/2026_RECH_bruker_pulseq/2905/20260529_130310_PB_TEST_2905_PB_TEST_2905_1_1/16"

#2905 MP2RAGE MBR
path_raw = "/workspace_QMRI/PROJECTS_DATA/2026_RECH_bruker_pulseq/data/exp_raw/2026_RECH_bruker_pulseq/2905/20260529_162837_PB_TEST_2905_MBR_PB_TEST_2905_MBR_1_1/7"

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
                                NADC*2))
end

heatmap(abs.(I[:,:]))
I = reshape(I,128,numChannel,NADC,2)

I2 = permutedims(I,(1,3,2,4))

I3 = ifftshift(ifft(ifftshift(I2),[1,2]))

using CairoMakie
heatmap(abs.(I3[:,:,2,2]))

Isos = sqrt.(sum(abs.(I3).^2,dims=3))
heatmap(Isos[:,:,1,1])
heatmap(Isos[:,:,1,2])