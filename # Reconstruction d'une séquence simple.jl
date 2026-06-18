# Reconstruction d'une séquence simple
using MRIReco, MRIFiles, MRIReco.FFTW

path_raw = "/workspace_QMRI/RAWDATA/2026_RECH_bruker_pulseq/20260407_092737_AT_test01_AT_test01_1_1/30"

b = BrukerFile(path_raw)

T = Complex{MRIFiles.acqWordSize(b)}
filename = joinpath(b.path, "rawdata.job0")

MRIFiles.acqSize(b)
b["PVM_SPackArrNSlices"]
b["PVM_NRepetitions"]
b["PVM_NAverages"]
b["PVM_InversionTime"]
b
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
readoutLength = MRIFiles.acqSize(b)[1]
profileLength = readoutLength*numChannel 
#MRIFiles.acqSize(b)[1] #Int((ceil(N[1]*numChannel*sizeof(dtype)/1024))*1024/sizeof(dtype)) # number of points + zeros

NADC = 128

I = open(filename,"r") do fd
read!(fd,Array{T,3}(undef, profileLength,
                        NADC,
                        2))
end

I = reshape(I,128,numChannel, NADC,2)

I2 = permutedims(I,(1,3,2,4))

I3 = fftshift(fft(fftshift(I2),[1,2]))

using CairoMakie
Isos = sqrt.(sum(abs.(I3).^2,dims=3))
heatmap(Isos[:,:,1,2])
shape(I3)


begin
    f=Figure()
    ax = Axis(f[1,1],title="TI1")
    heatmap!(ax,Isos[:,:,1,1],colormap =:grays)
    hidedecorations!(ax)
    ax = Axis(f[1,2],title="TI2")
    heatmap!(ax,Isos[:,:,1,2],colormap=:grays)
    hidedecorations!(ax)
    f
end
using NIfTI


