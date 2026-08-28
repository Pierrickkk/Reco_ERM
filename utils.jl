# =========================
# FFT reconstruction
# =========================
function reconstruct_image(kspace)
    fftshift(
        fft(
            fftshift(kspace, (1,2)),
            (1,2)
        ),
        (1,2)
    )
end


# =========================
# Coil combination
# =========================
function sos(img)
    dropdims(
        sqrt.(sum(abs2.(img), dims=3)),
        dims=3
    )
end

# =========================
# read and return bruker rawdata.job0
# =========================
function read_bruker_raw(raw_path; readout_length, matrix_phase, etl=1, num_ts=1, num_polarity=1)

    bruker = BrukerFile(raw_path)

    T = Complex{MRIFiles.acqWordSize(bruker)}

    filename = joinpath(bruker.path, "rawdata.job0")

    num_channels = parse(Int, bruker["PVM_EncNReceivers"][1])

    profile_length = readout_length * num_channels

    nshots = Int(matrix_phase ÷ etl)

    total_adc = matrix_phase * num_ts * num_polarity

    raw_data = open(filename, "r") do io
        read!(
            io,
            Array{T,2}(
                undef,
                profile_length,
                total_adc
            )
        )
    end

    return raw_data, num_channels, T
end


# =========================
# phase gif for gre mre with different ts
# =========================

function make_phase_gif(phase_wrapped, phase_unwrapped, magnitude, outdir;
    fps=1,
    filename="Timesteps_phase.gif")

    n_ts = size(phase_wrapped, 3)
    output_path = joinpath(outdir, filename)

    fig = Figure(size=(1200, 400))

    title1 = Observable("Wrapped phase (t=1)")
    title2 = Observable("Unwrapped phase (t=1)")
    title3 = Observable("Magnitude (t=1)")

    ax1 = Axis(fig[1,1], title=title1)
    ax2 = Axis(fig[1,2], title=title2)
    ax3 = Axis(fig[1,3], title=title3)

    ph_wrapped   = Observable(phase_wrapped[:,:,1])
    ph_unwrapped = Observable(phase_unwrapped[:,:,1])
    mag          = Observable(magnitude[:,:,1])

    hm1 = CairoMakie.heatmap!(
        ax1,
        ph_wrapped;
        colormap=:RdBu,
        colorrange=(-0.75, 0.75)
    )

    hm2 = CairoMakie.heatmap!(
        ax2,
        ph_unwrapped;
        colormap=:RdBu,
        colorrange=(-0.75, 0.75)
    )

    hm3 = CairoMakie.heatmap!(
        ax3,
        mag;
        colormap=:viridis
    )

    Colorbar(fig[1,4], hm1, label="Phase (rad)")
    Colorbar(fig[1,5], hm3, label="Magnitude")

    record(fig, output_path, 1:n_ts; framerate=fps) do i

        ph_wrapped[]   = phase_wrapped[:,:,i]
        ph_unwrapped[] = phase_unwrapped[:,:,i]
        mag[]          = magnitude[:,:,i]

        title1[] = "Wrapped phase (ts=$i)"
        title2[] = "Unwrapped phase (ts=$i)"
        title3[] = "Magnitude (ts=$i)"
    end

    return output_path
end