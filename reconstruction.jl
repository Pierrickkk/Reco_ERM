# =========================================================
# MRI reconstruction layer
# (depends on utils.jl only)
# =========================================================


# =========================================================
# RARE / MRE reconstruction
# =========================================================

function reconstruct_rare_mre(raw_path;
    readout_length = 128,
    matrix_phase   = 128,
    etl            = 1,
    num_ts         = 1,
    num_polarity   = 2,
    channel_phase  = 1)

    # -------------------------
    # derived parameters
    # -------------------------
    nshots = Int(matrix_phase ÷ etl)

    pe_steps = collect(1:(etl * nshots)) .- 0.5 * etl * nshots .- 1

    if iseven(etl)
        pe_steps = circshift(pe_steps, -round(Int, nshots / 2))
    end

    pe_order = reshape(pe_steps, nshots, etl)
  
    # -------------------------
    # load raw data (IO layer in utils.jl)
    # -------------------------
    raw_data, num_channels, _ = read_bruker_raw(
        raw_path;
        readout_length=readout_length,
        matrix_phase=matrix_phase,
        etl=etl,
        num_ts=num_ts,
        num_polarity=num_polarity
    ) 

    # -------------------------
    # reshape raw stream
    # -------------------------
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
    # (RO, ETL, COIL, POL, SHOT, TS)

    # -------------------------
    # k-space allocation
    # -------------------------
    kspace = zeros(
        ComplexF64,
        readout_length,
        matrix_phase,
        num_channels,
        num_ts,
        num_polarity
    )

    ky_center = (matrix_phase ÷ 2) + 1
    # -------------------------
    # fill k-space
    # -------------------------
    for echo = 1:etl
        for pol = 1:num_polarity
            for shot = 1:nshots
                for ts = 1:num_ts

                    #ky = shot + (echo-1)*nshots
                    ky = Int(pe_order[shot, echo] + ky_center)
                    kspace[:,ky,:,ts,pol] .=
                        data[:,echo,:,pol,shot,ts]

                end
            end
        end
    end

    # -------------------------
    # image reconstruction (utils.jl)
    # -------------------------
    img_fft = reconstruct_image(kspace)

    # -------------------------
    # coil combination (utils.jl)
    # -------------------------
    img_sos = sos(img_fft)

    if num_polarity < 2
        # error("Phase extraction requires num_polarity = 2")
        return img_sos, img_fft, raw_data, kspace, data, pe_order
    end

    img_pos = img_fft[:,:,channel_phase,:,1]
    img_neg = img_fft[:,:,channel_phase,:,2]

    phase_wrapped = Array{Float64,3}(undef, size(img_fft,1), size(img_fft,2), num_ts)
    magnitude = Array{Float64,3}(undef, size(img_fft,1), size(img_fft,2), num_ts)

    for t in 1:num_ts
        phase_wrapped[:,:,t] .= angle.(
            img_pos[:,:,t] .* conj.(img_neg[:,:,t])
        )
        magnitude[:,:,t] .= abs.(img_pos[:,:,t]) .+ abs.(img_neg[:,:,t])
    end

    phase_unwrapped = similar(phase_wrapped)

    for t in 1:num_ts
        phase_unwrapped[:,:,t] .= romeo(
            phase_wrapped[:,:,t];
            mag = magnitude[:,:,t]
        )
    end


    return img_sos, img_fft, raw_data, kspace, data, phase_wrapped, phase_unwrapped, magnitude,pe_order
end


# =========================================================
# TSE reconstruction
# =========================================================

function reconstruct_tse(raw_path;
    readout_length = 128,
    matrix_phase   = 128,
    etl            = 8)

    nshots = matrix_phase ÷ etl

    raw_data, num_channels, _ = read_bruker_raw(
        raw_path;
        readout_length=readout_length,
        matrix_phase=matrix_phase,
        etl=etl
    )

    data = reshape(
        raw_data,
        readout_length,
        num_channels,
        etl,
        nshots
    )

    kspace = zeros(
        ComplexF64,
        readout_length,
        matrix_phase,
        num_channels
    )

    for shot in 1:nshots
        for echo in 1:etl
            ky = shot + (echo-1)*nshots
            kspace[:,ky,:] .= data[:,:,echo,shot]

        end
    end

    img_fft = reconstruct_image(kspace)
    img_sos = sos(img_fft)

    return img_sos, img_fft, kspace, raw_data
end


function reconstruct_gre_mre(
    raw_path;
    readout_length = 128,
    matrix_phase   = 128,
    num_ts         = 1,
    num_polarity   = 2,
    channel_phase  = 1
)

    raw_data, num_channels, _ = read_bruker_raw(
        raw_path;
        readout_length=readout_length,
        matrix_phase=matrix_phase,
        etl=1,
        num_ts=num_ts,
        num_polarity=num_polarity
    )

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
    # =====================================================
    # Permute dimensions
    #
    # (RO, Coil, Polarity, Phase, TS)
    #
    # ->
    #
    # (RO, Phase,Coil, Polarity, TS)
    # ==
    data = permutedims(
        data,
        (1,4,2,3,5)
    )

    # =====================================================
    # FFT
    # =====================================================

    img_fft = reconstruct_image(data)

    # =====================================================
    # SOS magnitude
    # =====================================================

    img_sos = sos(img_fft)

    # =====================================================
    # Phase MRE
    # =====================================================

    if num_polarity < 2
        error("Phase extraction requires num_polarity = 2")
    end

    img_pos = img_fft[:,:,channel_phase,1,:]
    img_neg = img_fft[:,:,channel_phase,2,:]

    phase_wrapped = Array{Float64,3}(undef, size(img_fft,1), size(img_fft,2), num_ts)

    for t in 1:num_ts
        phase_wrapped[:,:,t] .= angle.(
            img_pos[:,:,t] .* conj.(img_neg[:,:,t])
        )
    end

    magnitude = Array{Float64,3}(undef, size(img_fft,1), size(img_fft,2), num_ts)

    for t in 1:num_ts
        magnitude[:,:,t] .= abs.(img_pos[:,:,t]) .+ abs.(img_neg[:,:,t])
    end

    phase_unwrapped = similar(phase_wrapped)

    for t in 1:num_ts
        phase_unwrapped[:,:,t] .= romeo(
            phase_wrapped[:,:,t];
            mag = magnitude[:,:,t]
        )
    end

    return (
        img_sos,
        img_fft,
        phase_wrapped,
        phase_unwrapped,
        magnitude
    )
end

# =========================================================
# Reconstruction MP2RAGE Bruker
# =========================================================

function reconstruct_mp2rage(raw_path;
                             readout_length=128,
                             matrix_phase=128,
                             num_TI=2)

    raw_data, num_channels, _ = read_bruker_raw(
        raw_path;
        readout_length=readout_length,
        matrix_phase=matrix_phase,
        num_ts=num_TI
    )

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
        matrix_phase,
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

    #img_raw = reconstruct_image(data)

    # =====================================================
    # Sum-of-squares
    # =====================================================

    image_sos = sos(img_raw)

    return image_sos, img_raw, data, raw_data
end

function reconstruct_gre(
    raw_path;
    readout_length = 128,
    matrix_phase   = 128,
    num_ts         = 1,
    num_polarity   = 2,
)

    raw_data, num_channels, _ = read_bruker_raw(
        raw_path;
        readout_length=readout_length,
        matrix_phase=matrix_phase,
        etl=1,
        num_ts=num_ts,
        num_polarity=num_polarity
    )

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
    # =====================================================
    # Permute dimensions
    #
    # (RO, Coil, Polarity, Phase, TS)
    #
    # ->
    #
    # (RO, Phase,Coil, Polarity, TS)
    # ==
    data = permutedims(
        data,
        (1,4,2,3,5)
    )

    # =====================================================
    # FFT
    # =====================================================

    img_fft = reconstruct_image(data)

    # =====================================================
    # SOS magnitude
    # =====================================================

    img_sos = sos(img_fft) 
    return (
        img_sos,
        img_fft
    )
end