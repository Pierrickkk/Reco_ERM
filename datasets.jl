# =========================
# Base path
# =========================
const BASE_PATH =
"/workspace_QMRI/PROJECTS_DATA/2026_RECH_bruker_pulseq/data/exp_raw/2026_RECH_bruker_pulseq"


# =========================
# Session object
# =========================
struct Session
    date::String
    folder::String
end


# =========================
# Build scan path
# =========================
function scan_path(s::Session, acq::Int)
    joinpath(BASE_PATH, s.date, s.folder, string(acq))
end


# petit helper optionnel (plus court)
get(s::Session, acq::Int) = scan_path(s, acq)