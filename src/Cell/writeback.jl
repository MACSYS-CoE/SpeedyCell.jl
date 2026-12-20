# The hook's write-back of the ODE result into the CME counts: `in_out.writeResults`,
# `mMtoPart`, `calcCellVolume` and `calcLipidToSA` of Minimal_Cell `CME_ODE/program`
# at db048ac (`data/model/inventory.md`, "Coupling rules that are code"). Python and
# numpy semantics throughout: Float64 arithmetic in the reference's operation order,
# `round` half to even, `int(x)` toward zero, and `**` through the C library's `pow`.

const NA = 6.022e23                          # in_out.NA
const PI = Float64(π)                        # np.pi
const V_CAP = 6.70e-17                       # L: calcCellVolume's ceiling on growth
const CELLV_CAP = 670                        # CellV recorded at the ceiling
const FRAC_OUT_MEM = 0.513                   # outer leaflet's share of the membrane
const AVG_PROT_SA = 28.0                     # nm² per membrane protein (getProtSA)

# in_out.saDict, in its order (the sum is order-dependent): lipid, headgroup area in nm².
const SA_DICT = [("M_clpn_c", 0.4), ("M_chsterol_c", 0.35), ("M_sm_c", 0.45), ("M_pc_c", 0.55),
                 ("M_pg_c", 0.6), ("M_galfur12dgr_c", 0.6), ("M_12dgr_c", 0.5), ("M_pa_c", 0.5),
                 ("M_cdpdag_c", 0.5)]

# in_out.memProtList (93 JCVISYN3A ids), in its order. 0779 counts as ptsg + ptsg_P.
const MEM_PROT_IDS = [
    "0005", "0008", "0009", "0010", "0011", "0030", "0034", "0060", "0095", "0113", "0114",
    "0116", "0117", "0132", "0143", "0146", "0164", "0165", "0166", "0167", "0168", "0169",
    "0195", "0196", "0197", "0235", "0239", "0248", "0249", "0296", "0304", "0314", "0317",
    "0326", "0332", "0338", "0345", "0346", "0371", "0372", "0379", "0388", "0398", "0399",
    "0411", "0425", "0426", "0427", "0428", "0439", "0440", "0478", "0481", "0505", "0516",
    "0601", "0639", "0641", "0642", "0643", "0652", "0685", "0686", "0691", "0696", "0706",
    "0707", "0708", "0774", "0777", "0778", "0779", "0787", "0789", "0790", "0791", "0792",
    "0795", "0797", "0822", "0827", "0830", "0835", "0836", "0839", "0852", "0870", "0872",
    "0876", "0878", "0879", "0881", "0908"]
mem_prot_species(id) = id == "0779" ? ["ptsg", "ptsg_P"] : ["M_PTN_JCVISYN3A_$(id)_c"]

# writeResults' cost counters, in its order.
const ATP_HYDRO_COUNTERS = ["ATP_translat", "ATP_trsc", "ATP_mRNAdeg", "ATP_DNArep", "ATP_transloc"]
const NTP_COUNTERS = [("ATP_mRNA", "M_atp_c"), ("CTP_mRNA", "M_ctp_c"), ("UTP_mRNA", "M_utp_c"),
                      ("GTP_mRNA", "M_gtp_c"), ("ATP_tRNA", "M_atp_c"), ("CTP_tRNA", "M_ctp_c"),
                      ("UTP_tRNA", "M_utp_c"), ("GTP_tRNA", "M_gtp_c"), ("ATP_rRNA", "M_atp_c"),
                      ("CTP_rRNA", "M_ctp_c"), ("UTP_rRNA", "M_utp_c"), ("GTP_rRNA", "M_gtp_c")]
const NMP_COUNTERS = [("AMP_mRNAdeg", "M_amp_c"), ("UMP_mRNAdeg", "M_ump_c"),
                      ("CMP_mRNAdeg", "M_cmp_c"), ("GMP_mRNAdeg", "M_gmp_c")]
const DNTP_COUNTERS = [("dATP_DNArep", "M_datp_c"), ("dTTP_DNArep", "M_dttp_c"),
                       ("dCTP_DNArep", "M_dctp_c"), ("dGTP_DNArep", "M_dgtp_c")]
const AATRNA_COUNTERS = [("FMET_cost", "M_fmettrna_c", "M_trnamet_c")]

"""
    WriteBack(species)

The write-back rules, resolved to indices into counts ordered like `species` (the CME
species, in LM order).
"""
struct WriteBack
    ode_cme::Vector{Int}                     # CME index of each ODE species, in ODE order
    cellsa::Int
    cellsa_lip::Int
    cellsa_prot::Int
    cellv::Int
    lipids::Vector{Tuple{Int,Float64}}
    memprot::Vector{Int}
    hydro::Vector{Tuple{Int,Bool}}           # (counter, paid in GTP: translation)
    ntp::Vector{Tuple{Int,Int}}
    dntp::Vector{Tuple{Int,Int}}
    nmp::Vector{Tuple{Int,Int}}
    aatrna::Vector{NTuple{3,Int}}
    atp::Int
    adp::Int
    gtp::Int
    gdp::Int
    pi::Int
    ppi::Int
    nspecies::Int
end

function WriteBack(species::AbstractVector{<:AbstractString})
    idx = Dict(s => i for (i, s) in enumerate(species))
    ix(s) = idx[s]
    ode_cme = [ix(s) for s in ODE_IDS]
    WriteBack(ode_cme, ix("CellSA"), ix("CellSA_Lip"), ix("CellSA_Prot"), ix("CellV"),
              [(ix(s), a) for (s, a) in SA_DICT],
              [ix(s) for id in MEM_PROT_IDS for s in mem_prot_species(id)],
              [(ix(c), occursin("translat", c)) for c in ATP_HYDRO_COUNTERS],
              [(ix(c), ix(m)) for (c, m) in NTP_COUNTERS],
              [(ix(c), ix(m)) for (c, m) in DNTP_COUNTERS],
              [(ix(c), ix(m)) for (c, m) in NMP_COUNTERS],
              [(ix(c), ix(a), ix(b)) for (c, a, b) in AATRNA_COUNTERS],
              ix("M_atp_c"), ix("M_adp_c"), ix("M_gtp_c"), ix("M_gdp_c"), ix("M_pi_c"), ix("M_ppi_c"),
              length(species))
end

"""
    cell_volume(sa) -> (V, CellV)

`calcCellVolume`: the volume in L of a sphere with surface area `sa` nm², capped at
6.70e-17 L, and the `CellV` count it records (V·10¹⁹ rounded half to even, or 670 at the
cap).
"""
function cell_volume(sa::Integer)
    r = c_pow(Float64(sa) / 4 / PI, 1 / 2) * 1e-9
    V = ((4 / 3) * PI * c_pow(r, 3.0)) * 1000
    V > V_CAP && return V_CAP, CELLV_CAP
    return V, round(Int, V * 1e19)
end

"""
    writeback!(counts, wb, y) -> counts

`writeResults` with the ODE's final state `y` (mM, ODE order): each ODE species' count
becomes `int(round(y/1000·N_A·V))` at the volume from the current `CellSA` (which also
rewrites `CellV`); the cost counters are charged against their pools, in order, capped
at the pool, with the unpaid remainder carried; then `calcLipidToSA` recomputes the
surface areas.
"""
function writeback!(X::AbstractVector{<:Integer}, wb::WriteBack, y::AbstractVector{Float64})
    length(X) >= wb.nspecies ||
        throw(DimensionMismatch("counts length $(length(X)) < required $(wb.nspecies)"))
    length(y) == length(wb.ode_cme) ||
        throw(DimensionMismatch("ODE state length $(length(y)) ≠ $(length(wb.ode_cme))"))
    V, cellv = cell_volume(X[wb.cellsa])
    @inbounds for (k, i) in enumerate(wb.ode_cme)
        X[i] = round(Int, (y[k] / 1000) * NA * V)
    end
    X[wb.cellv] = cellv

    for (c, translat) in wb.hydro
        pool, made = translat ? (wb.gtp, wb.gdp) : (wb.atp, wb.adp)
        pay = min(Int(X[c]), Int(X[pool]))     # costCnt > atpCnt: pay what the pool has
        X[c] -= pay
        X[made] += pay
        X[wb.pi] += pay
        X[pool] -= pay
    end
    for list in (wb.ntp, wb.dntp)
        for (c, m) in list
            pay = min(Int(X[c]), Int(X[m]))
            X[c] -= pay
            X[m] -= pay
            X[wb.ppi] += pay
        end
    end
    for (c, m) in wb.nmp
        X[m] += X[c]
        X[c] = 0
    end
    for (c, charged, uncharged) in wb.aatrna
        pay = min(Int(X[c]), Int(X[charged]))
        X[c] -= pay
        X[charged] -= pay
        X[uncharged] += pay
    end
    lipid_sa!(X, wb)
    return X
end

"""`calcLipidToSA`: `CellSA_Lip`, `CellSA_Prot` and `CellSA` from the lipid and membrane-protein counts."""
function lipid_sa!(X::AbstractVector{<:Integer}, wb::WriteBack)
    length(X) >= wb.nspecies ||
        throw(DimensionMismatch("counts length $(length(X)) < required $(wb.nspecies)"))
    sa = 0.0
    for (i, a) in wb.lipids
        sa += X[i] * a
    end
    sa_lip = round(Int, sa * FRAC_OUT_MEM)
    nprot = 0
    for i in wb.memprot
        nprot += X[i]
    end
    sa_prot = trunc(Int, nprot * AVG_PROT_SA)
    X[wb.cellsa_lip] = sa_lip
    X[wb.cellsa] = sa_lip + sa_prot
    X[wb.cellsa_prot] = sa_prot
    return X
end
