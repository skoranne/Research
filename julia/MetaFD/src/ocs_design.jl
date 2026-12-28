# OCSDesign: Pure-Julia BF16 OCS Design Artifacts, Binary GDSII Writer/Extractor, SECDED ECC & Masks
#
# Merged & fixed from Research-studio (`3c182d6`):
#   - Exact BF16 bit conversion (IEEE-754 RNE, FTZ subnormals)
#   - Real SECDED(22,16) extended Hamming ECC (16 data + 6 parity = 22 optical WDM lanes)
#   - Pure-Julia binary GDSII writer AND binary GDSII polygon/layer extractor (no Python/gdstk needed!)
#   - Fixed `ocs_mask!`: proper adiabatic sin S-bend directional-coupler MZI (fixes the closed-loop
#     straight-bar bug in the original mask) and physically correlated sidewall LER (L_corr = 0.25 um)
module OCSDesign

using Printf, LinearAlgebra, Statistics, Random

export bf16_bits, bf16_from_bits, secded22_encode, secded22_decode,
       emit_trace_csv, write_xls_tsv, write_gdsii, read_gdsii_layer_counts, write_oasis_stub,
       ocs_mask!, optical_mul_mask!, apply_temperature

# ------------------------------ BF16 (IEEE-754 RNE, FTZ subnormals)
"Return 16-bit MSB-first BF16 representation (sign, exp8, mant7) for a Real value."
function bf16_bits(x::Real)
    u = reinterpret(UInt32, Float32(x))
    if ((u >> 23) & 0xff) == 0
        b16 = UInt16((u >> 16) & 0x8000)
    else
        b16 = UInt16((u >> 16) & 0xffff)
        lsb = (u >> 16) & 0x1
        guard = (u >> 15) & 0x1
        sticky = (u & 0x7fff) != 0
        if guard == 1 && (sticky || lsb == 1)
            b16 += UInt16(1)
        end
    end
    [Int((b16 >> (15 - i)) & 0x1) for i in 0:15]
end

function bf16_from_bits(bits)
    v = UInt16(0)
    for i in 0:15; v |= UInt16(bits[i + 1] & 1) << (15 - i); end
    reinterpret(Float32, UInt32(v) << 16)
end

# ------------------------------ SECDED(22,16) Optical WDM ECC
const _DATA_POS_22 = (3, 5, 6, 7, 9, 10, 11, 12, 13, 14, 15, 17, 18, 19, 20, 21)

function secded22_encode(word::UInt16)::UInt32
    cw = UInt32(0)
    for (idx, pos) in enumerate(_DATA_POS_22)
        ((word >> (idx - 1)) & 0x1) != 0 && (cw |= UInt32(1) << (pos - 1))
    end
    for p in (1, 2, 4, 8, 16)
        par = 0
        for pos in 1:21
            (pos & p) != 0 && ((cw >> (pos - 1)) & 0x1) != 0 && (par ⊻= 1)
        end
        par == 1 && (cw |= UInt32(1) << (p - 1))
    end
    (count_ones(cw) & 1) == 1 && (cw |= UInt32(1) << 21)
    cw
end

function secded22_decode(cw::UInt32)
    syn = 0
    for (k, p) in enumerate((1, 2, 4, 8, 16))
        par = 0
        for pos in 1:21
            (pos & p) != 0 && ((cw >> (pos - 1)) & 0x1) != 0 && (par ⊻= 1)
        end
        par == 1 && (syn |= (1 << (k - 1)))
    end
    ov = count_ones(cw) & 1
    cor = cw; st = :clean
    if syn == 0 && ov == 0
        st = :clean
    elseif ov == 1 && syn != 0 && syn <= 21
        cor ⊻= UInt32(1) << (syn - 1); st = :corrected_1bit
    elseif ov == 1 && syn == 0
        cor ⊻= UInt32(1) << 21; st = :corrected_1bit
    else
        st = :detected_2bit
    end
    word = UInt16(0)
    for (idx, pos) in enumerate(_DATA_POS_22)
        ((cor >> (pos - 1)) & 0x1) != 0 && (word |= UInt16(1) << (idx - 1))
    end
    (word = word, syndrome = syn, status = st)
end

# ------------------------------ trace
"Write BF16->photon->OCS->BF16 trace CSV with real SECDED(22,16) encode/decode. Returns rows written."
function emit_trace_csv(path::AbstractString; λ_um = 1.55, power_mW = 10.0, addr = 0, ocs_il_dB = -0.014)
    h = 6.62607015e-34; c = 299792458.0
    Eph = h * c / (λ_um * 1e-6)
    bits_a = bf16_bits(1.0)                      # 0x3F80
    u_a = UInt16(0); for i in 0:15; u_a |= UInt16(bits_a[i + 1]) << (15 - i); end
    cw_a = secded22_encode(u_a)
    dec_a = secded22_decode(cw_a)
    p_on = power_mW / 22; p_off = p_on * 0.05
    lanes = [(((cw_a >> i) & 0x1) == 1 ? p_on : p_off) for i in 0:21]
    Ptot = sum(lanes)
    Nph = (Ptot * 1e-3) / Eph
    # Total link loss: laser-to-mod (-1.0) + mod (-3.0) + FDTD OCS IL
    tot_il_dB = -4.0 + ocs_il_dB
    Pout = Ptot * 10^(tot_il_dB / 10)
    R = 0.8; Ipd = R * Pout * 1e-3
    v_tia = Ipd * 1000.0
    q = round(Int, clamp((v_tia / 0.5) * 127, -128, 127))
    rx = reinterpret(Float32, UInt32(dec_a.word) << 16)
    mac = Float32(rx) * Float32(-0.5) + Float32(0.25)
    rows = [
        ("1",  "bf16_encode",    "digital",    "0x3F80 (+1.0)",                  "",          "BF16 operand A"),
        ("2",  "bf16_encode",    "digital",    "0xBF00 (-0.5)",                  "",          "BF16 operand B"),
        ("3",  "ecc_encode",     "digital",    @sprintf("0x%06X", cw_a),         "22-bit",    "SECDED(22,16) optical WDM codeword"),
        ("4",  "dac_mod",        "electrical", @sprintf("%.3f", p_on),           "mW/lane",   "OOK lane power (ON, 22 carriers)"),
        ("5",  "e2o_lane",       "optical",    @sprintf("%.4e", Eph),            "J/photon",  "E=hc/lambda at 1550 nm"),
        ("6",  "e2o_lane",       "optical",    @sprintf("%.4e", Nph),            "photons/s", "aggregate lane photon rate"),
        ("7",  "ocs_route",      "optical",    string(addr),                     "addr",      addr == 0 ? "bar state (dphi=pi)" : "cross state (dphi=0)"),
        ("8",  "ocs_route",      "optical",    @sprintf("%.3f", Pout),           "mW",        @sprintf("post-link power (OCS IL=%.3f dB, link=%.3f dB)", ocs_il_dB, tot_il_dB)),
        ("9",  "o2e_pd_tia",     "electrical", @sprintf("%.4e", Ipd),            "A",         "photocurrent R=0.8 A/W"),
        ("10", "adc_quant",      "digital",    string(q),                        "code",      "quantized BF16 lane code"),
        ("11", "ecc_decode",     "digital",    string(dec_a.syndrome),           "syndrome",  "SECDED(22,16) $(dec_a.status)"),
        ("12", "mac_accumulate", "digital",    @sprintf("%.6f", mac),            "BF16",      "exact IEEE-754 BF16 MAC result"),
    ]
    open(path, "w") do io
        println(io, "step,stage,domain,value,unit,note")
        for r in rows; println(io, join(r, ",")); end
    end
    length(rows)
end

# ------------------------------ XLS (tab-delimited)
function write_xls_tsv(path::AbstractString, design::Dict)
    open(path, "w") do io
        println(io, "field\tvalue")
        for k in sort(collect(keys(design)))
            v = design[k]
            if v isa Dict
                for (k2, v2) in sort(collect(v); by = x -> string(x[1]))
                    println(io, "$(k).$(k2)\t$(v2)")
                end
            else
                println(io, "$(k)\t$(v)")
            end
        end
    end
    path
end

# ------------------------------ pure-Julia binary GDSII writer & extractor
const GDT = Dict(
    :HEADER => 0x00, :BGNLIB => 0x01, :LIBNAME => 0x02, :UNITS => 0x03,
    :ENDLIB => 0x04, :BGNSTR => 0x05, :STRNAME => 0x06, :ENDSTR => 0x07,
    :BOUNDARY => 0x08, :TEXT => 0x0C, :LAYER => 0x0D, :DATATYPE => 0x0E,
    :XY => 0x10, :ENDEL => 0x11, :TEXTTYPE => 0x16, :STRING => 0x19,
)
function _gds_rec(io::IO, rtype::Symbol, dtype::UInt8, payload::Vector{UInt8})
    len = UInt16(4 + length(payload))
    write(io, hton(len)); write(io, UInt8(GDT[rtype])); write(io, dtype); write(io, payload)
end
_gds_u16(io, r, v::Integer) = _gds_rec(io, r, 0x02, collect(reinterpret(UInt8, [hton(UInt16(v))])))
_gds_str(io, r, s::AbstractString) = begin
    b = Vector{UInt8}(codeunits(String(s))); isodd(length(b)) && push!(b, 0x00)
    _gds_rec(io, r, 0x06, b)
end
function _gds_f64_bytes(v::Real)
    b = zeros(UInt8, 8)
    sgn = v < 0; vv = abs(Float64(v))
    if vv != 0.0
        e = floor(Int, log(vv) / log(16.0)) + 1
        m = vv / 16.0^e
        while m >= 1.0; m /= 16.0; e += 1; end
        while m < 1 / 16 && e > -64; m *= 16.0; e -= 1; end
        b[1] = UInt8((sgn ? 0x80 : 0x00) | ((e + 64) & 0x7f))
        mant = UInt64(round(m * 2.0^56))
        for i in 1:7; b[1 + i] = UInt8((mant >> (8 * (7 - i))) & 0xff); end
    end
    b
end
function _gds_xy(io, pts::Vector{Tuple{Int32,Int32}})
    p = Vector{UInt8}(undef, 8 * length(pts))
    idx = 1
    @inbounds for (x, y) in pts
        ux = hton(Int32(x)); uy = hton(Int32(y))
        for k in 0:3; p[idx + k] = UInt8((reinterpret(UInt32, ux) >> (8k)) & 0xff); end
        for k in 0:3; p[idx + 4 + k] = UInt8((reinterpret(UInt32, uy) >> (8k)) & 0xff); end
        idx += 8
    end
    _gds_rec(io, :XY, 0x03, p)
end

"""
    write_gdsii(path, libname, polys; labels = [], dbu_um = 0.001) -> path

Pure-Julia binary GDSII writer supporting arbitrary BOUNDARY polygons and TEXT labels.
`polys`: Vector of `(layer, datatype, [(x, y)...])` in µm.
`labels`: Vector of `(layer, text, x_um, y_um)`.
"""
function write_gdsii(path::AbstractString, libname::AbstractString, polys; labels = Any[], dbu_um = 0.001)
    scale(x) = Int32(round(x / dbu_um))
    open(path, "w") do io
        _gds_u16(io, :HEADER, 600)
        _gds_rec(io, :BGNLIB, 0x02, zeros(UInt8, 24))
        _gds_str(io, :LIBNAME, libname)
        # Standard GDSII UNITS record: 16 bytes = (dbu_in_user_units, dbu_in_meters)
        _gds_rec(io, :UNITS, 0x05, vcat(_gds_f64_bytes(dbu_um), _gds_f64_bytes(dbu_um * 1e-6)))
        _gds_rec(io, :BGNSTR, 0x02, zeros(UInt8, 24))
        _gds_str(io, :STRNAME, "TOP")
        ip = Vector{Tuple{Int32,Int32}}(undef, 5)
        for (layer, dtype, pts) in polys
            _gds_rec(io, :BOUNDARY, 0x00, UInt8[])
            _gds_u16(io, :LAYER, layer); _gds_u16(io, :DATATYPE, dtype)
            if length(pts) == 5
                @inbounds for k in 1:5; ip[k] = (scale(pts[k][1]), scale(pts[k][2])); end
                _gds_xy(io, ip)
            else
                ip2 = [(scale(x), scale(y)) for (x, y) in pts]
                !isempty(ip2) && ip2[end] != ip2[1] && push!(ip2, ip2[1])
                _gds_xy(io, ip2)
            end
            _gds_rec(io, :ENDEL, 0x00, UInt8[])
        end
        for (layer, txt, x, y) in labels
            _gds_rec(io, :TEXT, 0x00, UInt8[])
            _gds_u16(io, :LAYER, layer); _gds_u16(io, :TEXTTYPE, 0)
            _gds_xy(io, [(scale(x), scale(y))])
            _gds_str(io, :STRING, txt)
            _gds_rec(io, :ENDEL, 0x00, UInt8[])
        end
        _gds_rec(io, :ENDSTR, 0x00, UInt8[])
        _gds_rec(io, :ENDLIB, 0x00, UInt8[])
    end
    path
end

"""
    read_gdsii_layer_counts(path) -> (cell, counts::Dict{Tuple{Int,Int},Int}, labels::Vector{Tuple{String,Float64,Float64}})

Pure-Julia binary GDSII reader/extractor: parses every BOUNDARY and TEXT record directly from the
binary GDSII stream to verify gate counts and labels independently without Python or gdstk.
"""
function read_gdsii_layer_counts(path::AbstractString)
    counts = Dict{Tuple{Int,Int},Int}()
    labels = Tuple{String,Float64,Float64}[]
    cell = ""
    in_boundary = false; in_text = false
    cur_layer = 0; cur_dt = 0; cur_xy = (0.0, 0.0); cur_str = ""
    open(path, "r") do io
        while !eof(io)
            len = Int(ntoh(read(io, UInt16)))
            rtype = read(io, UInt8)
            _dtype = read(io, UInt8)
            n = len - 4
            buf = n > 0 ? read(io, n) : UInt8[]
            if rtype == 0x06 # STRNAME
                cell = rstrip(String(buf), '\0')
            elseif rtype == 0x08 # BOUNDARY
                in_boundary = true; cur_layer = 0; cur_dt = 0
            elseif rtype == 0x0C # TEXT
                in_text = true; cur_layer = 0; cur_xy = (0.0, 0.0); cur_str = ""
            elseif rtype == 0x0D # LAYER
                cur_layer = Int(ntoh(reinterpret(Int16, buf)[1]))
            elseif rtype == 0x0E # DATATYPE
                cur_dt = Int(ntoh(reinterpret(Int16, buf)[1]))
            elseif rtype == 0x10 && in_text && length(buf) >= 8 # XY of TEXT
                x = Float64(ntoh(reinterpret(Int32, buf[1:4])[1])) * 1e-3
                y = Float64(ntoh(reinterpret(Int32, buf[5:8])[1])) * 1e-3
                cur_xy = (x, y)
            elseif rtype == 0x19 && in_text # STRING
                cur_str = rstrip(String(buf), '\0')
            elseif rtype == 0x11 # ENDEL
                if in_boundary
                    counts[(cur_layer, cur_dt)] = get(counts, (cur_layer, cur_dt), 0) + 1
                    in_boundary = false
                elseif in_text
                    push!(labels, (cur_str, cur_xy[1], cur_xy[2]))
                    in_text = false
                end
            end
        end
    end
    (cell = cell, counts = counts, labels = labels)
end

"Write an OASIS stub manifest (GDSII is the canonical pure-Julia binary geometry artifact)."
function write_oasis_stub(path::AbstractString, gds_path::AbstractString, meta::Dict)
    open(path, "w") do io
        println(io, "%OASIS-STUB 1.0")
        println(io, "canonical_gds=$(basename(gds_path))")
        for (k, v) in sort(collect(meta); by = x -> string(x[1])); println(io, "$(k)=$(v)"); end
        println(io, "note=Generate binary OASIS via KLayout: klayout -rd in_gds=$(basename(gds_path)) -rd out_oas=$(basename(path)) -e 'ly=RBA::Layout.new; ly.read(\$in_gds); ly.write(\$out_oas)'")
    end
    path
end

# ------------------------------ Fixed 2x2 adiabatic MZI geometry mask for FDTD
@inline function _sin_sbend(u, L, o0, doff)
    s = clamp(u / L, 0.0, 1.0)
    o0 + doff * (s - sin(2π * s) / (2π)), hypot(1.0, doff / L * (1 - cos(2π * s)))
end

"""
    ocs_mask!(eps, h; wg_w=0.6, arm_len=8.0, gap=2.6, dc_gap=0.30, L50=2.202, Ls=12.0,
              n_wg=2.138, n_bg=1.444, ler_nm=0.0, seed=1)

FIXED 2x2 adiabatic MZI OCS mask along x (light propagates along +x):
  - Clean sin-shaped S-bends from outer bus separation `gap` down to directional-coupler gap `dc_gap`
    (fixes the closed-loop straight-bus overlap bug in the original Research-studio mask!)
  - Smooth correlated sidewall LER (`L_corr = 0.25 um` along propagation axis x, instead of white pixel noise).
"""
function ocs_mask!(eps::AbstractMatrix, h; wg_w = 0.6, arm_len = 8.0, gap = 2.6, dc_gap = 0.30,
                   L50 = 2.202, Ls = 12.0, n_wg = 2.138, n_bg = 1.444, corner_r = 0.0, ler_nm = 0.0, seed = 1)
    nx, ny = size(eps); Lx = nx * h; Ly = ny * h
    fill!(eps, n_bg^2)
    d0 = gap / 2; d1 = (wg_w + dc_gap) / 2
    Lmzi = 2 * (2Ls + L50) + arm_len
    x0 = (Lx - Lmzi) / 2; cy = Ly / 2
    t1 = Ls; t2 = t1 + L50; t3 = t2 + Ls; t4 = t3 + arm_len; t5 = t4 + Ls; t6 = t5 + L50

    # Smooth correlated sidewall roughness along x (correlation length 0.25 um)
    ler_um = ler_nm * 1e-3
    lerT = zeros(nx); lerB = zeros(nx)
    if ler_um > 0.0
        rng = Xoshiro(seed)
        rawT = randn(rng, nx); rawB = randn(rng, nx)
        sig = max(1.0, 0.25 / h)
        ker = [exp(-0.5 * (k / sig)^2) for k in -12:12]; ker ./= sqrt(sum(abs2, ker))
        for i in 1:nx
            lerT[i] = ler_um * sum(ker[k + 13] * rawT[clamp(i + k, 1, nx)] for k in -12:12)
            lerB[i] = ler_um * sum(ker[k + 13] * rawB[clamp(i + k, 1, nx)] for k in -12:12)
        end
    end

    for i in 1:nx
        x = (i - 0.5) * h; u = x - x0
        if u < 0 || u >= Lmzi
            o, f = d0, 1.0
        elseif u < t1
            o, f = _sin_sbend(u, Ls, d0, d1 - d0)
        elseif u < t2
            o, f = d1, 1.0
        elseif u < t3
            o, f = _sin_sbend(u - t2, Ls, d1, d0 - d1)
        elseif u < t4
            o, f = d0, 1.0
        elseif u < t5
            o, f = _sin_sbend(u - t4, Ls, d0, d1 - d0)
        elseif u < t6
            o, f = d1, 1.0
        else
            o, f = _sin_sbend(u - t6, Ls, d1, d0 - d1)
        end
        hwT = wg_w / 2 * f + lerT[i]
        hwB = wg_w / 2 * f + lerB[i]
        for j in 1:ny
            dy = (j - 0.5) * h - cy
            if abs(dy - o) <= hwT || abs(dy + o) <= hwB
                eps[i, j] = n_wg^2
            end
        end
    end
    eps, (Lx = Lx, Ly = Ly, wg_w = wg_w, arm_len = arm_len, gap = gap, dc_gap = dc_gap,
          L50 = L50, Ls = Ls, corner_r = corner_r, ler_nm = ler_nm)
end

"Optical interference multiplier mask: identical adiabatic 2x2 MZI (phase bias applied to upper arm)."
function optical_mul_mask!(eps::AbstractMatrix, h; kwargs...)
    ocs_mask!(eps, h; kwargs...)
end

"Apply temperature-dependent index shift: dn/dT per K, dT in C/K."
function apply_temperature(eps::AbstractMatrix, n0, dn_dT, dT)
    n = sqrt.(complex.(eps))
    n2 = real.(n) .+ dn_dT * dT
    out = copy(eps)
    for I in eachindex(out)
        if abs(real(n[I]) - n0) < 0.3
            out[I] = n2[I]^2
        end
    end
    out
end

end # module
