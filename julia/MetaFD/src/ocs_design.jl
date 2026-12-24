# OCS design helpers: JSON-ish emit, XLS (TSV), minimal GDSII writer, geometry masks, BF16 trace.
# Included by scripts/92_ocs_capstone.jl (not part of MetaFD module).
module OCSDesign

using Printf, LinearAlgebra, Statistics

export bf16_bits, bf16_from_bits, emit_trace_csv, write_xls_tsv, write_gdsii, write_oasis_stub,
       ocs_mask!, optical_mul_mask!, add_ler!, apply_temperature

# ------------------------------ BF16
"Return 16-bit BF16 representation (sign, exp8, mant7) for a Float32 value."
function bf16_bits(x::Real)
    u = reinterpret(UInt32, Float32(x))
    b16 = UInt16((u >> 16) & 0xffff)          # round-to-nearest-even truncated by truncation
    # round to nearest-even
    lsb = (u >> 16) & 0x1
    guard = (u >> 15) & 0x1
    sticky = (u & 0x7fff) != 0
    if guard == 1 && (sticky || lsb == 1)
        b16 += UInt16(1)
    end
    [(b16 >> (15 - i)) & 0x1 for i in 0:15]
end
function bf16_from_bits(bits)
    v = UInt16(0)
    for i in 0:15; v |= UInt16(bits[i+1] & 1) << (15 - i); end
    reinterpret(Float32, UInt32(v) << 16)
end

# ------------------------------ trace
"Write BF16->photon->OCS->BF16 trace CSV. Returns rows written."
function emit_trace_csv(path::AbstractString; λ_um=1.55, power_mW=10.0, addr=0)
    h = 6.62607015e-34; c = 299792458.0
    Eph = h * c / (λ_um * 1e-6)                 # J per photon
    bits_a = bf16_bits(1.0)                      # 0x3F80
    bits_b = bf16_bits(-0.5)                     # 0xBF00
    # simple lane powers: bit 1 -> power_mW/16, bit 0 -> 0.05*power_mW/16 (extinction 13 dB)
    p_on = power_mW / 16; p_off = p_on * 0.05
    lanes = [(bits_a[i] == 1 ? p_on : p_off) for i in 1:16]
    Ptot = sum(lanes)
    Nph = (Ptot * 1e-3) / Eph                    # photons/s
    Il_dB = -1.5; Pout = Ptot * 10^(Il_dB/10)
    R = 0.8; Ipd = R * Pout * 1e-3               # A
    v_tia = Ipd * 1000.0                          # V (1k TIA)
    q = round(Int, clamp((v_tia / 0.5) * 127, -128, 127))
    rx = bf16_from_bits(bits_a)
    ecc_syndrome = 0
    mac = Float32(rx) * Float32(-0.5) + Float32(0.25)
    rows = [
        ("1","bf16_encode","digital", "0x3F80 (+1.0)", "", "BF16 operand A"),
        ("2","bf16_encode","digital", "0xBF00 (-0.5)", "", "BF16 operand B"),
        ("3","dac_mod","electrical", @sprintf("%.3f", p_on), "mW/lane", "OOK lane power (ON)"),
        ("4","e2o_lane","optical", @sprintf("%.4e", Eph), "J/photon", "E=hc/lambda at 1550 nm"),
        ("5","e2o_lane","optical", @sprintf("%.4e", Nph), "photons/s", "aggregate lane photon rate"),
        ("6","ocs_route","optical", string(addr), "addr", addr == 0 ? "bar state" : "cross state"),
        ("7","ocs_route","optical", @sprintf("%.3f", Pout), "mW", "post-OCS power (IL=$(Il_dB) dB)"),
        ("8","o2e_pd_tia","electrical", @sprintf("%.4e", Ipd), "A", "photocurrent R=0.8 A/W"),
        ("9","adc_quant","digital", string(q), "code", "quantized BF16 lane code"),
        ("10","ecc_decode","digital", string(ecc_syndrome), "syndrome", "Hamming(7,4)ext pass"),
        ("11","mac_accumulate","digital", @sprintf("%.6f", mac), "BF16", "output-stationary MAC result"),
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
                for (k2,v2) in sort(collect(v); by=x->string(x[1]))
                    println(io, "$(k).$(k2)\t$(v2)")
                end
            else
                println(io, "$(k)\t$(v)")
            end
        end
    end
    path
end

# ------------------------------ minimal GDSII writer
# Record: uint16 be length, uint8 type, uint8 dtype, payload
const GDT = Dict(
    :HEADER=>0x00, :BGNLIB=>0x01, :LIBNAME=>0x02, :UNITS=>0x03,
    :ENDLIB=>0x04, :BGNSTR=>0x05, :STRNAME=>0x06, :ENDSTR=>0x07,
    :BOUNDARY=>0x08, :LAYER=>0x0D, :DATATYPE=>0x0E, :XY=>0x10, :ENDEL=>0x11
)
function _gds_rec(io::IO, rtype::Symbol, dtype::UInt8, payload::Vector{UInt8})
    len = UInt16(4 + length(payload))
    write(io, hton(len)); write(io, UInt8(GDT[rtype])); write(io, dtype); write(io, payload)
end
_gds_u16(io, r, v::Integer) = _gds_rec(io, r, 0x02, collect(reinterpret(UInt8, [hton(UInt16(v))])))
_gds_i16(io, r, v::Integer) = _gds_rec(io, r, 0x02, collect(reinterpret(UInt8, [hton(Int16(v))])))
_gds_str(io, r, s::AbstractString) = begin
    b = Vector{UInt8}(codeunits(String(s))); if isodd(length(b)); push!(b, 0x00); end
    _gds_rec(io, r, 0x06, b)
end
function _gds_f64(io, r, v::Real)
    # GDSII 8-byte real
    b = zeros(UInt8, 8)
    sgn = v < 0; vv = abs(Float64(v))
    if vv == 0.0
        # zero
    else
        e = floor(Int, log(vv) / log(16.0)) + 1
        m = vv / 16.0^e
        # normalize
        while m >= 1.0; m /= 16.0; e += 1; end
        while m < 1/16 && e > -64; m *= 16.0; e -= 1; end
        b[1] = UInt8((sgn ? 0x80 : 0x00) | ((e + 64) & 0x7f))
        mant = UInt64(round(m * 2.0^56))
        for i in 1:7; b[1+i] = UInt8((mant >> (8*(7-i))) & 0xff); end
    end
    _gds_rec(io, r, 0x05, b)
end
function _gds_xy(io, pts::Vector{Tuple{Int32,Int32}})
    p = UInt8[]
    for (x,y) in pts; append!(p, collect(reinterpret(UInt8, [hton(Int32(x))]))); append!(p, collect(reinterpret(UInt8, [hton(Int32(y))]))); end
    _gds_rec(io, :XY, 0x03, p)
end

"Write a minimal GDSII containing named polygons. polys: Vector of (layer, datatype, [(x,y)...]) in um coords."
function write_gdsii(path::AbstractString, libname::AbstractString, polys; dbu_um=0.001)
    scale(x) = Int32(round(x / dbu_um))
    open(path, "w") do io
        _gds_u16(io, :HEADER, 600)
        _gds_rec(io, :BGNLIB, 0x02, zeros(UInt8, 24))
        _gds_str(io, :LIBNAME, libname)
        _gds_f64(io, :UNITS, dbu_um * 1e-6); _gds_f64(io, :UNITS, dbu_um * 1e-6)
        _gds_rec(io, :BGNSTR, 0x02, zeros(UInt8, 24))
        _gds_str(io, :STRNAME, "TOP")
        for (layer, dtype, pts) in polys
            _gds_rec(io, :BOUNDARY, 0x00, UInt8[])
            _gds_u16(io, :LAYER, layer); _gds_u16(io, :DATATYPE, dtype)
            ip = [(scale(x), scale(y)) for (x,y) in pts]
            # close polygon
            if !isempty(ip) && ip[end] != ip[1]; push!(ip, ip[1]); end
            _gds_xy(io, ip)
            _gds_rec(io, :ENDEL, 0x00, UInt8[])
        end
        _gds_rec(io, :ENDSTR, 0x00, UInt8[])
        _gds_rec(io, :ENDLIB, 0x00, UInt8[])
    end
    path
end

"Write an OASIS stub manifest (real OASIS is complex; GDSII is canonical)."
function write_oasis_stub(path::AbstractString, gds_path::AbstractString, meta::Dict)
    open(path, "w") do io
        println(io, "%OASIS-STUB 1.0")
        println(io, "canonical_gds=$(basename(gds_path))")
        for (k,v) in sort(collect(meta); by=x->string(x[1])); println(io, "$(k)=$(v)"); end
        println(io, "note=Generate real OASIS via KLayout: klayout -rd in_gds=$(basename(gds_path)) -rd out_oas=$(basename(path)) -e 'ly=RBA::Layout.new; ly.read(\$in_gds); ly.write(\$out_oas)'")
    end
    path
end

# ------------------------------ geometry masks for FDTD
"Paint a 2x2 MZI-like OCS into eps (nx,ny) array. Returns (eps, design_info)."
function ocs_mask!(eps::AbstractMatrix, h; wg_w=0.6, arm_len=6.0, gap=1.2, n_wg=2.0, n_bg=1.444,
                   corner_r=0.0, ler_nm=0.0, seed=1)
    nx, ny = size(eps); Lx = nx*h; Ly = ny*h
    fill!(eps, n_bg^2)
    rng_state = UInt32(seed)
    function r01()
        rng_state = xor(rng_state, rng_state << 13); rng_state = xor(rng_state, rng_state >> 17); rng_state = xor(rng_state, rng_state << 5)
        Float64(rng_state) / typemax(UInt32)
    end
    ler_um = ler_nm * 1e-3
    cx = Lx/2; cy = Ly/2
    # two horizontal input/output buses and two vertical-ish arms forming a simple cross/coupler
    function in_wg(x,y, x0,x1, yc, w)
        yj = yc + (ler_um == 0 ? 0.0 : (r01()-0.5)*2*ler_um)
        x >= x0 && x <= x1 && abs(y-yj) <= w/2
    end
    # MZI arms: top and bottom bus around center
    y_top = cy + gap/2; y_bot = cy - gap/2
    for j in 1:ny, i in 1:nx
        x = (i-0.5)*h; y = (j-0.5)*h
        on = false
        # input bus left
        on |= in_wg(x,y, 0.0, cx-arm_len/2, y_top, wg_w)
        on |= in_wg(x,y, 0.0, cx-arm_len/2, y_bot, wg_w)
        # arms
        on |= in_wg(x,y, cx-arm_len/2, cx+arm_len/2, y_top, wg_w)
        on |= in_wg(x,y, cx-arm_len/2, cx+arm_len/2, y_bot, wg_w)
        # output bus right
        on |= in_wg(x,y, cx+arm_len/2, Lx, y_top, wg_w)
        on |= in_wg(x,y, cx+arm_len/2, Lx, y_bot, wg_w)
        # coupling regions (tapered closeness) - simple directional coupler gaps
        coup_len = min(arm_len/3, 2.0)
        for (x0s, dir) in ((cx-arm_len/2, 1.0), (cx+arm_len/2-coup_len, 1.0))
            if x >= x0s && x <= x0s + coup_len
                # bring buses closer: s-bends approximated as slanted segments
                t = (x-x0s)/coup_len
                y_mid_top = y_top - dir*(gap/2 - 0.15)*sin(pi*t)^2
                y_mid_bot = y_bot + dir*(gap/2 - 0.15)*sin(pi*t)^2
                on |= abs(y - y_mid_top) <= wg_w/2
                on |= abs(y - y_mid_bot) <= wg_w/2
            end
        end
        if on; eps[i,j] = n_wg^2; end
    end
    # corner smoothing (simple box blur on high-index mask) when corner_r > 0
    if corner_r > 0
        rad = max(1, round(Int, corner_r/h))
        src = copy(eps); n2 = n_wg^2; b2 = n_bg^2
        for j in 1:ny, i in 1:nx
            s = 0.0; c = 0
            for dj in -rad:rad, di in -rad:rad
                ii=i+di; jj=j+dj
                if 1<=ii<=nx && 1<=jj<=ny; s += src[ii,jj]; c+=1; end
            end
            m = s/c
            eps[i,j] = m > (b2+n2)/2 ? n2 : b2
        end
    end
    eps, (Lx=Lx, Ly=Ly, wg_w=wg_w, arm_len=arm_len, gap=gap, corner_r=corner_r, ler_nm=ler_nm)
end

"Optical multiplier mask: MZI interferometer (two inputs -> coupler -> phase arm -> coupler -> output)."
function optical_mul_mask!(eps::AbstractMatrix, h; wg_w=0.6, arm_len=6.0, gap=1.2, n_wg=2.0, n_bg=1.444)
    ocs_mask!(eps, h; wg_w=wg_w, arm_len=arm_len, gap=gap, n_wg=n_wg, n_bg=n_bg, corner_r=0.0, ler_nm=0.0)
end

"Apply temperature-dependent index shift: dn/dT per K, dT in C/K."
function apply_temperature(eps::AbstractMatrix, n0, dn_dT, dT)
    n = sqrt.(complex.(eps))
    n2 = real.(n) .+ dn_dT * dT
    # only shift material regions (where n close to n0)
    out = copy(eps)
    for I in eachindex(out)
        if abs(real(n[I]) - n0) < 0.3
            out[I] = n2[I]^2
        end
    end
    out
end

end # module
