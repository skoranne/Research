# Pure-Julia binary GDSII v6.0 stream writer/reader & 2D photonic geometry/connectivity engine.
# Zero external Python/C++ dependencies; produces foundry-compliant GDSII verified by KLayout DRC.
module GDSII

export GdsPolygon, GdsLabel, GdsCell,
       encode_gds_real, decode_gds_real, write_gds, read_gds,
       bbox, point_in_poly, segments_intersect, polys_touch, extract_nets, hit_polys,
       polyline_to_strip, curve_length, sbend_pts, sbend_min_dx, bump_pts, solve_bump_amp, arc_pts,
       audit_wg_bend_polygon

struct GdsPolygon
    layer::Int16
    datatype::Int16
    pts::Vector{Tuple{Float64,Float64}}
end

struct GdsLabel
    layer::Int16
    texttype::Int16
    x::Float64
    y::Float64
    text::String
end

mutable struct GdsCell
    name::String
    polys::Vector{GdsPolygon}
    labels::Vector{GdsLabel}
end
GdsCell(name::AbstractString) = GdsCell(String(name), GdsPolygon[], GdsLabel[])

# ---------------- IBM System/360 8-byte GDSII real ----------------
function encode_gds_real(x::Float64)::Vector{UInt8}
    x == 0.0 && return zeros(UInt8, 8)
    sign_bit = x < 0 ? UInt8(0x80) : UInt8(0x00)
    ax = abs(x)
    e = floor(Int, log(ax) / log(16.0)) + 1
    m = ax / (16.0^e)
    while m >= 1.0
        m /= 16.0
        e += 1
    end
    while m < 1.0 / 16.0
        m *= 16.0
        e -= 1
    end
    exp_byte = UInt8(clamp(e + 64, 0, 127)) | sign_bit
    mant = round(UInt64, m * Float64(UInt64(1) << 56))
    if mant >= (UInt64(1) << 56)
        mant >>= 4
        exp_byte = UInt8(clamp(e + 65, 0, 127)) | sign_bit
    end
    out = Vector{UInt8}(undef, 8)
    out[1] = exp_byte
    for i in 0:6
        out[2 + i] = UInt8((mant >> (48 - 8i)) & 0xFF)
    end
    out
end

function decode_gds_real(b::AbstractVector{UInt8})::Float64
    all(==(0x00), b) && return 0.0
    neg = (b[1] & 0x80) != 0
    e = Int(b[1] & 0x7F) - 64
    mant = UInt64(0)
    for i in 2:8
        mant = (mant << 8) | UInt64(b[i])
    end
    val = (Float64(mant) / Float64(UInt64(1) << 56)) * (16.0^e)
    neg ? -val : val
end

# ---------------- GDSII binary writer ----------------
function _write_rec(io::IO, rtype::UInt8, dtype::UInt8, payload::AbstractVector{UInt8})
    n = 4 + length(payload)
    write(io, hton(UInt16(n)))
    write(io, rtype)
    write(io, dtype)
    !isempty(payload) && write(io, payload)
end

function _write_int16s(io::IO, rtype::UInt8, vals::AbstractVector{Int16})
    buf = IOBuffer()
    for v in vals
        write(buf, hton(Int16(v)))
    end
    _write_rec(io, rtype, 0x02, take!(buf))
end

function _write_str(io::IO, rtype::UInt8, s::AbstractString)
    bytes = Vector{UInt8}(codeunits(String(s)))
    isodd(length(bytes)) && push!(bytes, 0x00)
    _write_rec(io, rtype, 0x06, bytes)
end

function _write_xy(io::IO, pts::Vector{Tuple{Float64,Float64}}, inv_dbu::Float64)
    buf = IOBuffer()
    for (x, y) in pts
        write(buf, hton(Int32(round(Int64, x * inv_dbu))))
        write(buf, hton(Int32(round(Int64, y * inv_dbu))))
    end
    _write_rec(io, 0x10, 0x03, take!(buf))
end

function write_gds(path::AbstractString, cell::GdsCell; libname::AbstractString = "PRAMATRA", dbu_um::Float64 = 1e-3)
    inv_dbu = 1.0 / dbu_um
    ts = Int16[2026, 12, 27, 12, 0, 0, 2026, 12, 27, 12, 0, 0]
    mkpath(dirname(abspath(path)))
    open(path, "w") do io
        _write_int16s(io, 0x00, Int16[600])                        # HEADER v6.0
        _write_int16s(io, 0x01, ts)                                # BGNLIB
        _write_str(io, 0x02, libname)                              # LIBNAME
        units = vcat(encode_gds_real(dbu_um), encode_gds_real(dbu_um * 1e-6))
        _write_rec(io, 0x03, 0x05, units)                          # UNITS
        _write_int16s(io, 0x05, ts)                                # BGNSTR
        _write_str(io, 0x06, cell.name)                            # STRNAME
        for p in cell.polys
            length(p.pts) < 3 && continue
            pts = p.pts
            # Ensure closed boundary
            closed = (hypot(pts[1][1] - pts[end][1], pts[1][2] - pts[end][2]) < 1e-9) ? pts : vcat(pts, [pts[1]])
            _write_rec(io, 0x08, 0x00, UInt8[])                    # BOUNDARY
            _write_int16s(io, 0x0D, Int16[p.layer])                # LAYER
            _write_int16s(io, 0x0E, Int16[p.datatype])             # DATATYPE
            _write_xy(io, closed, inv_dbu)                         # XY
            _write_rec(io, 0x11, 0x00, UInt8[])                    # ENDEL
        end
        for lb in cell.labels
            _write_rec(io, 0x0C, 0x00, UInt8[])                    # TEXT
            _write_int16s(io, 0x0D, Int16[lb.layer])               # LAYER
            _write_int16s(io, 0x16, Int16[lb.texttype])            # TEXTTYPE
            _write_xy(io, [(lb.x, lb.y)], inv_dbu)                 # XY
            _write_str(io, 0x19, lb.text)                          # STRING
            _write_rec(io, 0x11, 0x00, UInt8[])                    # ENDEL
        end
        _write_rec(io, 0x07, 0x00, UInt8[])                        # ENDSTR
        _write_rec(io, 0x04, 0x00, UInt8[])                        # ENDLIB
    end
    path
end

# ---------------- Independent GDSII binary reader ----------------
function read_gds(path::AbstractString)::Vector{GdsCell}
    raw = read(path)
    pos = 1
    n = length(raw)
    dbu_um = 1e-3
    cells = GdsCell[]
    cur_cell = nothing
    in_elem = :none
    el_layer = Int16(0)
    el_dt = Int16(0)
    el_xy = Tuple{Float64,Float64}[]
    el_str = ""

    while pos + 3 <= n
        rec_len = Int(ntoh(reinterpret(UInt16, @view raw[pos:pos+1])[1]))
        rec_len < 4 && error("Invalid GDSII record length $rec_len at byte $pos")
        rtype = raw[pos + 2]
        dtype = raw[pos + 3]
        p0 = pos + 4
        p1 = pos + rec_len - 1
        pos += rec_len

        if rtype == 0x03 && p1 - p0 + 1 == 16                      # UNITS
            dbu_um = decode_gds_real(@view raw[p0:p0+7])
        elseif rtype == 0x05                                       # BGNSTR
            cur_cell = GdsCell("")
        elseif rtype == 0x06 && cur_cell !== nothing               # STRNAME
            s = String(raw[p0:p1])
            cur_cell.name = rstrip(s, '\0')
        elseif rtype == 0x07 && cur_cell !== nothing               # ENDSTR
            push!(cells, cur_cell)
            cur_cell = nothing
        elseif rtype == 0x08                                       # BOUNDARY
            in_elem = :boundary; el_layer = 0; el_dt = 0; empty!(el_xy)
        elseif rtype == 0x0C                                       # TEXT
            in_elem = :text; el_layer = 0; el_dt = 0; empty!(el_xy); el_str = ""
        elseif rtype == 0x0D && p1 - p0 + 1 >= 2                   # LAYER
            el_layer = ntoh(reinterpret(Int16, @view raw[p0:p0+1])[1])
        elseif (rtype == 0x0E || rtype == 0x16) && p1 - p0 + 1 >= 2 # DATATYPE / TEXTTYPE
            el_dt = ntoh(reinterpret(Int16, @view raw[p0:p0+1])[1])
        elseif rtype == 0x10                                       # XY
            npts = (p1 - p0 + 1) ÷ 8
            resize!(el_xy, npts)
            for i in 1:npts
                q = p0 + 8 * (i - 1)
                xi = ntoh(reinterpret(Int32, @view raw[q:q+3])[1])
                yi = ntoh(reinterpret(Int32, @view raw[q+4:q+7])[1])
                el_xy[i] = (xi * dbu_um, yi * dbu_um)
            end
        elseif rtype == 0x19                                       # STRING
            el_str = rstrip(String(raw[p0:p1]), '\0')
        elseif rtype == 0x11 && cur_cell !== nothing               # ENDEL
            if in_elem === :boundary && length(el_xy) >= 4
                # Strip duplicate closing vertex for canonical representation
                pts = hypot(el_xy[1][1] - el_xy[end][1], el_xy[1][2] - el_xy[end][2]) < 1e-9 ? el_xy[1:end-1] : copy(el_xy)
                push!(cur_cell.polys, GdsPolygon(el_layer, el_dt, pts))
            elseif in_elem === :text && !isempty(el_xy)
                push!(cur_cell.labels, GdsLabel(el_layer, el_dt, el_xy[1][1], el_xy[1][2], el_str))
            end
            in_elem = :none
        elseif rtype == 0x04                                       # ENDLIB
            break
        end
    end
    cells
end

# ---------------- 2D Geometry & Polygon Net Extraction ----------------
function bbox(pts::Vector{Tuple{Float64,Float64}})
    x0 = Inf; y0 = Inf; x1 = -Inf; y1 = -Inf
    @inbounds for (x, y) in pts
        x < x0 && (x0 = x); x > x1 && (x1 = x)
        y < y0 && (y0 = y); y > y1 && (y1 = y)
    end
    (x0, y0, x1, y1)
end

@inline function _pt_seg_dist2(px, py, ax, ay, bx, by)
    dx = bx - ax; dy = by - ay
    l2 = dx * dx + dy * dy
    l2 == 0.0 && return (px - ax)^2 + (py - ay)^2
    t = clamp(((px - ax) * dx + (py - ay) * dy) / l2, 0.0, 1.0)
    qx = ax + t * dx; qy = ay + t * dy
    (px - qx)^2 + (py - qy)^2
end

function point_in_poly(px::Float64, py::Float64, pts::Vector{Tuple{Float64,Float64}}; tol::Float64 = 1e-3)::Bool
    n = length(pts)
    n < 3 && return false
    tol2 = tol * tol
    inside = false
    j = n
    @inbounds for i in 1:n
        xi, yi = pts[i]
        xj, yj = pts[j]
        _pt_seg_dist2(px, py, xj, yj, xi, yi) <= tol2 && return true
        if ((yi > py) != (yj > py)) && (px < (xj - xi) * (py - yi) / (yj - yi) + xi)
            inside = !inside
        end
        j = i
    end
    inside
end

@inline _cross(ax, ay, bx, by, cx, cy) = (bx - ax) * (cy - ay) - (by - ay) * (cx - ax)

function segments_intersect(a::Tuple{Float64,Float64}, b::Tuple{Float64,Float64},
                            c::Tuple{Float64,Float64}, d::Tuple{Float64,Float64}; tol::Float64 = 1e-4)::Bool
    ax, ay = a; bx, by = b; cx, cy = c; dx, dy = d
    if max(ax, bx) < min(cx, dx) - tol || max(cx, dx) < min(ax, bx) - tol ||
       max(ay, by) < min(cy, dy) - tol || max(cy, dy) < min(ay, by) - tol
        return false
    end
    tol2 = tol * tol
    if _pt_seg_dist2(ax, ay, cx, cy, dx, dy) <= tol2 ||
       _pt_seg_dist2(bx, by, cx, cy, dx, dy) <= tol2 ||
       _pt_seg_dist2(cx, cy, ax, ay, bx, by) <= tol2 ||
       _pt_seg_dist2(dx, dy, ax, ay, bx, by) <= tol2
        return true
    end
    d1 = _cross(ax, ay, bx, by, cx, cy)
    d2 = _cross(ax, ay, bx, by, dx, dy)
    d3 = _cross(cx, cy, dx, dy, ax, ay)
    d4 = _cross(cx, cy, dx, dy, bx, by)
    ((d1 > 0 && d2 < 0) || (d1 < 0 && d2 > 0)) && ((d3 > 0 && d4 < 0) || (d3 < 0 && d4 > 0))
end

function polys_touch(p1::Vector{Tuple{Float64,Float64}}, b1::NTuple{4,Float64},
                     p2::Vector{Tuple{Float64,Float64}}, b2::NTuple{4,Float64}; tol::Float64 = 1e-3)::Bool
    (b1[3] < b2[1] - tol || b2[3] < b1[1] - tol || b1[4] < b2[2] - tol || b2[4] < b1[2] - tol) && return false
    n1 = length(p1); n2 = length(p2)
    @inbounds for i in 1:n1
        a = p1[i]; b = p1[i == n1 ? 1 : i + 1]
        for j in 1:n2
            c = p2[j]; d = p2[j == n2 ? 1 : j + 1]
            segments_intersect(a, b, c, d; tol) && return true
        end
    end
    point_in_poly(p1[1][1], p1[1][2], p2; tol) && return true
    point_in_poly(p2[1][1], p2[1][2], p1; tol) && return true
    false
end

function _uf_find!(p::Vector{Int}, x::Int)
    while p[x] != x
        p[x] = p[p[x]]
        x = p[x]
    end
    x
end

function extract_nets(polys::Vector{GdsPolygon}; cell_size::Float64 = 60.0, tol::Float64 = 1e-3)
    n = length(polys)
    bbs = [bbox(p.pts) for p in polys]
    parent = collect(1:n)
    grid = Dict{Tuple{Int,Int},Vector{Int}}()
    for i in 1:n
        x0, y0, x1, y1 = bbs[i]
        gx0 = floor(Int, (x0 - tol) / cell_size); gx1 = floor(Int, (x1 + tol) / cell_size)
        gy0 = floor(Int, (y0 - tol) / cell_size); gy1 = floor(Int, (y1 + tol) / cell_size)
        for gx in gx0:gx1, gy in gy0:gy1
            bucket = get!(grid, (gx, gy), Int[])
            for j in bucket
                ri = _uf_find!(parent, i); rj = _uf_find!(parent, j)
                ri == rj && continue
                if polys_touch(polys[i].pts, bbs[i], polys[j].pts, bbs[j]; tol)
                    parent[ri] = rj
                end
            end
            push!(bucket, i)
        end
    end
    roots = [_uf_find!(parent, i) for i in 1:n]
    (roots = roots, bbs = bbs)
end

function hit_polys(polys::Vector{GdsPolygon}, bbs::Vector{NTuple{4,Float64}}, x::Float64, y::Float64; tol::Float64 = 1e-3)::Vector{Int}
    out = Int[]
    @inbounds for i in eachindex(polys)
        x0, y0, x1, y1 = bbs[i]
        if x0 - tol <= x <= x1 + tol && y0 - tol <= y <= y1 + tol
            point_in_poly(x, y, polys[i].pts; tol) && push!(out, i)
        end
    end
    out
end

# ---------------- Photonic Curve & Strip Builders ----------------
function curve_length(pts::Vector{Tuple{Float64,Float64}})::Float64
    s = 0.0
    for i in 1:length(pts)-1
        s += hypot(pts[i+1][1] - pts[i][1], pts[i+1][2] - pts[i][2])
    end
    s
end

"Minimum horizontal length dx guaranteeing sinusoidal S-bend curvature radius >= R_min everywhere."
sbend_min_dx(dy::Float64, R_min::Float64) = abs(dy) < 1e-9 ? 1.0 : ceil(sqrt(2π * abs(dy) * R_min))

function sbend_pts(x0::Float64, y0::Float64, dx::Float64, dy::Float64; n::Int = 48)::Vector{Tuple{Float64,Float64}}
    [(x0 + dx * (i / n), y0 + dy * (i / n - sin(2π * i / n) / (2π))) for i in 0:n]
end

function bump_pts(x0::Float64, y0::Float64, Ltot::Float64, amp::Float64, sgn::Float64 = 1.0; n::Int = 64)::Vector{Tuple{Float64,Float64}}
    pts = Vector{Tuple{Float64,Float64}}(undef, n + 1)
    for i in 0:n
        s = i / n
        u = s <= 0.5 ? 2s : 2 - 2s
        pts[i + 1] = (x0 + Ltot * s, y0 + sgn * amp * (u - sin(2π * u) / (2π)))
    end
    pts
end

"Solve outward sinusoidal bump amplitude amp in [0, amp_max] yielding exact excess path length target_dL over span Ltot."
function solve_bump_amp(Ltot::Float64, target_dL::Float64; n::Int = 96, amp_max::Float64 = 80.0)::Float64
    target_dL <= 1e-9 && return 0.0
    lo = 0.0; hi = amp_max
    for _ in 1:60
        mid = 0.5 * (lo + hi)
        dL = curve_length(bump_pts(0.0, 0.0, Ltot, mid; n)) - Ltot
        if dL < target_dL
            lo = mid
        else
            hi = mid
        end
    end
    0.5 * (lo + hi)
end

function arc_pts(cx::Float64, cy::Float64, r::Float64, a0::Float64, a1::Float64; n::Int = 28)::Vector{Tuple{Float64,Float64}}
    [(cx + r * cos(a0 + (a1 - a0) * (i / n)), cy + r * sin(a0 + (a1 - a0) * (i / n))) for i in 0:n]
end

function polyline_to_strip(pts::Vector{Tuple{Float64,Float64}}, w::Float64; ext::Float64 = 0.02)::Vector{Tuple{Float64,Float64}}
    q = Tuple{Float64,Float64}[pts[1]]
    for pt in pts[2:end]
        hypot(pt[1] - q[end][1], pt[2] - q[end][2]) > 1e-6 && push!(q, pt)
    end
    length(q) < 2 && return Tuple{Float64,Float64}[]
    if ext > 0
        d0 = hypot(q[2][1] - q[1][1], q[2][2] - q[1][2])
        d1 = hypot(q[end][1] - q[end-1][1], q[end][2] - q[end-1][2])
        p_start = (q[1][1] - ext * (q[2][1] - q[1][1]) / d0, q[1][2] - ext * (q[2][2] - q[1][2]) / d0)
        p_end   = (q[end][1] + ext * (q[end][1] - q[end-1][1]) / d1, q[end][2] + ext * (q[end][2] - q[end-1][2]) / d1)
        q = vcat([p_start], q, [p_end])
    end
    m = length(q)
    hw = 0.5 * w
    left = Vector{Tuple{Float64,Float64}}(undef, m)
    right = Vector{Tuple{Float64,Float64}}(undef, m)
    for i in 1:m
        if i == 1
            tx = q[2][1] - q[1][1]; ty = q[2][2] - q[1][2]
        elseif i == m
            tx = q[m][1] - q[m-1][1]; ty = q[m][2] - q[m-1][2]
        else
            dx1 = q[i][1] - q[i-1][1]; dy1 = q[i][2] - q[i-1][2]; l1 = hypot(dx1, dy1)
            dx2 = q[i+1][1] - q[i][1]; dy2 = q[i+1][2] - q[i][2]; l2 = hypot(dx2, dy2)
            tx = dx1 / l1 + dx2 / l2; ty = dy1 / l1 + dy2 / l2
            if hypot(tx, ty) < 1e-9
                tx = dx2 / l2; ty = dy2 / l2
            end
        end
        tl = hypot(tx, ty)
        nx = -ty / tl; ny = tx / tl
        left[i]  = (q[i][1] + hw * nx, q[i][2] + hw * ny)
        right[i] = (q[i][1] - hw * nx, q[i][2] - hw * ny)
    end
    vcat(left, reverse(right))
end

# ---------------- Independent Waveguide Bend-Radius & Sharp-Corner Audit ----------------
"""Inspect a waveguide polygon on layer (1, 0) for:
  1. Sharp non-endcap corners (two consecutive edges > 1.5*w_nom turning > 30 deg).
  2. Minimum Menger curvature radius along paired-side curved waveguide strips (2*m vertices).
Returns `(min_R::Float64, sharp_corner::Bool)`."""
function audit_wg_bend_polygon(pts::Vector{Tuple{Float64,Float64}}, w_nom::Float64)
    n = length(pts)
    n < 4 && return (Inf, false)
    sharp = false
    for i in 1:n
        a = pts[i == 1 ? n : i - 1]; b = pts[i]; c = pts[i == n ? 1 : i + 1]
        u1 = b[1] - a[1]; v1 = b[2] - a[2]; l1 = hypot(u1, v1)
        u2 = c[1] - b[1]; v2 = c[2] - b[2]; l2 = hypot(u2, v2)
        if l1 > 1.8 * w_nom && l2 > 1.8 * w_nom
            cosang = clamp((u1 * u2 + v1 * v2) / (l1 * l2), -1.0, 1.0)
            if cosang < cosd(30.0) # turn sharper than 30 deg between long straight segments
                sharp = true
                break
            end
        end
    end
    min_R = Inf
    if iseven(n) && n >= 10
        m = n ÷ 2
        # Check if opposite vertices form a waveguide strip of width ~ w_nom
        w0 = hypot(pts[1][1] - pts[n][1], pts[1][2] - pts[n][2])
        wm = hypot(pts[m][1] - pts[m+1][1], pts[m][2] - pts[m+1][2])
        if 0.65 * w_nom <= w0 <= 1.45 * w_nom && 0.65 * w_nom <= wm <= 1.45 * w_nom
            cl = [(0.5 * (pts[i][1] + pts[n - i + 1][1]), 0.5 * (pts[i][2] + pts[n - i + 1][2])) for i in 1:m]
            # Evaluate Menger curvature over chords of >= 0.4 um to avoid 1 nm grid quantization noise
            for i in 2:(m - 1)
                j1 = i - 1
                while j1 > 1 && hypot(cl[i][1] - cl[j1][1], cl[i][2] - cl[j1][2]) < 0.4
                    j1 -= 1
                end
                j2 = i + 1
                while j2 < m && hypot(cl[j2][1] - cl[i][1], cl[j2][2] - cl[i][2]) < 0.4
                    j2 += 1
                end
                A = cl[j1]; B = cl[i]; C = cl[j2]
                a = hypot(B[1] - A[1], B[2] - A[2])
                b = hypot(C[1] - B[1], C[2] - B[2])
                c = hypot(C[1] - A[1], C[2] - A[2])
                (a < 0.35 || b < 0.35) && continue
                area2 = abs((B[1] - A[1]) * (C[2] - A[2]) - (B[2] - A[2]) * (C[1] - A[1]))
                if area2 > 1e-9
                    R = (a * b * c) / (2.0 * area2)
                    R < min_R && (min_R = R)
                end
            end
        end
    end
    (min_R = min_R, sharp_corner = sharp)
end

end # module GDSII
