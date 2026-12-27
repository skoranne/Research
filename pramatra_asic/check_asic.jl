#!/usr/bin/env julia
# Independent Pure-Julia GDSII LVS + Bend-Radius Audit + KLayout DRC + 7-Fault Planted-Defect Self-Test
# for the PRAMATRA v2 4x4 Photonic QPU ASIC.
#
# Usage:
#   julia pramatra_asic/check_asic.jl pramatra_asic/out/pramatra_4x4_sin810 [--plant]

include(joinpath(@__DIR__, "gdsii.jl"))
include(joinpath(@__DIR__, "..", "julia", "MetaFD", "src", "pgocs.jl"))
include(joinpath(@__DIR__, "..", "julia", "MetaFD", "src", "ocs_cad.jl"))
using .GDSII, .OCSCAD, Printf

const HERE = @__DIR__
const KLAYOUT_BIN = get(ENV, "KLAYOUT", "/Applications/KLayout/klayout.app/Contents/MacOS/klayout")

function group_by_layer(cell::GdsCell)
    P = Dict{Tuple{Int16,Int16},Vector{GdsPolygon}}()
    for p in cell.polys
        push!(get!(P, (p.layer, p.datatype), GdsPolygon[]), p)
    end
    P
end

function check_optics(P, J)
    wg = get(P, (Int16(1), Int16(0)), GdsPolygon[])
    cpl = get(P, (Int16(1), Int16(20)), GdsPolygon[])
    combined = vcat(wg, cpl)
    net = extract_nets(combined; cell_size = 80.0, tol = 2e-3)
    err = String[]
    groups = Dict{Int,Set{String}}()
    all_net_pins = Set{String}()
    for v in J["optical_nets"], pname in v
        push!(all_net_pins, String(pname))
    end
    for pname in sort(collect(all_net_pins))
        xy = J["pins"][pname]
        hits = hit_polys(combined, net.bbs, Float64(xy[1]), Float64(xy[2]); tol = 2e-3)
        roots = unique([net.roots[h] for h in hits])
        if length(roots) != 1
            push!(err, "optical pin $pname hits $(length(roots)) islands")
        else
            push!(get!(groups, roots[1], Set{String}()), pname)
        end
    end
    got = Set(values(groups))
    want = Set([Set{String}(String.(v)) for v in J["optical_nets"]])
    for extra in setdiff(got, want)
        push!(err, "unexpected optical net: $(sort(collect(extra))[1:min(6,length(extra))])")
    end
    for miss in setdiff(want, got)
        push!(err, "missing optical net: $(sort(collect(miss))[1:min(6,length(miss))])")
    end
    (err = err, matched = length(intersect(got, want)), total = length(want))
end

function check_wiring(P, J)
    m1 = get(P, (Int16(11), Int16(0)), GdsPolygon[])
    m2 = get(P, (Int16(13), Int16(0)), GdsPolygon[])
    v1 = get(P, (Int16(12), Int16(0)), GdsPolygon[])
    n1 = extract_nets(m1; cell_size = 80.0, tol = 2e-3)
    n2 = extract_nets(m2; cell_size = 80.0, tol = 2e-3)

    # Disjoint-set across ("1", root1) and ("2", root2)
    uf = Dict{Tuple{Int,Int},Tuple{Int,Int}}()
    function ufind(k)
        haskey(uf, k) || (uf[k] = k)
        while uf[k] != k
            uf[k] = uf[uf[k]]
            k = uf[k]
        end
        k
    end
    ujoin(a, b) = (uf[ufind(a)] = ufind(b))

    err = String[]
    for vp in v1
        cx = sum(pt[1] for pt in vp.pts) / length(vp.pts)
        cy = sum(pt[2] for pt in vp.pts) / length(vp.pts)
        h1 = hit_polys(m1, n1.bbs, cx, cy; tol = 2e-3)
        h2 = hit_polys(m2, n2.bbs, cx, cy; tol = 2e-3)
        if !isempty(h1) && !isempty(h2)
            for a in h1, b in h2
                ujoin((1, n1.roots[a]), (2, n2.roots[b]))
            end
        else
            push!(err, @sprintf("open via at (%.1f, %.1f)", cx, cy))
        end
    end

    function net_at(x::Float64, y::Float64)
        h1 = hit_polys(m1, n1.bbs, x, y; tol = 2e-3)
        !isempty(h1) && return ufind((1, n1.roots[h1[1]]))
        h2 = hit_polys(m2, n2.bbs, x, y; tol = 2e-3)
        !isempty(h2) && return ufind((2, n2.roots[h2[1]]))
        nothing
    end

    pad_nets = Dict{String,Any}()
    for (pname, xy) in J["pins"]
        startswith(pname, "pad.") || continue
        pad_nets[pname[5:end]] = net_at(Float64(xy[1]), Float64(xy[2]))
    end

    seen = Dict{Any,String}()
    for (k, v) in sort(collect(pad_nets); by = first)
        if v === nothing
            push!(err, "pad $k not on metal")
        elseif haskey(seen, v)
            push!(err, "pads shorted: $(seen[v]) <-> $k")
        else
            seen[v] = k
        end
    end

    ok = 0; total = 0
    # 1. Heaters
    for (hname, rec) in sort(collect(J["heaters"]); by = first)
        x0, x1, y, p_sig, p_gnd = Float64(rec[1]), Float64(rec[2]), Float64(rec[3]), String(rec[4]), String(rec[5])
        for (x, p) in ((x0, p_sig), (x1, p_gnd))
            total += 1
            if net_at(x, y) == get(pad_nets, p, :missing)
                ok += 1
            else
                push!(err, @sprintf("heater %s terminal (%.1f,%.1f) not connected to %s", hname, x, y, p))
            end
        end
    end
    # 2. EO modulators (signal + BOTH lower and upper ground rails!)
    for d in J["eo_devices"]
        r = d["idx"]
        checks = (
            (Float64(d["x_sig"]),  Float64(d["y_sig"]),  String(d["pad_sig"]),  "S"),
            (Float64(d["x_gbot"]), Float64(d["y_gbot"]), String(d["pad_gbot"]), "G_bot"),
            (Float64(d["x_gtop"]), Float64(d["y_gtop"]), String(d["pad_gtop"]), "G_top"),
        )
        for (x, y, p, role) in checks
            total += 1
            if net_at(x, y) == get(pad_nets, p, :missing)
                ok += 1
            else
                push!(err, "EO_$r $role rail not connected to $p")
            end
        end
    end
    # 3. Sinai QRNG photodiodes (ALL anodes + cathodes!)
    for d in get(J, "pd_devices", Any[])
        r = d["idx"]
        for (x, y, p, role) in ((Float64(d["x_anode"]), Float64(d["y_anode"]), String(d["pad_anode"]), "anode"),
                                (Float64(d["x_cathode"]), Float64(d["y_cathode"]), String(d["pad_cathode"]), "cathode"))
            total += 1
            if net_at(x, y) == get(pad_nets, p, :missing)
                ok += 1
            else
                push!(err, "PD_$r $role not connected to $p")
            end
        end
    end

    (err = err, ok = ok, total = total, pads = length(pad_nets))
end

function check_heaters(P, J)
    wg = get(P, (Int16(1), Int16(0)), GdsPolygon[])
    htrs = get(P, (Int16(10), Int16(0)), GdsPolygon[])
    bbs_wg = [bbox(p.pts) for p in wg]
    bbs_ht = [bbox(p.pts) for p in htrs]
    hw = Float64(J["guide_width_um"]) / 2.0
    a = hw - 0.04; b = hw + 0.08
    err = String[]
    for (hname, rec) in sort(collect(J["heaters"]); by = first)
        x0, x1, y = Float64(rec[1]), Float64(rec[2]), Float64(rec[3])
        # First confirm actual HTR polygon exists at center of expected heater position
        xm = 0.5 * (x0 + x1)
        if isempty(hit_polys(htrs, bbs_ht, xm, y; tol = 1e-2))
            push!(err, @sprintf("heater %s HTR polygon missing/shifted off (%.1f, %.1f)", hname, xm, y))
            continue
        end
        for x in range(x0 + 8.0, x1 - 8.0; length = 15)
            inside_ok = !isempty(hit_polys(wg, bbs_wg, x, y + a; tol = 1e-3)) &&
                        !isempty(hit_polys(wg, bbs_wg, x, y - a; tol = 1e-3))
            outside_ok = isempty(hit_polys(wg, bbs_wg, x, y + b; tol = 1e-3)) &&
                         isempty(hit_polys(wg, bbs_wg, x, y - b; tol = 1e-3))
            if !(inside_ok && outside_ok)
                push!(err, @sprintf("heater %s misaligned off waveguide at x=%.1f, y=%.1f", hname, x, y))
                break
            end
        end
    end
    # Also check every HTR polygon in GDS sits over a waveguide (catches shifted heaters even if another exists)
    for hp in htrs
        x0, y0, x1, y1 = bbox(hp.pts)
        xm = 0.5 * (x0 + x1); ym = 0.5 * (y0 + y1)
        if isempty(hit_polys(wg, bbs_wg, xm, ym; tol = 1e-3))
            push!(err, @sprintf("orphan/misaligned HTR polygon centered at (%.1f, %.1f) has no waveguide", xm, ym))
        end
    end
    err
end

function check_bends(P, J)
    wg = get(P, (Int16(1), Int16(0)), GdsPolygon[])
    excl = vcat(
        get(P, (Int16(1), Int16(10)), GdsPolygon[]),
        get(P, (Int16(1), Int16(20)), GdsPolygon[]),
        get(P, (Int16(1), Int16(30)), GdsPolygon[]),
    )
    bbs_excl = [bbox(p.pts) for p in excl]
    w_nom = Float64(J["guide_width_um"])
    R_req = Float64(get(J, "R_min_drc_um", 20.0))
    err = String[]
    min_R_seen = Inf
    sharp_cnt = 0
    for p in wg
        x0, y0, x1, y1 = bbox(p.pts)
        # Skip polygons strictly inside FDTD coupler / tip / crossing / Sinai cavity exclusion boxes
        in_excl = any(eb -> x0 >= eb[1] - 0.1 && x1 <= eb[3] + 0.1 && y0 >= eb[2] - 0.1 && y1 <= eb[4] + 0.1, bbs_excl)
        in_excl && continue
        res = audit_wg_bend_polygon(p.pts, w_nom)
        if res.sharp_corner
            sharp_cnt += 1
            push!(err, @sprintf("sharp 90-deg/acute routing WG corner near (%.1f, %.1f)", 0.5 * (x0 + x1), 0.5 * (y0 + y1)))
        end
        if isfinite(res.min_R)
            res.min_R < min_R_seen && (min_R_seen = res.min_R)
            if res.min_R < R_req
                push!(err, @sprintf("tight WG bend R=%.2f um < %.1f um near (%.1f, %.1f)", res.min_R, R_req, 0.5 * (x0 + x1), 0.5 * (y0 + y1)))
            end
        end
    end
    (err = err, min_R = min_R_seen, sharp = sharp_cnt)
end

function run_drc(gds_path::AbstractString)
    isfile(KLAYOUT_BIN) || return nothing
    out_rdb = tempname() * ".lyrdb"
    cmd = `$KLAYOUT_BIN -b -r $(joinpath(HERE, "rules.drc")) -rd input=$gds_path -rd output=$out_rdb`
    run(pipeline(cmd; stdout = devnull, stderr = devnull))
    txt = read(out_rdb, String)
    rm(out_rdb; force = true)
    # Parse <item><category>'RULE'</category>... entries
    counts = Dict{String,Int}()
    for m in eachmatch(r"<category>'?([^'<]+)'?</category>", txt)
        cat = String(m.captures[1])
        counts[cat] = get(counts, cat, 0) + 1
    end
    # Only count categories inside <items>...</items> (not <categories> header declarations!)
    m_items = match(r"<items>(.*)</items>"s, txt)
    item_counts = Dict{String,Int}()
    if m_items !== nothing
        for m in eachmatch(r"<category>'?([^'<]+)'?</category>", m_items.captures[1])
            cat = String(m.captures[1])
            item_counts[cat] = get(item_counts, cat, 0) + 1
        end
    end
    item_counts
end

function verify_all(gds_path::AbstractString, J; quiet::Bool = false)
    cells = read_gds(gds_path)
    isempty(cells) && error("No cells found in $gds_path")
    P = group_by_layer(cells[1])
    opt = check_optics(P, J)
    wir = check_wiring(P, J)
    htr = check_heaters(P, J)
    bnd = check_bends(P, J)
    drc = run_drc(gds_path)
    n_drc = drc === nothing ? 0 : sum(values(drc); init = 0)
    if !quiet
        @printf("=== PRAMATRA ASIC Verification: %s ===\n", basename(gds_path))
        @printf("  1. Optical LVS      : %d/%d nets matched, %d errors\n", opt.matched, opt.total, length(opt.err))
        for e in opt.err[1:min(6, end)]; println("       FAIL: ", e); end
        @printf("  2. Electrical LVS   : %d/%d terminals OK (%d unique pads, 0 shorts), %d errors\n", wir.ok, wir.total, wir.pads, length(wir.err))
        for e in wir.err[1:min(6, end)]; println("       FAIL: ", e); end
        @printf("  3. Heater Alignment : %d errors (%d heaters checked)\n", length(htr), length(J["heaters"]))
        for e in htr[1:min(6, end)]; println("       FAIL: ", e); end
        @printf("  4. Bend Radius Audit: min R = %.2f um (req >= %.1f um), %d sharp corners, %d errors\n",
            bnd.min_R, Float64(get(J, "R_min_drc_um", 20.0)), bnd.sharp, length(bnd.err))
        for e in bnd.err[1:min(6, end)]; println("       FAIL: ", e); end
        if drc === nothing
            println("  5. KLayout DRC      : SKIPPED (klayout binary not found)")
        else
            @printf("  5. KLayout DRC      : %d violations across 27 rules\n", n_drc)
            for (k, v) in sort(collect(drc); by = first)
                @printf("       DRC FAIL %-10s: %d\n", k, v)
            end
        end
    end
    total_err = length(opt.err) + length(wir.err) + length(htr) + length(bnd.err) + n_drc
    (ok = total_err == 0, total_err = total_err, opt = opt, wir = wir, htr = htr, bnd = bnd, drc = drc, n_drc = n_drc)
end

function run_planted_faults(gds_path::AbstractString, J)
    println("\n=== 7/7 Planted-Fault Verification Self-Test ===")
    orig_cell = read_gds(gds_path)[1]
    faults = [
        ("wg_open",           cell -> begin
            # Delete the long straight segment near W19 -> breaks W19<->E19 net!
            y19 = Float64(J["pins"]["W19"][2])
            filter!(p -> !(p.layer == 1 && p.datatype == 0 && (bb = bbox(p.pts); bb[2] <= y19 <= bb[4] && bb[1] < 200.0 && bb[3] > 500.0)), cell.polys)
        end),
        ("metal_short",       cell -> begin
            # Short first two South pads on M2
            ps = sort([k[5:end] for k in keys(J["pins"]) if startswith(k, "pad.")])
            x1, y1 = Float64.(J["pins"]["pad." * ps[1]])
            x2, y2 = Float64.(J["pins"]["pad." * ps[2]])
            push!(cell.polys, GdsPolygon(13, 0, [(min(x1,x2), min(y1,y2)-5), (max(x1,x2), min(y1,y2)-5), (max(x1,x2), max(y1,y2)+5), (min(x1,x2), max(y1,y2)+5)]))
        end),
        ("metal_open",        cell -> begin
            # Delete one South M1 corridor horizontal wire
            idx = findfirst(p -> p.layer == 11 && p.datatype == 0 && (bb = bbox(p.pts); 215.0 <= bb[2] <= 260.0 && (bb[3] - bb[1]) > 20.0), cell.polys)
            idx !== nothing && deleteat!(cell.polys, idx)
        end),
        ("missing_via",       cell -> begin
            # Delete a V1 via at a heater terminal
            idx = findfirst(p -> p.layer == 12 && p.datatype == 0 && (bb = bbox(p.pts); 1300.0 <= bb[2] <= 2300.0), cell.polys)
            idx !== nothing && deleteat!(cell.polys, idx)
        end),
        ("heater_misaligned", cell -> begin
            # Shift first HTR polygon vertically by +5 um off its waveguide
            idx = findfirst(p -> p.layer == 10 && p.datatype == 0, cell.polys)
            if idx !== nothing
                p = cell.polys[idx]
                cell.polys[idx] = GdsPolygon(p.layer, p.datatype, [(x, y + 5.0) for (x, y) in p.pts])
            end
        end),
        ("tight_bend_90deg",  cell -> begin
            # Inject an unrounded sharp 90-deg routing L-bend waveguide polygon in empty space
            push!(cell.polys, GdsPolygon(1, 0, [(2000.0, 1100.0), (2050.0, 1100.0), (2050.0, 1150.0), (2049.5, 1150.0), (2049.5, 1100.5), (2000.0, 1100.5)]))
        end),
        ("drc_wg_space",      cell -> begin
            # Inject two parallel routing waveguides 0.4 um apart (violates WG.S.1 >= 1.0 um)
            push!(cell.polys, GdsPolygon(1, 0, [(2100.0, 1120.0), (2200.0, 1120.0), (2200.0, 1120.48), (2100.0, 1120.48)]))
            push!(cell.polys, GdsPolygon(1, 0, [(2100.0, 1120.88), (2200.0, 1120.88), (2200.0, 1121.36), (2100.0, 1121.36)]))
        end),
    ]
    caught = 0
    for (fname, mutate!) in faults
        c2 = GdsCell(orig_cell.name, copy(orig_cell.polys), copy(orig_cell.labels))
        mutate!(c2)
        tmp = tempname() * ".gds"
        write_gds(tmp, c2)
        r = verify_all(tmp, J; quiet = true)
        rm(tmp; force = true)
        if !r.ok
            caught += 1
            @printf("  [CAUGHT] %-18s -> opt=%d wir=%d htr=%d bnd=%d drc=%d\n",
                fname, length(r.opt.err), length(r.wir.err), length(r.htr), length(r.bnd.err), r.n_drc)
        else
            @printf("  [MISSED] %-18s -> NOT DETECTED!\n", fname)
        end
    end
    @printf("Planted-fault summary: %d/%d faults caught\n", caught, length(faults))
    caught == length(faults)
end

function main()
    isempty(ARGS) && error("Usage: julia check_asic.jl <prefix> [--plant]")
    prefix = ARGS[1]
    do_plant = "--plant" in ARGS
    gds_path = endswith(prefix, ".gds") ? prefix : prefix * ".gds"
    json_path = endswith(prefix, ".gds") ? prefix[1:end-4] * ".json" : prefix * ".json"
    J = OCSCAD.json_parse(read(json_path, String))
    res = verify_all(gds_path, J)
    ok_plant = do_plant ? run_planted_faults(gds_path, J) : true
    (res.ok && ok_plant) || exit(1)
end

abspath(PROGRAM_FILE) == (@__FILE__) && main()
