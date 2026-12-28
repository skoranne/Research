#!/usr/bin/env julia
# Script 127: Shor's Algorithm Feasibility Study into PG(2,q1) x PG(2,q2) Decomposition,
# Quantum FlowAlgebra (JuliaXLS APL) Compilation (SHOR, AQFT, QFT, GROVER),
# Project JSON -> Backend Binary GDSII PIC ASIC Build, and Zero-Mask Reprogramming Verification.
#
# Run: julia --project=julia/MetaFD julia/MetaFD/scripts/127_shor_pg_flow_asic.jl

using LinearAlgebra, Printf, SHA

const SRC = joinpath(@__DIR__, "..", "src")
for f in ("pgocs.jl", "ocs_cad.jl", "qpu_flow_algebra.jl", "qpu_reprog_cad.jl")
    include(joinpath(SRC, f))
end
using .PGOCS, .OCSCAD, .QPUFlowAlgebra, .QPUReprogCAD

const OUT_DIR = joinpath(@__DIR__, "..", "results", "pramatra")
mkpath(OUT_DIR)
const LOG_TXT  = joinpath(OUT_DIR, "shor_pg_flow_asic.txt")
const LOG_JSON = joinpath(OUT_DIR, "shor_pg_flow_asic.json")
const logio = open(LOG_TXT, "w")
say(a...) = (s = string(a...); println(s); println(logio, s); flush(stdout); flush(logio))

say("# PRAMATRA — Shor PG(2,q1)xPG(2,q2) Feasibility, FlowAlgebra (APL), 7-Stage Bitstream & Reprogrammable PIC ASIC")

# ------------------------------------------------------------------------------
# PART 1: Shor's Algorithm Feasibility Study into PG(2, q1) x PG(2, q2)
# ------------------------------------------------------------------------------
say("\n== PART 1: Shor's Algorithm Feasibility Study into PG(2,q1) x PG(2,q2) (Bicycle QLDPC, p_th = 0.0062) ==")
shor_bb = shor_pg_feasibility_study(; bit_sizes = [4, 5, 16, 64, 128, 256, 512, 1024, 2048],
                                    regimes = ["target_ft", "realistic_3sig", "pessimistic_trim", "pessimistic_raw"],
                                    code_family = "bicycle_qldpc")

say("Target       | Regime           | p_phys | LogQ | Toffolis    | CycDict(Saved) | d*  | PhysQ       | Chiplets  | Fabric                | IL(P/S dB) | Runtime     | Verdict")
say("-"^170)
for r in shor_bb
    rt_s = !r["feasible"] ? "—" :
           r["runtime_s"] < 1.0 ? @sprintf("%.2f ms", r["runtime_s"]*1e3) :
           r["runtime_s"] < 3600 ? @sprintf("%.1f s", r["runtime_s"]) :
           @sprintf("%.2f hr", r["runtime_s"]/3600)
    cd_s = @sprintf("%s(%4.1f%%)", r["aqft_dict"], r["aqft_cphase_saved_pct"])
    say(@sprintf("%-12s | %-16s | %.4f | %4d | %11.2e | %-14s | %3d | %11d | %9d | %-21s | %4.2f/%4.2f  | %-11s | %s",
        r["label"], r["regime_id"], r["p_phys"], r["n_logical"], Float64(r["n_toffoli"]),
        cd_s, r["d_required"], r["phys_total_qubits"], r["chiplets_4x4"],
        first(r["fabric"], 21), r["il_pod_dB"], r["il_spine_dB"], rt_s, r["verdict"]))
end

say("\n== PART 1B: Surface-Code Fallback Check at Pessimistic + Trim (p_phys = 0.0055 < p_th_surface = 0.0088) ==")
shor_surf = shor_pg_feasibility_study(; bit_sizes = [16, 128, 2048],
                                      regimes = ["realistic_3sig", "pessimistic_trim", "pessimistic_raw"],
                                      code_family = "surface")
for r in shor_surf
    say(@sprintf("  Surface %-8s | %-16s | p=%.4f | d*=%2d | PhysQ=%10d | Chips=%8d | Fabric=%-17s | %s",
        r["label"], r["regime_id"], r["p_phys"], r["d_required"], r["phys_total_qubits"], r["chiplets_4x4"],
        first(r["fabric"], 17), r["verdict"]))
end

# ------------------------------------------------------------------------------
# PART 2: Quantum FlowAlgebra (JuliaXLS APL) Compilation across SHOR, AQFT, QFT, GROVER
# ------------------------------------------------------------------------------
say("\n== PART 2: Quantum FlowAlgebra (JuliaXLS APL Notation) Compilation -> PRAMATRA ==")
flow_reports = Dict{String,Any}[]
for pr in FLOW_PRESETS
    fp = compile_flow_program(pr["flow_code"])
    sc = error_aware_scaleout(n_logical = fp.n_logical, n_t_gates = fp.n_t_gates,
                              depth_cycles = fp.depth_est, p_phys = 0.0025,
                              code_family = "bicycle_qldpc")
    say(@sprintf("  %-18s | alg=%-14s | logQ=%4d | CPhase=%5d | Toff=%10.2e | T=%10.2e | d*=%2d | PhysQ=%8d | Fabric=%s | APL=%s",
        fp.name, fp.algorithm, fp.n_logical, fp.n_cphase, Float64(fp.n_toffoli), Float64(fp.n_t_gates),
        sc["d_required"], sc["phys_total_qubits"], sc["recommended_fabric"], join(fp.apl_ops_used, " ")))
    push!(flow_reports, Dict("name" => fp.name, "algorithm" => fp.algorithm, "n_logical" => fp.n_logical,
                             "n_cphase" => fp.n_cphase, "n_toffoli" => fp.n_toffoli, "n_t_gates" => fp.n_t_gates,
                             "aqft_k" => fp.aqft_k, "aqft_err" => fp.aqft_trunc_err,
                             "apl_ops" => fp.apl_ops_used, "scaleout_realistic" => sc))
end

# ------------------------------------------------------------------------------
# PART 3: Project JSON -> Backend Binary GDSII PIC ASIC Build -> Zero-Mask Reprogramming Proof
# ------------------------------------------------------------------------------
say("\n== PART 3: Project JSON -> Backend Binary GDSII Build (SHOR-15 on PG(2,4)xPG(2,4)) -> Zero-Mask Reprogram to AQFT-8, QFT-8, GROVER-4 ==")
shor_src   = FLOW_PRESETS[1]["flow_code"]
aqft_src   = FLOW_PRESETS[3]["flow_code"]
qft_src    = FLOW_PRESETS[4]["flow_code"]
grover_src = FLOW_PRESETS[5]["flow_code"]

fp_shor = compile_flow_program(shor_src)
sc_shor = error_aware_scaleout(n_logical = fp_shor.n_logical, n_t_gates = fp_shor.n_t_gates,
                               depth_cycles = fp_shor.depth_est, p_phys = 0.0025, code_family = "bicycle_qldpc")
fab_44  = pg_nq_design(mode = "hier_pg2", q1 = 4, q2 = 4, src = 0, dst = 45, regime_id = "realistic_3sig")
bs_shor = compile_qpu_bitstream(fp_shor, sc_shor, fab_44; p_phys = 0.0025)
proj_shor = build_project_json(fp_shor, sc_shor, fab_44, bs_shor)
asic = build_reprogrammable_pic_asic(proj_shor)

say(@sprintf("  Fabricated PIC ASIC : %s (%d bytes, header=0x%s, readback=%s)",
    asic["gds_filename"], asic["gds_bytes"], asic["gds_header_hex"], string(asic["readback_verified"])))
say(@sprintf("  GDSII Mask SHA-256  : %s | polygons=%d | labels=%d | DRC=%d | LVS=%d | QRNG=%s",
    asic["mask_sha256"], asic["polygon_count"], asic["label_count"], asic["drc_violations"], asic["lvs_violations"], string(!asic["qrng_removed"])))
say(@sprintf("  Project JSON saved  : %s (%d bytes)", asic["project_json_filename"], asic["project_json_bytes"]))
say("  7-Stage QPU Bitstream Preface (SHOR-15):")
for st in bs_shor["stages"]
    say(@sprintf("    [%s] %-48s | %8d cyc (%.1f us)", st["code"], st["title"], st["cycles_1ghz"], st["duration_us"]))
end

reprog_results = Dict{String,Any}[]
for (lbl, src_new) in [("AQFT-8", aqft_src), ("QFT-8", qft_src), ("GROVER-4", grover_src)]
    rp = reprogram_pic_asic(asic, src_new; p_phys = 0.0025)
    pl = rp["reprogrammed_planes"]
    say(@sprintf("  Reprogram SHOR -> %-8s | mask_unchanged=%s (0 layers changed!) | OCS MZI LUT=%d/%d updated | Regs=%d | Bitstream=%s -> %s",
        lbl, string(rp["mask_unchanged"]), pl["1_tori_ocs_mzi_changed"], pl["1_tori_ocs_mzi_total"],
        length(pl["2_new_register_map"]), first(rp["old_bitstream_sha256"], 10), first(rp["new_bitstream_sha256"], 10)))
    push!(reprog_results, Dict("target" => lbl, "mask_unchanged" => rp["mask_unchanged"],
                               "mask_layers_changed" => rp["mask_layers_changed"],
                               "ocs_changed" => pl["1_tori_ocs_mzi_changed"],
                               "ocs_total" => pl["1_tori_ocs_mzi_total"],
                               "new_bitstream_sha256" => rp["new_bitstream_sha256"]))
end

# Write complete JSON audit output
write(LOG_JSON, OCSCAD.json_string(Dict(
    "shor_feasibility_bicycle" => shor_bb,
    "shor_feasibility_surface" => shor_surf,
    "flow_algebra_presets" => flow_reports,
    "asic_cad_build" => Dict(
        "template_id" => asic["asic_template_id"],
        "gds_filename" => asic["gds_filename"],
        "gds_bytes" => asic["gds_bytes"],
        "mask_sha256" => asic["mask_sha256"],
        "polygon_count" => asic["polygon_count"],
        "label_count" => asic["label_count"],
        "readback_verified" => asic["readback_verified"],
        "qrng_removed" => asic["qrng_removed"],
        "component_counts" => asic["component_counts"],
    ),
    "reprogram_verification" => reprog_results,
)))
close(logio)
say("\nWrote $LOG_TXT and $LOG_JSON")
