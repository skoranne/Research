# Solver registry of MetaFD Studio (the "Solvers & compare" page and every page that launches a solver job).
# Each solver! entry names its runner in gui/jobs/ (see 01_jobs.jl for the calling convention and result.json schema in
# SCHEMA.md).  Extra metadata used by static/views/solvers.js:
#   "params"  -> [{k, label, type = num | int | bool | select, default, options?, title?}]  per-solver run parameters
#   "applies" -> pattern types the solver accepts ("none" = unpatterned stack); empty = any
#   "probe"   -> availability detail filled by the background probe below (never blocks start-up)
# Solver ids are referenced by other pages: rcwa_jl, rcwa_gpu, fmmax, meep, palace, metafd_fdtd3d, metafd_nl1d,
# metafd_lens2d, tmm, nesl_vcode.

const SOLVER_PARAMS = Dict{String,Vector{Dict{String,Any}}}()
_sp(k, label, default; type = default isa Bool ? "bool" : default isa Integer ? "int" : default isa Number ? "num" : "select",
  options = nothing, title = "") = Dict{String,Any}("k" => k, "label" => label, "default" => default, "type" => type,
                                                    "options" => options, "title" => title)
const LAMBDA_PARAMS = [_sp("lambda_min", "λ min (µm)", nothing; type = "num", title = "default: λ0 − 10 nm (patterned) or λ0 − 100 nm (films)"),
                       _sp("lambda_max", "λ max (µm)", nothing; type = "num"), _sp("points", "points", 41)]
function register_solver!(id; params = Dict{String,Any}[], applies = String[], kw...)
    solver!(id; kw...)
    SOLVERS[id]["params"] = params
    SOLVERS[id]["applies"] = applies
    SOLVERS[id]["probe"] = ""
    nothing
end

const ONE_D = ["grating", "dimer_grating"]
const PERIODIC = ["grating", "dimer_grating", "pillar_array", "nanodisk_array"]

register_solver!("rcwa_jl"; label = "RCWA (Julia, anisotropic) + SHG reciprocity", lang = :julia, script = "run_rcwa.jl",
    nodes = ["local", "spark"], kinds = ["unitcell", "film"], timeout_s = 3600,
    outputs = ["R", "T", "A", "eta_shg_cm2_W", "eta_shg_top_cm2_W", "eta_shg_bottom_cm2_W", "lambda_res_um", "Q"],
    applies = vcat(["none"], PERIODIC),
    description = "Fourier modal method of src/spdc.jl (diagonal anisotropic ε, Li factorisation) for R/T/A spectra; SHG η/I " *
                  "by reciprocity (P(2ω) = ε0 χ/2 E E against reverse fields, all SH channels), validated against the 1D χ2 FDTD " *
                  "to 0.1-0.6 %. Zooms on the η peak for λ_res and Q.",
    params = vcat([_sp("M", "orders M (−M:M)", 15; title = "Fourier truncation per periodic axis; 2D patterns default 3"),
                   _sp("refine", "zoom on η peak", true), _sp("shg", "SHG", true), _sp("nz", "z Gauss points", 20)], LAMBDA_PARAMS))

register_solver!("rcwa_gpu"; label = "RCWA GPU backend (CUDA, reflection)", lang = :julia, script = "run_rcwa_gpu.jl",
    gpu = true, nodes = ["spark"], kinds = ["unitcell"], timeout_s = 900, outputs = ["R", "lambda_res_um"],
    applies = ONE_D,
    description = "src/rcwa_gpu.jl (cuSOLVER eig + ZGEMM, one patterned layer over a uniform stack, vacuum superstrate). " *
                  "Isotropic scalar ε per region, reflection only: exact for normal-incidence y-pol (TE) on x-periodic gratings " *
                  "(only ε_yy enters); other cases are rejected. T is not computed (A unknown when loss_Q is set).",
    params = vcat([_sp("M", "orders M (−M:M)", 15), _sp("eig", "eigensolver", "gpu"; options = ["gpu", "host"])], LAMBDA_PARAMS))

register_solver!("fmmax"; label = "FMMAX (JAX FMM, anisotropic, linear)", lang = :python, script = "run_fmmax.py", python = "fmmax",
    nodes = ["spark"], kinds = ["unitcell", "film"], timeout_s = 1800, outputs = ["R", "T", "A", "lambda_res_um"],
    applies = vcat(["none"], PERIODIC),
    description = "facebookresearch/fmmax in ~/venvs/fmmax on spark: eigensolve_anisotropic_media with the LiNbO3 exx/eyy/ezz " *
                  "grids, stack S-matrix, Poynting flux per order. Linear only: FMMAX has no χ2, so no SHG.",
    params = vcat([_sp("M", "orders M (−M:M)", 15), _sp("grid", "pixels / period (0 = auto)", 0),
                   _sp("formulation", "formulation", "pol"; options = ["fft", "pol", "jones_direct", "normal", "jones"])], LAMBDA_PARAMS))

register_solver!("meep"; label = "MEEP 1.36 (2D FDTD; linear + diagonal-χ2 SHG)", lang = :python, script = "run_meep.py",
    nodes = ["spark"], kinds = ["unitcell", "film"], timeout_s = 1800,
    outputs = ["R", "T", "A", "eta_shg_cm2_W", "eta_shg_top_cm2_W", "eta_shg_bottom_cm2_W"],
    applies = vcat(["none"], ONE_D),
    description = "MEEP 1.36 (conda env pymeep on spark, nompi). 2D cell (x periodic, z with PML), Ey (TE) source, broadband " *
                  "flux spectra normalised by an empty run; anisotropic ε via epsilon_diag (no dispersion: ε at λ0). SHG: CW run with " *
                  "MEEP's isotropic scalar χ2 set to χ_yyy = 2 d33 (the diagonal-χ2 approximation; exact for the y-pol d33 channel " *
                  "of X-cut LN), SH flux at 2ω.",
    params = vcat([_sp("resolution", "pixels / µm", 60), _sp("shg", "SHG run", true), _sp("linear", "linear spectra", true),
                   _sp("periods_cw", "CW periods (SHG)", 0; title = "0 = automatic from the resonance Q")], LAMBDA_PARAMS))

register_solver!("palace"; label = "AWS Palace FEM (driven, PMC/PEC symmetry cell)", lang = :python, script = "run_palace.py",
    nodes = ["spark"], kinds = ["unitcell", "film"], timeout_s = 2400, outputs = ["R", "T", "A"],
    applies = vcat(["none"], ONE_D),
    description = "Frequency-domain FEM (Palace 0.14 PALACE.sif, x86 node 10.0.0.102 reached from spark; gmsh mesh). Normal incidence, " *
                  "y-pol, x-periodic grating: the unit cell between the mirror planes x = Λ/4 and 3Λ/4 with PMC walls (x) and PEC walls (y) " *
                  "carries exactly the normal-incidence solution; wave ports top and bottom give R and T. Linear only (no χ2; no " *
                  "field-export SHG). LN: diagonal anisotropic ε with loss tangent 1/loss_Q.",
    params = vcat([_sp("order", "FE order", 2), _sp("h_um", "mesh size in LN (µm)", 0.04), _sp("np", "MPI ranks", 8), _sp("wait_min", "wait for 60 GB free (min)", 20)], LAMBDA_PARAMS))

register_solver!("metafd_fdtd3d"; label = "MetaFD compact-4 χ2 FDTD (3D code, quasi-2D cell)", lang = :julia, script = "run_fdtd3d.jl",
    gpu = true, nodes = ["spark", "local"], kinds = ["unitcell"], timeout_s = 1500,
    outputs = ["eta_shg_cm2_W", "eta_shg_top_cm2_W", "eta_shg_bottom_cm2_W", "T", "R", "lambda_res_um", "Q"],
    applies = ONE_D,
    description = "src/fdtd3d.jl: compact 4th-order FDTD, Zelmon LN as 3 Lorentz poles per axis, full 3m χ2 tensor, Jacobi-Newton " *
                  "constitutive solve. Quasi-2D cell (Λ/h nodes × z × 2) of the grid-aligned, SUSPENDED twin of the grating (the " *
                  "material mask holds LN + vacuum only: substrate -> air). CW run -> η/I (all SH orders, both sides), FF R/T, and " *
                  "Ey / 2ω-filtered Ey frames in the x-z plane for the Wave page. Optional linear ring-down for λ_res and Q.",
    params = [_sp("nx", "nodes / period", 40), _sp("lambda_um", "λ (µm, blank = λ0)", nothing; type = "num"),
              _sp("ringdown", "ring-down first (λ_res, Q)", false), _sp("tau_mult", "CW settle (τ)", 7.0),
              _sp("frames", "field frames", 12), _sp("Q", "Q estimate (0 = ring-down)", 0.0), _sp("cpu", "force CPU", false)])

register_solver!("metafd_nl1d"; label = "MetaFD 1D χ2 FDTD (film stacks)", lang = :julia, script = "run_nl1d.jl",
    nodes = ["local", "spark"], kinds = ["film"], timeout_s = 1800,
    outputs = ["R", "T", "eta_shg_cm2_W", "eta_shg_top_cm2_W", "eta_shg_bottom_cm2_W"], applies = ["none"],
    description = "src/nlmaxwell1d.jl (compact4, CPML): CW FF from the superstrate through an unpatterned stack, Zelmon LN / Malitson " *
                  "SiO2 as exact Lorentz poles, χ2 = 2 d_eff along the polarisation (d33 for y-pol X-cut). Demodulated FF and SH at " *
                  "probes give R, T and η/I top / bottom (as scripts/81_ln_design.jl shg_valid).",
    params = [_sp("h_um", "grid h (µm)", 0.005), _sp("T_end", "run time (µm/c)", 420.0), _sp("amp", "FF amplitude (V/nm)", 1e-3)])

register_solver!("metafd_lens2d"; label = "MetaFD 2D metalens FDTD (run_lens)", lang = :julia, script = "run_lens2d.jl",
    gpu = true, nodes = ["spark", "local"], kinds = ["metalens"], timeout_s = 1500,
    outputs = ["focal_um", "fwhm_um", "eff_focus", "T"], applies = ["metalens"],
    description = "src/fdtd2d.jl + src/metalens.jl: compact-4 2D FDTD (Ez) of the ridge metalens (pattern.lens.widths_um on pitch " *
                  "Λx, height = patterned-layer thickness, constant n at λ0), aperture-limited CW source from the substrate, DFT fields; " *
                  "focal distance, FWHM, focusing efficiency. GPU on spark, CPU locally (keep D small).",
    params = [_sp("res", "pixels / µm", 60), _sp("z_air", "air above lens (µm, 0 = auto)", 0.0), _sp("cpu", "force CPU", false)])

register_solver!("tmm"; label = "Transfer matrix + analytic χ2 film SHG", lang = :julia, script = "run_tmm.jl",
    nodes = ["local", "spark"], kinds = ["film"], timeout_s = 600,
    outputs = ["R", "T", "A", "eta_shg_cm2_W", "eta_shg_top_cm2_W", "eta_shg_bottom_cm2_W"], applies = ["none"],
    description = "Closed-form thin-film optics at normal incidence (diagonal anisotropic layers: the field sees ε along its " *
                  "polarisation): Airy transfer matrices for R/T/A, and SHG of every χ2 layer by the exact Green-function / " *
                  "reciprocity integral of products of exponentials (in-plane P components, both output pols). Milliseconds.",
    params = LAMBDA_PARAMS)

register_solver!("nesl_vcode"; label = "NESL/VCODE 1D χ2 kernel (vx-cpp CPU + GPU)", lang = :julia, script = "run_nesl.jl",
    nodes = ["spark"], kinds = ["film"], timeout_s = 2400, outputs = ["eta_shg_cm2_W", "eta_shg_top_cm2_W", "eta_shg_bottom_cm2_W"],
    applies = ["none"],
    description = "The 1D nonlinear Maxwell leapfrog of nesl/src/cfd.nesl (nl_run: compact4 cyclic solves + CN Lorentz ADE + " *
                  "Newton χ2) compiled by CMU NESL to VCODE and run on vx-cpp (CPU, and GPU under the lock). Film case as a " *
                  "periodic-box pulse problem (one Lorentz pole per material fitted to ε at ω and 2ω); checked node by node against " *
                  "MetaFD NLMaxwell1D on the same inputs; η/I from the transmitted / reflected SH pulse energy.",
    params = [_sp("h_um", "grid h (µm)", 0.02), _sp("cycles", "pulse FWHM (cycles)", 12), _sp("gpu", "also GPU runtime", true),
              _sp("amp", "peak amplitude (V/nm)", 1e-3)])

# ---------------------------------------------------------------- availability probe (background; never blocks start-up)
const PROBE_LOCK = ReentrantLock()
const PROBE_STATE = Ref("not run")
function sh_out(cmd; timeout = 25)
    out = IOBuffer()
    p = run(pipeline(ignorestatus(cmd); stdout = out, stderr = out); wait = false)
    tm = Timer(_ -> process_running(p) && kill(p), timeout)     # no `timeout` binary on macOS: kill from Julia
    wait(p); close(tm)
    p.exitcode, String(take!(out))
end
function probe_solvers()
    trylock(PROBE_LOCK) || return
    try
        PROBE_STATE[] = "running"
        node = try node_cfg("spark") catch; nothing end
        if node === nothing
            for id in ("rcwa_gpu", "fmmax", "meep", "palace", "nesl_vcode")
                SOLVERS[id]["probe"] = "no compute node named spark"
            end
            PROBE_STATE[] = "done (no spark node)"
            return
        end
        host = node["host"]
        script = raw"""
            echo "fmmax=$(test -x ~/venvs/fmmax/bin/python && echo ok || echo missing)"
            echo "meep=$(test -x ~/miniconda3/envs/pymeep/bin/python && echo ok || echo missing)"
            echo "vxcpp=$(test -x ~/nesl-mtp/build/aarch64/vx-cpp && echo ok || echo missing)"
            echo "sbcl=$(test -x /usr/bin/sbcl && test -f ~/nesl-mtp/cmu-nesl/nesl.image && echo ok || echo missing)"
            echo "julia=$(test -x ~/.juliaup/bin/julia && echo ok || echo missing)"
            echo "palace=$(timeout 12 ssh -o BatchMode=yes -o ConnectTimeout=5 10.0.0.102 'test -f /scratch1/skoranne/OSS_EDA_TOOLS/PALACE_SIF/PALACE.sif && echo ok || echo missing' 2>/dev/null || echo unreachable)"
            echo "gpu=$(nvidia-smi --query-gpu=name --format=csv,noheader 2>/dev/null | head -1)"
            """
        code, out = sh_out(`ssh -o BatchMode=yes -o ConnectTimeout=6 $(host) $(script)`; timeout = 40)
        if code != 0
            for id in ("rcwa_gpu", "fmmax", "meep", "palace", "nesl_vcode", "metafd_fdtd3d", "metafd_lens2d")
                SOLVERS[id]["probe"] = "spark not reachable (ssh exit $(code)); local runs still work where offered"
            end
            PROBE_STATE[] = "done (spark unreachable)"
            return
        end
        kv = Dict{String,String}()
        for l in split(out, '\n')
            m = match(r"^(\w+)=(.*)$", strip(l)); m === nothing || (kv[m[1]] = strip(m[2]))
        end
        st(k) = get(kv, k, "?")
        SOLVERS["fmmax"]["probe"] = "spark ~/venvs/fmmax: $(st("fmmax"))"
        SOLVERS["fmmax"]["available"] = st("fmmax") == "ok"
        SOLVERS["meep"]["probe"] = "spark ~/miniconda3/envs/pymeep (pymeep 1.36 nompi): $(st("meep"))"
        SOLVERS["meep"]["available"] = st("meep") == "ok"
        SOLVERS["nesl_vcode"]["probe"] = "vx-cpp: $(st("vxcpp")), CMU NESL (sbcl + nesl.image): $(st("sbcl"))"
        SOLVERS["nesl_vcode"]["available"] = st("vxcpp") == "ok" && st("sbcl") == "ok"
        SOLVERS["palace"]["probe"] = "PALACE.sif on 10.0.0.102 (via spark): $(st("palace"))"
        SOLVERS["palace"]["available"] = st("palace") == "ok"
        g = st("gpu"); gtxt = isempty(g) || g == "?" ? "no GPU visible" : "GPU $(g)"
        for id in ("rcwa_gpu", "metafd_fdtd3d", "metafd_lens2d")
            SOLVERS[id]["probe"] = "spark: $(gtxt), julia $(st("julia"))"
        end
        for id in ("rcwa_jl", "metafd_nl1d", "tmm")
            SOLVERS[id]["probe"] = "local + spark (julia $(st("julia")))"
        end
        PROBE_STATE[] = "done " * Dates.format(now(), "HH:MM:SS")
    catch e
        PROBE_STATE[] = "probe failed: " * sprint(showerror, e)
    finally
        unlock(PROBE_LOCK)
    end
end
warmup!(() -> (Threads.@spawn probe_solvers(); nothing))
route!("GET", "/api/solvers/probe", q -> (Threads.@spawn probe_solvers(); Dict("state" => PROBE_STATE[])))
route!("GET", "/api/solvers/probe_state", q -> Dict("state" => PROBE_STATE[],
    "solvers" => Dict(id => Dict("available" => s["available"], "probe" => get(s, "probe", "")) for (id, s) in SOLVERS)))
