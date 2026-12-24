# Run a Verilog test bench: Verilator (in the iic-osic-tools container on the host EPIC_SIM_HOST, over ssh) or Icarus Verilog here.
const SIM_HOST = get(ENV, "EPIC_SIM_HOST", "spark-bc08.local"); const SIM_DIR = "/scratch1/skoranne/epic_ocs_sim/verilator"
"Simulate `files` (absolute paths) with top `tb`; `data` are files the bench reads. Returns the text the bench printed."
function simrun(dir, files, data; sim = get(ENV, "EPIC_SIM", "verilator"))
    if sim == "iverilog"
        run(Cmd(`iverilog -g2012 -s tb -o tb.vvp $files`; dir = dir)); return read(Cmd(`vvp tb.vvp`; dir = dir), String)
    end
    r = "$SIM_DIR/$(basename(dir))_$(getpid())"; sh(c) = `ssh -4 -o BatchMode=yes $SIM_HOST $c`
    run(sh("mkdir -p $r")); run(`scp -4 -q $files $(joinpath.(dir, data)) $SIM_HOST:$r/`)
    c = "verilator --binary --timing -O3 --x-initial 0 -Wno-fatal -Wno-lint -Wno-style -j 6 --top-module tb $(join(basename.(files), " ")) > build.log 2>&1 || { tail -30 build.log; exit 1; }; ./obj_dir/Vtb"
    out = read(ignorestatus(sh("docker run --rm --cpus=6 -v $r:/work -w /work --user \$(id -u):\$(id -g) -e HOME=/work --entrypoint /bin/bash hpretl/iic-osic-tools:latest -c 'export PATH=/foss/tools/verilator/bin:\$PATH; $c'")), String)
    run(sh("rm -r $r")); write(joinpath(dir, "sim.log"), out); out
end
