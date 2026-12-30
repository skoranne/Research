# Starts the simulated billiard device key (control chip in Verilog, photonic chip as a model) with the command line tool/bk.c on it. Needs iverilog and cc.
#   julia billiard_pic/bk_sim.jl                 prompt; `help` lists the commands
#   julia billiard_pic/bk_sim.jl session.txt     commands from a file; exit code 0 if every line did what it should
#   julia billiard_pic/bk_sim.jl -build DIR      only build the tool as DIR/bk, for bk -spi /dev/spidev0.0
# Simulated time runs about 10000 times slower than real time: a key of four cavities takes 27 ms there and a few minutes here. `quick` reads one cavity.
const HERE = @__DIR__
need(n) = Sys.which(n) === nothing && (println(stderr, "`$n` is missing"); exit(2))
function build_tool(dir)
    need("cc"); src = joinpath.(HERE, [("tool", "bk.c"), ("tool", "bk_spidev.c"), ("sim", "pipe_spi.c"), ("asic", "billiard_key.c"), ("asic", "billiard_key_map.c")] .|> x -> joinpath(x...)); out = joinpath(mkpath(dir), "bk")
    run(`cc -std=c99 -Wall -Wextra -Werror -O1 -o $out $src`); out
end
"Runs the tool with standard input from `input`; returns its exit code."
function simulate(input; output = stdout)
    need("iverilog"); need("mkfifo"); d = mktempdir(); bk = build_tool(d); rtl = joinpath(HERE, "rtl"); sim = joinpath(HERE, "sim")
    symlink(joinpath(rtl, "rom"), joinpath(d, "rom")); for c in ("A", "B"); symlink(joinpath(sim, "chip_$c.txt"), joinpath(d, "chip_$c.txt")); end
    run(`iverilog -g2005 -I $rtl -o $d/dev $(joinpath(sim, "chip_sim.v")) $(joinpath(sim, "photonics.v")) $(filter(f -> endswith(f, ".v") && basename(f) != "tb.v", readdir(rtl; join = true)))`); run(`mkfifo $d/cmd.pipe $d/rsp.pipe`)
    chip = run(pipeline(Cmd(`vvp dev`; dir = d); stdout = devnull, stdin = devnull); wait = false); code = 100
    try; code = run(pipeline(ignorestatus(`$bk -sim $d/cmd.pipe $d/rsp.pipe`); stdin = input, stdout = output)).exitcode
    finally; timedwait(() -> process_exited(chip), 5.0) == :ok || kill(chip); end
    code
end
if abspath(PROGRAM_FILE) == @__FILE__
    if length(ARGS) == 2 && ARGS[1] == "-build"; println(build_tool(ARGS[2]))
    elseif length(ARGS) > 1 || (length(ARGS) == 1 && !isfile(ARGS[1])); println(stderr, "bk_sim.jl [FILE] | -build DIR"); exit(2)
    else; exit(isempty(ARGS) ? simulate(stdin) : open(simulate, ARGS[1])); end
end
