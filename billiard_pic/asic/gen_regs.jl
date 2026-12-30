# Writes ../rtl/bk_regs.v, billiard_key_regs.h, billiard_key_map.c and ../../LaTeX/{billiard_key_regs,billiards_tab_regs}.tex from regs.toml:   julia gen_regs.jl [output folder]
using TOML
const HERE = @__DIR__
regs() = TOML.parsefile(joinpath(HERE, "regs.toml"))["reg"]
wid(f) = f["bits"][1] - f["bits"][2] + 1
sig(r, f) = lowercase(r["name"] * "_" * f["name"])
mask(f) = ((UInt64(1) << wid(f)) - 1) << f["bits"][2]
"Every field inside 32 bits, none on top of another, resets that fit, addresses once."
function check(R)
    allunique(r["addr"] for r in R) && allunique(r["name"] for r in R) || error("address or name twice")
    for r in R; u = UInt64(0); for f in r["fields"]; m = mask(f); (f["bits"][1] <= 31 && u & m == 0 && 0 <= f["reset"] < UInt64(1) << wid(f)) || error("field $(r["name"]).$(f["name"])"); u |= m
        f["access"] in ("rw", "rwl", "ro", "wo", "w1c", "w1s", "fifo") || error("access of $(r["name"])"); end; 0 <= r["addr"] < 128 || error("address of $(r["name"])"); end; R
end
rng(f) = wid(f) == 1 ? "" : "[$(wid(f)-1):0] "
bus(f, b = "wdata") = wid(f) == 1 ? "$b[$(f["bits"][2])]" : "$b[$(f["bits"][1]):$(f["bits"][2])]"
function verilog(R)
    P = String[]; D = String[]; S = String[]; M = String[]
    for r in R
        a = "7'h$(string(r["addr"]; base = 16, pad = 2))"; parts = String[]; top = 31
        for f in sort(r["fields"]; by = f -> -f["bits"][1])
            n = sig(r, f); w = wid(f); hi, lo = f["bits"]; hi < top && push!(parts, "$(top-hi)'d0"); top = lo - 1; ac = f["access"]; rs = "$w'd$(f["reset"])"
            if ac in ("rw", "rwl", "w1s"); push!(P, "output reg $(rng(f))$n"); push!(S, "$n <= $rs;"); push!(parts, n); g = ac == "rwl" ? " && !lockdown_cfg" : ""; push!(D, "if (we && addr == $a$g) $n <= $(ac == "w1s" ? "$n | " : "")$(bus(f));")
            elseif ac == "w1c"; push!(P, "output reg $(rng(f))$n", "input $(rng(f))$(n)_set"); push!(S, "$n <= $rs;"); push!(parts, n); push!(D, "$n <= ($n & ~((we && addr == $a) ? $(bus(f)) : $w'd0)) | $(n)_set;")
            elseif ac == "wo"; push!(P, "output reg $(rng(f))$n", "output reg $(n)_stb"); push!(S, "$n <= $rs;", "$(n)_stb <= 1'b0;"); push!(parts, "$w'd0"); push!(D, "$(n)_stb <= we && addr == $a; if (we && addr == $a) $n <= $(bus(f));")
            elseif ac == "ro"; r["name"] == "ID" || push!(P, "input $(rng(f))$n"); push!(parts, r["name"] == "ID" ? rs : n)
            else; push!(P, "input $(rng(f))$n", "output $(n)_we", "output $(n)_re", "output $(rng(f))$(n)_w"); push!(parts, n); push!(M, "assign $(n)_we = we && addr == $a, $(n)_re = re && addr == $a, $(n)_w = wdata;"); end
        end
        top >= 0 && push!(parts, "$(top+1)'d0"); push!(M, "wire [31:0] r_$(lowercase(r["name"])) = {$(join(parts, ", "))};")
    end
    """// Written by billiard_pic/asic/gen_regs.jl from regs.toml; do not edit.
module bk_regs (
    input clk, input rst_n, input we, input re, input [6:0] addr, input [31:0] wdata, output reg [31:0] rdata,
    $(join(P, ",\n    ")));
    $(join(M, "\n    "))
    always @* case (addr)
        $(join(["7'h$(string(r["addr"]; base = 16, pad = 2)): rdata = r_$(lowercase(r["name"]));" for r in R], "\n        "))
        default: rdata = 32'd0;
    endcase
    always @(posedge clk or negedge rst_n) if (!rst_n) begin
        $(join(S, "\n        "))
    end else begin
        $(join(D, "\n        "))
    end
endmodule
"""
end
function header(R)
    o = ["/* Written by billiard_pic/asic/gen_regs.jl from regs.toml; do not edit. Proposed register map, no chip exists. */", "#ifndef BILLIARD_KEY_REGS_H", "#define BILLIARD_KEY_REGS_H", ""]
    for r in R; push!(o, "/* $(r["desc"]) */", "#define BK_$(r["name"]) 0x$(string(r["addr"]; base = 16, pad = 2))u")
        for f in r["fields"]; n = "BK_$(r["name"])_$(f["name"])"; push!(o, "#define $(n)_POS $(f["bits"][2])u", "#define $(n)_MSK 0x$(string(mask(f); base = 16, pad = 8))u", "#define $(n)_RST 0x$(string(f["reset"]; base = 16))u"); end; push!(o, ""); end
    join([o; "#endif"], "\n") * "\n"
end
cstr(s) = "\"" * escape_string(s) * "\""
"Table of names for tools, `bk_map` of billiard_key.h."
function cmap(R)
    o = ["/* Written by billiard_pic/asic/gen_regs.jl from regs.toml; do not edit. */", "#include \"billiard_key.h\"", "const bk_field bk_map[] = {"]
    for r in R, f in r["fields"]; hi, lo = f["bits"]; push!(o, "    {$(cstr(r["name"])), $(cstr(f["name"])), $(cstr(f["access"])), $(cstr(f["desc"])), 0x$(string(r["addr"]; base = 16, pad = 2)), $hi, $lo, 0x$(string(f["reset"]; base = 16))u},"); end
    join([o; "};"; "const size_t bk_map_len = sizeof bk_map / sizeof bk_map[0];"], "\n") * "\n"
end
esc(s) = replace(s, "_" => "\\_", "%" => "\\%", "^-SHIFT" => "\\textsuperscript{\$-\$SHIFT}", "^-16" => "\\textsuperscript{\$-\$16}", "+-" => "\$\\pm\$", " -40 C" => " \$-40\\,^\\circ\$C", "130 C" => "130\\,\$^\\circ\$C", "|error|" => "\$|\$error\$|\$", "<" => "\$<\$")
function latex(R)
    o = String["% written by billiard_pic/asic/gen_regs.jl from regs.toml; do not edit"]; hx(v) = v < 10 ? "$v" : "0x" * uppercase(string(v; base = 16))
    for r in R; push!(o, "\\midrule\\texttt{0x$(uppercase(string(r["addr"]; base = 16, pad = 2)))} & \\multicolumn{4}{l}{\\textbf{\\texttt{$(esc(r["name"]))}}\\enspace $(esc(split(r["desc"], ";")[1]))}\\\\*")
        for f in r["fields"]; hi, lo = f["bits"]; push!(o, " & $(hi == lo ? "$hi" : "$hi:$lo") & \\texttt{$(esc(f["name"]))} & $(f["access"]), $(hx(f["reset"])) & $(esc(f["desc"]))\\\\"); end; end
    join(o, "\n") * "\n"
end
"Short table for LaTeX/billiards_pic.tex: one line per register."
function short(R)
    how(r) = (A = unique(f["access"] for f in r["fields"]); a = A == ["fifo"] ? "rw" : join(replace.(A, "rwl" => "rwL", "w1c" => "r, 1c", "w1s" => "r, 1s", "ro" => "r", "wo" => "w"), "/")); join("\\texttt{0x$(uppercase(string(r["addr"]; base = 16, pad = 2)))} & \\texttt{$(esc(r["name"]))} & $(how(r)) & $(esc(r["short"]))\\\\\n" for r in R)
end
function generate(rtl = joinpath(HERE, "..", "rtl"), inc = HERE, tex = joinpath(HERE, "..", "..", "LaTeX")); R = check(regs()); write(joinpath(rtl, "bk_regs.v"), verilog(R)); write(joinpath(inc, "billiard_key_regs.h"), header(R)); write(joinpath(inc, "billiard_key_map.c"), cmap(R)); write(joinpath(tex, "billiard_key_regs.tex"), latex(R)); write(joinpath(tex, "billiards_tab_regs.tex"), short(R)); R; end
abspath(PROGRAM_FILE) == @__FILE__() && (isempty(ARGS) ? generate() : generate(ARGS[1], ARGS[1], ARGS[1]); println("registers written"))
