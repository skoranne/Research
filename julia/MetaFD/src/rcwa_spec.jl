# euv_bench spec reader and reference I/O for the RCWA add-on (include after rcwa.jl).
#   include("rcwa.jl"); include("rcwa_spec.jl"); using .RCWA, .RCWASpec
# A minimal JSON parser is included so that MetaFD needs no new package dependency.
module RCWASpec
using ..RCWA, DelimitedFiles, Printf

export load_spec, spec_cell, spec_stack, spec_incidences, spec_orders, read_fmmax_txt, read_tangent,
       spec_h, spec_omega, rel_maxdiff

# ---------------------------------------------------------------- tiny JSON parser
function parse_json(s::AbstractString)
    i = Ref(firstindex(s))
    v = _val(s, i); v
end
_ws(s, i) = (while i[] <= lastindex(s) && isspace(s[i[]]); i[] = nextind(s, i[]); end)
function _val(s, i)
    _ws(s, i); c = s[i[]]
    if c == '{'
        d = Dict{String,Any}(); i[] += 1; _ws(s, i)
        s[i[]] == '}' && (i[] += 1; return d)
        while true
            _ws(s, i); k = _str(s, i); _ws(s, i); @assert s[i[]] == ':'; i[] += 1
            d[k] = _val(s, i); _ws(s, i)
            s[i[]] == ',' ? (i[] += 1) : (@assert s[i[]] == '}'; i[] += 1; return d)
        end
    elseif c == '['
        a = Any[]; i[] += 1; _ws(s, i)
        s[i[]] == ']' && (i[] += 1; return a)
        while true
            push!(a, _val(s, i)); _ws(s, i)
            s[i[]] == ',' ? (i[] += 1) : (@assert s[i[]] == ']'; i[] += 1; return a)
        end
    elseif c == '"'
        return _str(s, i)
    elseif startswith(SubString(s, i[]), "true"); i[] += 4; return true
    elseif startswith(SubString(s, i[]), "false"); i[] += 5; return false
    elseif startswith(SubString(s, i[]), "null"); i[] += 4; return nothing
    else
        j = i[]
        while j <= lastindex(s) && (isdigit(s[j]) || s[j] in "+-.eE"); j += 1; end
        t = s[i[]:j-1]; i[] = j
        return occursin(r"[.eE]", t) ? parse(Float64, t) : parse(Int, t)
    end
end
function _str(s, i)
    @assert s[i[]] == '"'; i[] += 1; io = IOBuffer()
    while s[i[]] != '"'
        c = s[i[]]
        if c == '\\'
            i[] += 1; e = s[i[]]
            if e == 'u'
                write(io, Char(parse(UInt16, s[i[]+1:i[]+4]; base = 16))); i[] += 4
            else
                write(io, Dict('n' => '\n', 't' => '\t', '"' => '"', '\\' => '\\', '/' => '/')[e])
            end
        else
            write(io, c)
        end
        i[] = nextind(s, i[])
    end
    i[] += 1; String(take!(io))
end

# ---------------------------------------------------------------- spec -> solver objects
load_spec(path) = parse_json(read(path, String))
_eps(spec, m) = (v = spec["materials"][m]; complex(v[1], v[2])^2)
spec_h(spec) = Float64(spec["absorber"]["thickness"])
spec_omega(spec) = 2π / Float64(spec["wavelength"])

function spec_cell(spec, case)
    c = spec["cases"][case]
    rects = [Rect(Float64(r[1]), Float64(r[2]), Float64(r[3]), Float64(r[4]), _eps(spec, r[5])) for r in c["rects"]]
    MaskCell(Float64(c["Lx"]), Float64(c["Ly"]), _eps(spec, c["background"]), rects, c["dim"])
end
spec_grid(spec, case) = Tuple(Int.(spec["cases"][case]["grid"]))

function spec_stack(spec)
    L = spec["stack_below"]["top_to_bottom"]
    UniformStack([_eps(spec, l[1]) for l in L], [Float64(l[2]) for l in L], _eps(spec, spec["stack_below"]["substrate"]))
end

"(names, Vector{Incidence}) for an incidence name or set."
function spec_incidences(spec, name)
    k0 = spec_omega(spec)
    if haskey(spec["incidences"], name)
        s = spec["incidences"][name]["s"]; return [name], [Incidence(k0 * s[1], k0 * s[2])]
    end
    v = spec["incidence_sets"][name]
    if v isa Vector
        return String.(v), [Incidence(k0 * spec["incidences"][n]["s"][1], k0 * spec["incidences"][n]["s"][2]) for n in v]
    end
    pts = v["s"]
    ["$(name)_$(i-1)" for i in eachindex(pts)], [Incidence(k0 * p[1], k0 * p[2]) for p in pts]
end

"Orders for a truncation label (M5 = 1D, R7 = rect, C121 = FMMAX circular)."
function spec_orders(cell::MaskCell, label::AbstractString)
    v = parse(Int, label[2:end])
    label[1] == 'M' ? orders_1d(v) : label[1] == 'R' ? orders_rect(v) : orders_circ_fmmax(cell.Lx, cell.Ly, v)
end

"""
    read_fmmax_txt(path) -> (meta::String, orders::Orders, up::Array{ComplexF64,4} (B, 2, N, 3))
"""
function read_fmmax_txt(path)
    lines = readlines(path)
    meta = lines[1]
    A = readdlm(IOBuffer(join(lines[3:end], "\n")), Float64)
    B = Int(maximum(A[:, 1])); N = count(r -> r[1] == 1 && r[2] == 1, eachrow(A))
    G = Int.(A[1:N, 3:4])
    up = zeros(ComplexF64, B, 2, N, 3)
    k = 0
    for b in 1:B, p in 1:2, o in 1:N
        k += 1; r = A[k, :]
        @assert Int(r[1]) == b && Int(r[2]) == p
        up[b, p, o, :] .= (complex(r[5], r[6]), complex(r[7], r[8]), complex(r[9], r[10]))
    end
    meta, Orders(G), up
end

"FMMAX tangent field (tx, ty) dumped as column-major complex128 grids."
function read_tangent(path, nx, ny)
    v = reinterpret(ComplexF64, read(path))
    reshape(v[1:nx*ny], nx, ny), reshape(v[nx*ny+1:2nx*ny], nx, ny)
end

"max |a − b| / max |b|"
rel_maxdiff(a, b) = maximum(abs, a .- b) / maximum(abs, b)

end # module
