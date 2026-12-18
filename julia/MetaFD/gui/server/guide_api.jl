# User guide (static/views/guide.js): chapters are plain Markdown files gui/static/guide/<NN>_<topic>.md, images in
# gui/static/guide/img/ (served by the static handler as /guide/img/<file>). Any chapter file dropped into the directory
# is listed, sorted by its number.
#
#   GET /api/guide/list               -> {chapters: [{id, num, title, file, bytes}]}
#   GET /api/guide/chapter?id=<id>    -> {id, num, title, text}        (id = file name without .md, e.g. 02_metalens)

const GUIDE_DIR = joinpath(GUI_ROOT, "static", "guide")
const GUIDE_ID = r"^(\d{2})_[A-Za-z0-9][A-Za-z0-9_-]{0,63}$"

"Title of a chapter: its first level-1 heading, else the id."
function guide_title(text, id)
    for l in split(text, '\n')
        m = match(r"^#\s+(.+?)\s*#*\s*$", l)
        m === nothing || return String(m[1])
    end
    id
end

function guide_list()
    isdir(GUIDE_DIR) || return Any[]
    out = Any[]
    for f in sort(readdir(GUIDE_DIR))
        endswith(f, ".md") || continue
        id = f[1:end-3]
        m = match(GUIDE_ID, id)
        m === nothing && continue
        p = joinpath(GUIDE_DIR, f)
        isfile(p) || continue
        txt = read(p, String)
        push!(out, Dict("id" => id, "num" => parse(Int, m[1]), "title" => guide_title(txt, id), "file" => "static/guide/" * f,
                        "bytes" => sizeof(txt)))
    end
    sort!(out; by = c -> (c["num"], c["id"]))
end

function guide_chapter(id::AbstractString)
    m = match(GUIDE_ID, id)
    m === nothing && throw(ApiError(400, "chapter id must look like 02_metalens (two digits, underscore, letters / digits / - _)"))
    p = joinpath(GUIDE_DIR, id * ".md")
    isfile(p) || throw(ApiError(404, "no guide chapter $(id)"))
    txt = read(p, String)
    Dict("id" => id, "num" => parse(Int, m[1]), "title" => guide_title(txt, id), "text" => txt)
end

route!("GET", "/api/guide/list", q -> Dict("chapters" => guide_list()))
route!("GET", "/api/guide/chapter", q -> guide_chapter(get(q, "id", "")))
