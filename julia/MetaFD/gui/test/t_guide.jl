# User guide (server/guide_api.jl, static/views/guide.js, static/guide/*.md): every chapter is listed and served, every
# image link resolves to a file in static/guide/img, every #/<view> link names a registered studio page, every chapter
# link names an existing chapter, every ```studio-structure``` block is a structure document that the design route
# accepts, tables are rectangular, fences are closed, and the index chapter links every other chapter.
# Full tier: headless Chrome renders every chapter with the page's own Markdown renderer (#/guide?selftest=1) and
# reports no problems.

const GD_DIR = joinpath(GUI_ROOT, "static", "guide")
const GD_VIEWS = let app = read(joinpath(GUI_ROOT, "static", "app.js"), String)
    Set(m[1] for m in eachmatch(r"\{ id: '(\w+)'", app))
end

"Minimal Markdown scan (mirrors the block rules of guide.js): fenced blocks, links, images, tables outside fences."
function gd_scan(text)
    lines = split(replace(text, "\r\n" => "\n"), '\n')
    fences = Any[]; links = String[]; images = String[]; tables = Vector{Vector{Int}}(); problems = String[]
    i = 1
    intable = false
    while i <= length(lines)
        l = lines[i]
        m = match(r"^\s*```(.*)$", l)
        if m !== nothing
            info = strip(m[1]); body = String[]; i += 1; closed = false
            while i <= length(lines)
                if occursin(r"^\s*```\s*$", lines[i]); closed = true; i += 1; break; end
                push!(body, lines[i]); i += 1
            end
            closed || push!(problems, "unclosed fence $(info)")
            push!(fences, (info = String(info), text = join(body, "\n")))
            intable = false
            continue
        end
        # inline code spans do not hold links
        t = replace(l, r"`[^`]*`" => "")
        for mm in eachmatch(r"!\[[^\]]*\]\(\s*([^)\s]+)", t); push!(images, mm[1]); end
        for mm in eachmatch(r"(?<!!)\[(?:[^\[\]]|\[[^\]]*\])*\]\(\s*([^)\s]+)\s*\)", t); push!(links, mm[1]); end
        if occursin(r"^\s*\|", l)
            cells = length(split(strip(strip(replace(t, "\\|" => "")), '|'), '|'))
            intable ? push!(tables[end], cells) : push!(tables, [cells])
            intable = true
        else
            intable = false
        end
        i += 1
    end
    (; fences, links, images, tables, problems)
end

@testset "chapter list: every NN_topic.md, sorted by number, titles from the first heading" begin
    L = GET("/api/guide/list")["chapters"]
    files = sort([f for f in readdir(GD_DIR) if occursin(r"^\d{2}_[A-Za-z0-9][A-Za-z0-9_-]*\.md$", f)])
    @test [c["id"] * ".md" for c in L] == files
    @test issorted([c["num"] for c in L])
    @test any(c -> c["id"] == "00_index", L)
    for c in L
        txt = read(joinpath(GD_DIR, c["id"] * ".md"), String)
        h1 = match(r"(?m)^#\s+(.+?)\s*$", txt)
        @test h1 !== nothing && c["title"] == h1[1]
        r = GET("/api/guide/chapter"; id = c["id"])
        @test r["text"] == txt && r["title"] == c["title"] && r["num"] == c["num"]
    end
end

@testset "chapter route: bad ids are 4xx, no traversal" begin
    @test status_of(() -> GET("/api/guide/chapter")) == 400
    @test status_of(() -> GET("/api/guide/chapter"; id = "00_../../serve")) == 400
    @test status_of(() -> GET("/api/guide/chapter"; id = "../server/core")) == 400
    @test status_of(() -> GET("/api/guide/chapter"; id = "00_index.md")) == 400
    @test status_of(() -> GET("/api/guide/chapter"; id = "99_no_such_chapter")) == 404
    @test guide_title("text\n# Title here ##\n## sub", "x") == "Title here"
    @test guide_title("no heading", "07_x") == "07_x"
end

const GD_CHAPTERS = [f[1:end-3] for f in sort(readdir(GD_DIR)) if occursin(r"^\d{2}_[A-Za-z0-9][A-Za-z0-9_-]*\.md$", f)]

@testset "chapter $(id): links, images, tables, structure blocks" for id in GD_CHAPTERS
    txt = read(joinpath(GD_DIR, id * ".md"), String)
    sc = gd_scan(txt)
    @test isempty(sc.problems)
    @test occursin(r"(?m)^#\s+\S", txt)                                 # has a title
    for src in sc.images
        ok = occursin(r"^(\./)?img/[A-Za-z0-9][A-Za-z0-9_.-]*\.(png|jpe?g|svg|gif|webp)$", src)
        ok || @info "$(id): image link outside static/guide/img" src
        @test ok
        ok && @test isfile(joinpath(GD_DIR, replace(src, r"^\./" => "")))
    end
    for href in sc.links
        if (m = match(r"^#/(\w+)(\?[\w%.,=&+-]*)?$", href)) !== nothing
            m[1] in GD_VIEWS || @info "$(id): link to unknown page" href
            @test m[1] in GD_VIEWS
        elseif (m = match(r"^(\./)?(\d{2}_[A-Za-z0-9][A-Za-z0-9_-]*)\.md(#[\w-]*)?$", href)) !== nothing
            isfile(joinpath(GD_DIR, m[2] * ".md")) || @info "$(id): link to missing chapter" href
            @test isfile(joinpath(GD_DIR, m[2] * ".md"))
        else
            ok = occursin(r"^https?://[^\s<>\"]+$", href)
            ok || @info "$(id): unsupported link" href
            @test ok
        end
    end
    for t in sc.tables
        @test length(t) >= 2 && all(==(t[1]), t)                          # header, separator and rows: same width
    end
    for f in sc.fences
        startswith(f.info, "studio-structure") || continue
        s = JSON.parse(f.text)
        @test s["schema"] == "metafd-structure/1"
        @test status_of(() -> POST("/api/design/rcwa", Dict("structure" => s))) == 200
        args = split(f.info)[2:end]
        @test all(a -> a in GD_VIEWS, args)
    end
end

@testset "index links every chapter" begin
    idx = read(joinpath(GD_DIR, "00_index.md"), String)
    linked = Set(m[2] for m in eachmatch(r"\]\((\./)?(\d{2}_[A-Za-z0-9][A-Za-z0-9_-]*)\.md", idx))
    for id in GD_CHAPTERS
        id == "00_index" && continue
        id in linked || @info "00_index.md does not link $(id).md"
        @test id in linked
    end
    for v in ("structure", "materials", "metalens", "wave", "solvers", "jobs", "compute", "doe", "vacuum", "invariants", "spdc", "qc", "guide")
        @test occursin("(#/$(v))", idx)                                   # the page map names every page
    end
    @test occursin("./start_gui.sh", idx)
    for s in ("rcwa_jl", "rcwa_gpu", "fmmax", "meep", "palace", "metafd_fdtd3d", "metafd_nl1d", "metafd_lens2d", "tmm", "nesl_vcode")
        @test occursin("`$(s)`", idx)                                     # solver list complete
        @test haskey(SOLVERS, s)
    end
end

const GD_CHROME = get(ENV, "MS_CHROME", Sys.isapple() ? "/Applications/Google Chrome.app/Contents/MacOS/Google Chrome" :
                    something(Sys.which("google-chrome"), Sys.which("chromium"), "chromium"))
if tier_on(:full) && isfile(GD_CHROME)
    @testset "browser: the page's Markdown renderer renders every chapter without problems" begin
        chrome = GD_CHROME
        proc, base, tok, slog = start_server()
        try
            prof = mktempdir()
            args = ["--headless=new", "--use-angle=swiftshader", "--enable-unsafe-swiftshader", "--no-first-run", "--no-default-browser-check",
                    "--user-data-dir=$(prof)", "--window-size=1500,950", "--virtual-time-budget=20000"]
            dom = ""
            for _ in 1:2
                dom = read(pipeline(ignorestatus(`$(chrome) $(args) --dump-dom $(base * "/#/guide?selftest=1")`); stderr = devnull), String)
                occursin("guide-selftest", dom) && break
            end
            m = match(r"<pre id=\"guide-selftest\"[^>]*>(.*?)</pre>"s, dom)
            @test m !== nothing
            if m !== nothing
                rep = JSON.parse(replace(m[1], "&quot;" => "\"", "&lt;" => "<", "&gt;" => ">", "&amp;" => "&"))
                @test length(rep["chapters"]) == length(GD_CHAPTERS)
                for c in rep["chapters"]
                    c["ok"] || @info "guide chapter $(c["id"]) problems" c["warnings"]
                    @test c["ok"]
                    @test get(c, "headings", 0) >= 1 && get(c, "text_chars", 0) > 500
                end
            end
            rm(prof; recursive = true, force = true)
        finally
            stop_server(proc)
        end
    end
end
