# Browser tests (full tier): a real server process, every page rendered by headless Chrome. A page passes if it
# loads its module, throws no uncaught JS error, shows no error box, and its view element has real content.
# Screenshots go to $(MS_RUNS_ROOT)/browser/<view>.png for a human look.

const CHROME = get(ENV, "MS_CHROME", Sys.isapple() ? "/Applications/Google Chrome.app/Contents/MacOS/Google Chrome" :
                   something(Sys.which("google-chrome"), Sys.which("chromium"), "chromium"))

function render_page(base, view; budget_ms = 15_000)
    dir = joinpath(RUNS_ROOT, "browser"); mkpath(dir)
    png = joinpath(dir, view * ".png")
    url = base * "/#/" * view
    prof = mktempdir()
    args = ["--headless=new", "--use-angle=swiftshader", "--enable-unsafe-swiftshader", "--no-first-run", "--no-default-browser-check", "--user-data-dir=$(prof)",
            "--window-size=1500,950", "--virtual-time-budget=$(budget_ms)", "--enable-logging=stderr", "--v=0"]
    errf = tempname()
    dom = ""
    for attempt in 1:2          # the first visit may hit a cold server (JIT of the page's routes); retry once
        dom = try
            read(pipeline(ignorestatus(`$(CHROME) $(args) --dump-dom $(url)`); stderr = errf), String)
        catch e
            @warn "chrome --dump-dom failed for $(view)" exception = e
            ""
        end
        occursin("data-view=", dom) && break
        @info "no DOM for $(view) on attempt $(attempt); retrying"
    end
    log = isfile(errf) ? read(errf, String) : ""
    rm(errf; force = true)
    try
        run(pipeline(`$(CHROME) $(args) --screenshot=$(png) $(url)`; stdout = devnull, stderr = devnull))
    catch
    end
    rm(prof; recursive = true, force = true)
    dom, log, png
end

if tier_on(:full) && isfile(CHROME)
    proc, base, tok, slog = start_server()
    try
        app = read(joinpath(GUI_ROOT, "static", "app.js"), String)
        views = [m[1] for m in eachmatch(r"\{ id: '(\w+)'", app)]
        @testset "page $(v)" for v in views
            dom, log, png = render_page(base, v)
            @test occursin("data-view=\"$(v)\"", dom)                       # the view element was created
            jserr = [l for l in split(log, '\n') if occursin(r"Uncaught|TypeError|ReferenceError|SyntaxError", l)]
            isempty(jserr) || @info "JS errors on $(v)" jserr
            @test isempty(jserr)
            m = match(Regex("data-view=\"$(v)\"[^>]*>(.*?)(<div class=\"view|</div>\\s*</main>)", "s"), dom)
            body = m === nothing ? "" : m[1]
            @test !occursin("class=\"err\"", body)                          # no error box rendered in the view
            @test length(replace(body, r"<[^>]+>" => "")) > 40               # some visible text
            @test isfile(png)
        end
    finally
        stop_server(proc)
    end
elseif tier_on(:full)
    @warn "Chrome not found at $(CHROME): browser tests skipped (set MS_CHROME)"
end
