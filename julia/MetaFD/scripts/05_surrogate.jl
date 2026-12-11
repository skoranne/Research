# MLP surrogate (Flux) of the GPU pillar library: (w, H, lambda) -> (Re t, Im t).
# Train on the Latin-hypercube set, validate on the independent Sobol hold-out set.
#   julia --project=. scripts/05_surrogate.jl
ENV["GKSwstype"] = "100"
using Flux, DelimitedFiles, Statistics, Random, Printf, Plots, JLD2
const LIB = joinpath(@__DIR__, "..", "results", "library", "library_res120.csv")
const OUT = joinpath(@__DIR__, "..", "results", "surrogate"); mkpath(OUT)
log = open(joinpath(OUT, "summary.txt"), "w")
say(a...) = (s = string(a...); println(s); println(log, s); flush(log))
D = readdlm(LIB, ','; skipstart = 1)
split = String.(D[:, 1]); X = Float64.(D[:, 2:4]); Y = Float64.(D[:, 5:6])
lo = [0.04, 0.30, 0.50]; hi = [0.27, 0.90, 0.70]
nrm(x) = Float32.(2 .* (x .- lo') ./ (hi .- lo)' .- 1)
tr = split .== "train"; te = split .== "test"
Xtr = permutedims(nrm(X[tr, :])); Ytr = Float32.(permutedims(Y[tr, :]))
Xte = permutedims(nrm(X[te, :])); Yte = Float32.(permutedims(Y[te, :]))
say("train points ", size(Xtr, 2), " (", count(tr) ÷ 21, " LHS geometries x 21 wavelengths), test points ", size(Xte, 2))
Random.seed!(1)
model = Chain(Dense(3 => 96, tanh), Dense(96 => 96, tanh), Dense(96 => 96, tanh), Dense(96 => 2))
opt = Flux.setup(Adam(2e-3), model)
loader = Flux.DataLoader((Xtr, Ytr); batchsize = 256, shuffle = true)
lossf(m, x, y) = Flux.mse(m(x), y)
t0 = time()
hist = Float64[]
for epoch in 1:3000
    for (x, y) in loader
        g = Flux.gradient(m -> lossf(m, x, y), model)
        Flux.update!(opt, model, g[1])
    end
    epoch == 1500 && Flux.adjust!(opt, 5e-4)
    epoch == 2500 && Flux.adjust!(opt, 1e-4)
    if epoch % 100 == 0
        push!(hist, sqrt(lossf(model, Xte, Yte)))
        epoch % 500 == 0 && say(@sprintf("epoch %4d  train RMSE %.4f  test RMSE %.4f", epoch, sqrt(lossf(model, Xtr, Ytr)), hist[end]))
    end
end
say(@sprintf("training time %.1f s (CPU)", time() - t0))
cplx(Y) = complex.(Y[1, :], Y[2, :])
pt = cplx(model(Xte)); yt = cplx(Yte)
err = abs.(pt .- yt)
dphi = abs.(angle.(pt ./ yt))
say(@sprintf("hold-out (Sobol, %d geometries): |t_pred - t_FDTD| mean %.4f  median %.4f  95%% %.4f  max %.4f",
             count(te) ÷ 21, mean(err), median(err), quantile(err, 0.95), maximum(err)))
say(@sprintf("hold-out phase error (|t|>0.3): mean %.3f rad  95%% %.3f rad;  amplitude error mean %.4f",
             mean(dphi[abs.(yt) .> 0.3]), quantile(dphi[abs.(yt) .> 0.3], 0.95), mean(abs.(abs.(pt) .- abs.(yt)))))
JLD2.@save joinpath(OUT, "surrogate.jld2") model lo hi
p1 = scatter(angle.(yt), angle.(pt); ms = 1.5, msw = 0, xlabel = "phase FDTD", ylabel = "phase surrogate", label = "", title = "hold-out phase")
p2 = scatter(abs.(yt), abs.(pt); ms = 1.5, msw = 0, xlabel = "|t| FDTD", ylabel = "|t| surrogate", label = "", title = "hold-out amplitude")
# library map at lambda = 0.6
ws = range(0.04, 0.27; length = 120); Hs = range(0.3, 0.9; length = 120)
G = [model(nrm([w H 0.6])')[:, 1] for w in ws, H in Hs]
ph = [angle(complex(g...)) for g in G]; am = [abs(complex(g...)) for g in G]
p3 = heatmap(Hs, ws, ph; xlabel = "H (um)", ylabel = "w (um)", title = "surrogate phase, lambda=0.6", c = :twilight)
p4 = heatmap(Hs, ws, am; xlabel = "H (um)", ylabel = "w (um)", title = "surrogate |t|, lambda=0.6")
savefig(plot(p1, p2, p3, p4; layout = (2, 2), size = (1200, 1000)), joinpath(OUT, "surrogate.png"))
close(log)
