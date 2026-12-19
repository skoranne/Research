#!/usr/bin/env python3
import json, os, subprocess, sys, urllib.parse
from http.server import BaseHTTPRequestHandler, HTTPServer
from pathlib import Path

ROOT = Path(__file__).resolve().parent
META = Path(os.environ.get("JULIA_PROJECT", str(ROOT.parents[1] / "julia" / "MetaFD"))).resolve()
OUT = ROOT / "gui_out"
OUT.mkdir(exist_ok=True)
HTML = (ROOT / "metalens_gui.html").read_text()

def run_julia(code, timeout=300):
    cmd = ["julia", "--project=" + str(META), "-e", code]
    p = subprocess.run(cmd, cwd=str(ROOT), capture_output=True, text=True, timeout=timeout)
    return p.returncode, p.stdout, p.stderr

def metalens_sim(b):
    lp=float(b.get("lp",0.8)); fval=float(b.get("f",115)); D=float(b.get("D",38)); N=int(b.get("N",128)); sym=int(b.get("sym",3))
    focus=OUT/"focus.png"; prof=OUT/"profile.png"
    code = r"""
ENV["GKSwstype"]="100"
include("__METASRC__")
using .NonlinearMetalens, Plots, Printf
function main()
lp=__LP__; lam_shg=lp/2; f=__F__; D=__D__; N=__N__; sym=__SYM__
xs = collect(range(-D/2, D/2, length=N))
phase = [ -NonlinearMetalens.lens_phase_shg_profile(abs(x), f, lp) for x in xs]
amp = [abs(x) <= D/2 ? 1.0 : 0.0 for x in xs]
bestz=f; bestI=0.0; bestfwhm=NaN
for z in 60.0:2.0:170.0
    xo,I = NonlinearMetalens.fresnel_focus_2d(xs,phase,amp,z,lam_shg)
    m = focus_metrics(xo,I)
    if maximum(I) > bestI; bestI=maximum(I); bestz=z; bestfwhm=m.fwhm; end
end
xo,I = NonlinearMetalens.fresnel_focus_2d(xs,phase,amp,bestz,lam_shg)
p1=plot(xo, I./maximum(I), xlabel="x (um)", ylabel="Normalized I(2ω)", title=@sprintf("SHG focus z=%.1fum fwhm=%.2fum",bestz,bestfwhm), legend=false)
savefig(p1, "__FOCUS__")
zs=collect(60.0:2.0:170.0); peaks=[maximum(NonlinearMetalens.fresnel_focus_2d(xs,phase,amp,z,lam_shg)[2]) for z in zs]
p2=plot(zs, peaks./maximum(peaks), xlabel="z (um)", ylabel="Peak I (norm)", title="Axial focus (C$(sym), pump=$(lp)um)", legend=false)
savefig(p2, "__PROF__")
println("bestz=$(bestz)")
println("fwhm=$(bestfwhm)")
println("allowed=$(NonlinearMetalens.c3_selection(2,sym))")
end
main()
"""
    repl = {
        "__METASRC__": str(META/"src"/"nonlinear_metalens.jl"),
        "__LP__": str(lp), "__F__": str(fval), "__D__": str(D), "__N__": str(N), "__SYM__": str(sym),
        "__FOCUS__": str(focus), "__PROF__": str(prof),
    }
    for k,v in repl.items(): code = code.replace(k,v)
    rc,out,err = run_julia(code, timeout=300)
    res={"rc":rc,"stdout":out[-2000:],"stderr":err[-2000:],"focus_png":focus.name,"profile_png":prof.name}
    for line in out.splitlines():
        if line.startswith("bestz="): res["bestz_um"]=float(line.split("=")[1])
        if line.startswith("fwhm="): 
            try: res["fwhm_um"]=float(line.split("=")[1])
            except: res["fwhm_um"]=None
        if line.startswith("allowed="): res["selection_allowed"]=line.split("=")[1].strip()=="true"
    return res

def pillar_sim(b):
    pitch=float(b.get("pitch",1.0)); rf=float(b.get("rf",0.35)); freq=float(b.get("freq",1.1))
    ler=float(b.get("ler",0.0)); steps=int(b.get("steps",4000)); seed=int(b.get("seed",1))
    field=OUT/"pillar_field.png"; probe=OUT/"pillar_probe.png"
    code = r'''
ENV["GKSwstype"]="100"
using LinearAlgebra, Printf, Statistics, Random, Plots
const MFD = "MFDPATH"
include(joinpath(MFD,"compact.jl")); include(joinpath(MFD,"materials.jl"))
function cpml_profile(n, npml, h, dt; half::Bool, m = 3, R = 1e-8, amax = 0.05, nref = 1.0)
    d = npml * h; σmax = -(m + 1) * log(R) / (2d) * nref
    bb = ones(n); aa = zeros(n); npml == 0 && return bb, aa
    for i in 1:n
        x = (i - 1 + (half ? 0.5 : 0.0)) * h
        L = (npml - 0.5) * h; Rr = (n - 1 - npml + 0.5) * h
        u = x < L ? (L - x) / d : x > Rr ? (x - Rr) / d : 0.0; u = clamp(u, 0, 1)
        σ = σmax * u^m; α = amax * (1 - u)
        if σ > 0; bb[i] = exp(-(σ + α) * dt); aa[i] = σ / (σ + α) * (bb[i] - 1); end
    end
    bb, aa
end
include(joinpath(MFD,"nlmaxwell1d.jl"))
function main()
pitch=PITCH; radius_frac=RF; freq=FREQ; ler_sigma=LER; tsteps=STEPS; seed=SEED
vac = Material(name="vac"); LN = lithium_niobate(:e)
pil = Material(name="pil", eps_inf=LN.eps_inf, poles=LN.poles, chi2=0.0, chi3=0.25)
Nn=1800; h=0.02; z=(0:Nn-1).*h; z1,z2=8.0,32.0
Random.seed!(seed); nperiods=Int(ceil((z2-z1)/pitch))+2; jit=ler_sigma.*randn(nperiods)
mat=ones(Int,Nn)
for i in 1:Nn
  if z1<=z[i]<=z2
    pidx=clamp(Int(floor((z[i]-z1)/pitch))+1,1,length(jit))
    localx=mod(z[i]-z1,pitch); w=clamp(2*radius_frac*pitch + jit[pidx],0.1*pitch,0.9*pitch)
    mat[i] = localx < w ? 2 : 1
  end
end
st=NLMaxwell1D(Nn,h,[vac,pil],mat; scheme=:compact4, npml=80, kerr=:energy)
ω=2π*freq; t0=50.0; T0=18.0; js=120; amp=2*0.18/h
s(t)=amp*sech((t-t0)/T0)*sin(ω*t)
i_inc=round(Int,6.0/h); i_ref=round(Int,4.0/h); i_tr=round(Int,34.0/h)
inc=Float64[]; refp=Float64[]; trp=Float64[]; snaps=Dict{Int,Vector{Float64}}()
for n in 1:tsteps
  step!(st; src=(js,s(st.t+st.dt/2)))
  push!(inc,st.E[i_inc]); push!(refp,st.E[i_ref]); push!(trp,st.E[i_tr])
  (n==tsteps÷3 || n==2*tsteps÷3 || n==tsteps) && (snaps[n]=copy(st.E))
end
p1=plot(xlabel="z (um)", ylabel="E", title="Pillar field (pitch=$(pitch), rf=$(radius_frac), f=$(freq), LER=$(ler_sigma))")
for n in sort(collect(keys(snaps))); plot!(p1,z,snaps[n],label="n=$n"); end
vspan!(p1,[z1,z2],alpha=0.1,label="pillars")
savefig(p1,"FIELD")
t=(0:length(inc)-1).*st.dt
p2=plot(t,inc,label="incident",xlabel="t (norm)",ylabel="E",title="Incident/Reflected/Transmitted")
plot!(p2,t,refp,label="reflected"); plot!(p2,t,trp,label="transmitted")
savefig(p2,"PROBE")
Eend=snaps[maximum(keys(snaps))]; idxs=findall(i->z1<=z[i]<=z2,eachindex(z)); ee=abs.(Eend[idxs]); zz=z[idxs]
peak=maximum(ee); thr=peak/2; above=findall(ee.>=thr); fwhm = isempty(above) ? NaN : (zz[above[end]]-zz[above[1]])
refe=sqrt(mean(refp[end÷2:end].^2)); ince=sqrt(mean(inc[1:end÷2].^2))
println("peak=$(peak)"); println("fwhm=$(fwhm)"); println("reflect_ratio=$(refe/max(ince,eps()))")
end
main()
'''
    code = code.replace("MFDPATH", str(META/"src"))
    for k,v in {"PITCH":pitch,"RF":rf,"FREQ":freq,"LER":ler,"STEPS":steps,"SEED":seed}.items(): code=code.replace(k,str(v))
    code = code.replace("FIELD", str(field)).replace("PROBE", str(probe))
    rc,out,err = run_julia(code, timeout=300)
    res={"rc":rc,"stdout":out[-2000:],"stderr":err[-1500:],"field_png":field.name,"probe_png":probe.name}
    for line in out.splitlines():
        for k in ("peak","fwhm","reflect_ratio"):
            if line.startswith(k+"="):
                try: res[k]=float(line.split("=")[1])
                except: pass
    return res

def scan_sim(b):
    # return existing transcript if present
    t = (ROOT/"pillar_scan.transcript.log")
    return {"transcript": t.read_text()[-4000:] if t.exists() else "no transcript"}

class H(BaseHTTPRequestHandler):
    def _send(self, code, body, ctype="text/html"):
        b = body.encode() if isinstance(body,str) else body
        self.send_response(code); self.send_header("Content-Type", ctype); self.send_header("Content-Length", str(len(b))); self.end_headers(); self.wfile.write(b)
    def do_GET(self):
        p = urllib.parse.urlparse(self.path).path
        if p in ("/","/index.html"): return self._send(200, HTML)
        if p.startswith("/plots/"):
            f = OUT / Path(p).name
            if f.exists(): return self._send(200, f.read_bytes(), "image/png")
            return self._send(404, "not found", "text/plain")
        return self._send(404, "not found", "text/plain")
    def do_POST(self):
        n = int(self.headers.get("Content-Length",0)); body = self.rfile.read(n) if n else b"{}"
        try: b = json.loads(body.decode())
        except: b = {}
        p = urllib.parse.urlparse(self.path).path
        try:
            if p=="/api/metalens": r=metalens_sim(b)
            elif p=="/api/pillar": r=pillar_sim(b)
            elif p=="/api/scan": r=scan_sim(b)
            else: r={"error":"unknown"}
        except Exception as e:
            r={"error":str(e)}
        self._send(200, json.dumps(r), "application/json")
    def log_message(self, fmt, *args): pass

if __name__ == "__main__":
    port = int(os.environ.get("PORT","8788"))
    print(f"MetaLens GUI http://127.0.0.1:{port}")
    HTTPServer(("127.0.0.1", port), H).serve_forever()
