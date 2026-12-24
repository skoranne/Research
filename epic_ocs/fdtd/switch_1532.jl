# Parts of the 1.31 um switch at the erbium wavelength 1.532 um (used by julia/MetaFD/scripts/96_tls_qpu.jl): crossing and couplers as designed, couplers shortened, then the crossing optimised again.
#   ./gpu.sh switch_1532.jl      about 6 minutes on the GPU host; the output is kept in julia/MetaFD/results/tls_qpu/switch_1532.txt
include("parts.jl")
src=read("epic_cross2.jl",String); for l in split(src,'\n'); startswith(l,"wprof(") && include_string(Main,l); end
i=findfirst("function xing",src)[1]; j=findnext("\nend\n",src,i)[end]; include_string(Main,src[i:j])
p=[3.647,2.592,2.282,9.995]
for (nm,pp,lam) in (("as designed",p,1.31),("as designed",p,1.532),("scaled profile, guide 1.0 um",p.*[1,1,1,1.17],1.532))
  r=solve([xing(pp;lam)],32.0,32.0;h=0.05,passes=1.8); println("crossing ",nm," ",lam," loss dB ",-pic_dB(r.P[1]["out"]/r.P[1]["in1"])); flush(stdout) end
for (nm,M,s) in (("1x2",M12,1.0),("2x2",M22,1.0)), (lam,q) in ((1.31,1.0),(1.532,1.0),(1.532,1.31/1.532),(1.532,0.83))
  d=(W=M.W,L=M.L*q,yo=M.yo,wt=M.wt); a=coupler(d;yin=nm=="1x2" ? [0.0] : [d.yo],lam); r=solve([a[1]],a[2],a[3];h=0.05); P=r.P[1]; println("MMI ",nm," lam ",lam," length x",round(q,digits=3)," loss dB ",-pic_dB((P["out1"]+P["out2"])/P["in1"])," split ",P["out1"]/(P["out1"]+P["out2"])); flush(stdout) end
# random search over the same four numbers
rng=Xoshiro(5); x=[3.647,2.592,2.282,9.995]; best=0.0; ok(p)=5<=p[4]<=11.5&&all(1.0 .<=p[1:3].<=4.4)
for rd in 1:7; global x, best; local c, r, t, i; s=0.4*0.62^(rd-1); c=[x]; while length(c)<12; p=x.+s.*randn(rng,4).*[1,1,1,2.5]; ok(p)&&push!(c,p); end
 r=solve([xing(p;lam=1.532) for p in c],32.0,32.0;h=0.05,passes=1.5); t=[r.P[k]["out"]/r.P[k]["in1"] for k in 1:12]; i=argmax(t); best=t[i]; x=c[i]; println(rd," ",round.(x,digits=3)," loss dB ",-pic_dB(best)); flush(stdout); end
r=solve([xing(x;lam) for lam in (1.522,1.532,1.542)],32.0,32.0;h=0.05,passes=1.8); println([-pic_dB(r.P[k]["out"]/r.P[k]["in1"]) for k in 1:3])
