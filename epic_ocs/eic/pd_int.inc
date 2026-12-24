* Photodiode integrator: the diode pair charges its own capacitance (node x); one clocked pair amplifies x - vref onto two capacitors.
* The reference side xr floats on a capacitor like that of the diodes, so that the kick of the pair and the reset charge cancel.
* rst=1: x and xr to vref, outputs to vdd.  Then light for K slots.  amp=1 for 20 ns: the pair discharges cp / cn, the difference is the reading.
.subckt pd_int x vref rst amp vb op on vdd vss
XI1 on  x    s  vss sky130_fd_pr__nfet_01v8 W=5 L=0.5 m=4
XI2 op  xr   s  vss sky130_fd_pr__nfet_01v8 W=5 L=0.5 m=4
XT1 s   vb   t  vss sky130_fd_pr__nfet_01v8 W=5 L=0.5 m=4
XT2 t   amp  vss vss sky130_fd_pr__nfet_01v8 W=4 L=0.15 m=2
XP1 on  rstb vdd vdd sky130_fd_pr__pfet_01v8 W=4 L=0.15 m=2
XP2 op  rstb vdd vdd sky130_fd_pr__pfet_01v8 W=4 L=0.15 m=2
XRN x   rst  vref vss sky130_fd_pr__nfet_01v8 W=2 L=0.15 m=1
XRP x   rstb vref vdd sky130_fd_pr__pfet_01v8 W=4 L=0.15 m=1
XSN xr  rst  vref vss sky130_fd_pr__nfet_01v8 W=2 L=0.15 m=1
XSP xr  rstb vref vdd sky130_fd_pr__pfet_01v8 W=4 L=0.15 m=1
XVN rstb rst vss vss sky130_fd_pr__nfet_01v8 W=2 L=0.15 m=2
XVP rstb rst vdd vdd sky130_fd_pr__pfet_01v8 W=4 L=0.15 m=2
XC1 on vss sky130_fd_pr__cap_mim_m3_1 W=18 L=18
XC2 op vss sky130_fd_pr__cap_mim_m3_1 W=18 L=18
XCR xr vss sky130_fd_pr__cap_mim_m3_1 W=18 L=18
.ends
