# Layout of the billiard random number chip

Companion of `LaTeX/billiards_pic.tex`, stage 3. There is no process for this chip: layers and rules are assumed.

```sh
cd julia/MetaFD && julia --project=. scripts/98_billiard_pic.jl spec     # part sizes -> billiard_pic/spec.json
cd ../../billiard_pic && python3 gen_billiard.py                         # -> out/billiard.gds, .json, .toml
python3 check_layout.py out/billiard --plant                             # connections, wiring, heaters, rules; then eight planted faults (20 s)
python3 draw_layout.py out/billiard ../LaTeX/billiards_layout            # pictures for the paper
```

Needs `gdstk`, `numpy`, `matplotlib`, and KLayout for the rules (`KLAYOUT` = path of the program). Python only because gdstk has no Julia version.

| File | Content |
|---|---|
| `spec.json` | sizes, written by the simulation script; do not edit |
| `gen_billiard.py` | floor plan and routing; every guide is a pen with straights and 20 um bends |
| `check_layout.py` | netlist from the GDS alone, compared with the intended one |
| `rules.drc` | assumed rules for KLayout |
| `rtl/billiard_channel.v`, `rtl/tb.v` | symbol decision and SP 800-90B health tests of one reading; checked by `98_billiard_pic.jl rtl` and `test/t_billiard_pic.jl` |
