# The assembled chip in one connectivity trace: all SKY130 dies, face down (mirrored) on their bumps, and the wiring of the photonic chip.
#   klayout -b -r epic_assembly.rb -rd chip=out/epic_chip.json [-rd plant=unmirrored|shift]
# Traced: core pin -> output stage input (inside the driver die), output stage -> die pad -> bump -> metal 3, 2, 1 -> electrode of the cell with that
# number; tile transmitters and photodiodes likewise; supplies, clock and reset as one net each over all dies. Transistors are not conductors here.
# plant=unmirrored puts the driver die face up, plant=shift puts one tile 80 um (one pad) off: the trace must then fail.
require 'json'
ch = JSON.parse(File.read($chip)); dir = File.dirname($chip); pre = File.basename($chip).sub("_chip.json", ""); pr = JSON.parse(File.read("#{dir}/#{pre}_probes.json"))
ly = RBA::Layout::new; ly.read("#{dir}/#{pre}_pic.gds"); pic = ly.top_cell; asm = ly.create_cell("epic_chip"); asm.insert(RBA::CellInstArray::new(pic.cell_index, RBA::Trans::new))
SKY = {"met1"=>[68,20],"via"=>[68,44],"met2"=>[69,20],"via2"=>[69,44],"met3"=>[70,20],"via3"=>[70,44],"met4"=>[71,20],"via4"=>[71,44],"met5"=>[72,20],"pad"=>[76,20]}
OFF = 1000; tr = {}; seen = {}
ch["dies"].each do |d|
  unless seen[d["gds"]]
    l2 = RBA::Layout::new; l2.read("#{dir}/#{d["gds"]}"); src = l2.cell(d["top"]); dst = ly.create_cell("die_#{d["top"]}")
    SKY.each { |n, l| i = l2.find_layer(*l); next unless i; r = RBA::Region::new(src.begin_shapes_rec(i)); r.merge; s = l2.dbu / ly.dbu; r = r.transformed(RBA::ICplxTrans::new(s)) if (s - 1).abs > 1e-9; dst.shapes(ly.layer(l[0] + OFF, l[1])).insert(r) }
    seen[d["gds"]] = dst.cell_index
  end
  x, y = d["at"]; x += 80 if $plant == "shift" && d["name"] == (pre == "epic" ? "gdn1" : "tpu3")
  t = ($plant == "unmirrored" && d["name"] == "driver") ? RBA::DTrans::new(0, false, x, y) : RBA::DTrans::new(2, true, x, y)     # mirror x -> -x
  tr[d["name"]] = t; asm.insert(RBA::DCellInstArray::new(seen[d["gds"]], t))
end
flat = RBA::Layout::new; flat.dbu = ly.dbu; ft = flat.create_cell("flat")                              # flat: a net inside one of two equal dies must not share its number with the other
ly.layer_indexes.each { |i| f = ly.get_info(i); RBA::Region::new(asm.begin_shapes_rec(i)).merged.each { |p| ft.shapes(flat.layer(f.layer, f.datatype)).insert(p) } if [11, 13, 14, 15, 16, 17].include?(f.layer) || f.layer > OFF }
ly = flat; l2n = RBA::LayoutToNetlist::new(RBA::RecursiveShapeIterator::new(ly, ft, [])); l2n.threads = 6; r = {}
mk = lambda { |n, a, b| r[n] = l2n.make_layer(ly.layer(a, b), n); l2n.connect(r[n]) }
{"M1"=>[11,0],"VIA1"=>[15,0],"M2"=>[13,0],"VIA2"=>[16,0],"M3"=>[14,0],"TOPPAD"=>[17,0]}.each { |n, l| mk.call(n, *l) }
SKY.each { |n, l| mk.call("s_" + n, l[0] + OFF, l[1]) }
bump = r["TOPPAD"] & r["s_pad"]; l2n.register(bump, "bump"); l2n.connect(bump)
%w(M1 VIA1 M2 VIA2 M3).each_cons(2) { |a, b| l2n.connect(r[a], r[b]) }; %w(met1 via met2 via2 met3 via3 met4 via4 met5).each_cons(2) { |a, b| l2n.connect(r["s_" + a], r["s_" + b]) }
l2n.connect(r["M3"], bump); l2n.connect(bump, r["s_met5"]); l2n.extract_netlist
id = lambda { |l, p| n = l2n.probe_net(r[l], p); n ? n.expanded_name + "/" + n.cluster_id.to_s : nil }
nets = Hash.new { |h, k| h[k] = [] }; miss = []; add = lambda { |net, l, p| i = id.call(l, p); i ? nets[net] << i : miss << [net, l, p.x.round, p.y.round] }
pr.each { |net, x, y, l| add.call(net, l, RBA::DPoint::new(x, y)) }
dp = JSON.parse(File.read("#{dir}/driver_die_probes.json")); t = tr["driver"]; at = lambda { |tt, p| tt * RBA::DPoint::new(p[0], p[1]) }
dp["stages"].each do |s|
  g = s["net"]
  add.call(g, "s_" + s["out"][2], at.call(t, s["out"])); add.call("core " + g, "s_" + s["in"][2], at.call(t, s["in"])); add.call("core " + g, "s_" + s["core_pin"][2], at.call(t, s["core_pin"]))
  %w(vss vdd vmid vhv).each { |k| add.call(k.upcase, "s_" + s[k][2], at.call(t, s[k])) }
end
ch["dies"].each do |d|
  next if d["name"] == "driver"
  j = JSON.parse(File.read("#{dir}/#{d["gds"].sub(".gds", ".json")}")); a = ch["ports"].index(d["name"]); t = tr[d["name"]]
  nm = lambda { |n| %w(VSS VDD VMID VHV clk rst_n).include?(n) ? n : n =~ /^me(\d)$/ ? ((a >> $1.to_i) & 1 == 1 ? "VDD" : "VSS") : n =~ /^mod(\d*)$/ ? "mod#{a}" + ($1 == "" ? "" : "_" + $1) : n =~ /^pdin(\d*)$/ ? "pd#{a}" + ($1 == "" ? "" : "_" + $1) : "#{d["name"]}.#{n}" }
  j["probes"].each { |p| add.call(nm.call(p["net"]), "s_" + p["at"][2], at.call(t, p["at"])) }; j["core_pins"].each { |n, p| add.call(nm.call(n), "s_" + p[2], at.call(t, p)) }
end
open = nets.select { |k, v| v.uniq.size > 1 }.keys; own = Hash.new { |h, k| h[k] = [] }; nets.each { |k, v| v.uniq.each { |i| own[i] |= [k] } }; sh = own.values.select { |v| v.size > 1 }
puts JSON.generate({"dies"=>ch["dies"].size, "bumps"=>bump.merged.count, "bumps_expected"=>ch["dies"].sum { |d| d["bumps"].size }, "probes"=>nets.values.sum(&:size), "nets"=>nets.size, "probe_without_metal"=>miss.size, "opens"=>open.size, "open"=>open.first(5), "shorts"=>sh.size, "short"=>sh.first(2).map { |v| v.first(4) }})
