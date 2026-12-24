# Connectivity of a tile die traced through met1 .. met5: klayout -b -r tile_die_connect.rb -rd input=die.gds -rd info=die.json [-rd plant=1] [-rd where=NETA,NETB]
# Core pins, slot circuits and pads of a net are one net, different nets are different. plant=1 bridges the first two top pads: must fail.
require 'json'
j = JSON.parse(File.read($info)); ly = RBA::Layout::new; ly.read($input); top = ly.cell(j["die"]); u = ly.dbu
SKY = {"met1"=>[68,20],"via"=>[68,44],"met2"=>[69,20],"via2"=>[69,44],"met3"=>[70,20],"via3"=>[70,44],"met4"=>[71,20],"via4"=>[71,44],"met5"=>[72,20]}
if $plant; a, b = j["pads"][0], j["pads"][1]; top.shapes(ly.layer(72, 20)).insert(RBA::DBox::new(a["x_um"], a["y_um"] - 2, b["x_um"], b["y_um"] + 2)); end
flat = RBA::Layout::new; flat.dbu = u; ft = flat.create_cell("flat"); SKY.each { |n, l| r = RBA::Region::new(top.begin_shapes_rec(ly.layer(*l))); r.merge; ft.shapes(flat.layer(*l)).insert(r) }
l2n = RBA::LayoutToNetlist::new(RBA::RecursiveShapeIterator::new(flat, ft, [])); l2n.threads = 4; r = {}
SKY.each { |n, l| r[n] = l2n.make_layer(flat.layer(*l), n); l2n.connect(r[n]) }; SKY.keys.each_cons(2) { |a, b| l2n.connect(r[a], r[b]) }; l2n.extract_netlist
nets = Hash.new { |h, k| h[k] = [] }; miss = 0; al = {"mod"=>"mod"}
add = lambda { |n, p| x = l2n.probe_net(r[p[2]], RBA::DPoint::new(p[0], p[1])); x ? nets[n] << x.cluster_id : miss += 1 }
j["pads"].each { |p| add.call(p["net"], [p["x_um"], p["y_um"], "met5"]) }; j["probes"].each { |p| add.call(p["net"], p["at"]) }; j["core_pins"].each { |n, p| add.call(n, p) }
own = Hash.new { |h, k| h[k] = [] }; nets.each { |k, v| v.uniq.each { |i| own[i] |= [k] } }
puts JSON.generate({"die"=>j["die"], "nets"=>nets.size, "probes"=>nets.values.sum(&:size), "probe_without_metal"=>miss, "opens"=>nets.select { |k, v| v.uniq.size > 1 }.keys, "shorts"=>own.values.select { |v| v.size > 1 }})
