# Connectivity of the assembled driver die, traced by KLayout through the drawn metal (met1 .. met5 and their vias).
#   klayout -b -r driver_die_connect.rb -rd input=driver_die.gds -rd probes=driver_die_probes.json [-rd plant=1]
# For each of the 238 output stages: its input is the net of its core pin, its output is the net of its pad, and its four supply
# trunks are the nets of the VSS, VDD, VMID and VHV pads. Each of the 6 control pins of the core reaches its slot.
# All 238 inputs, 238 outputs, 4 supplies and 6 control nets are different nets.
# plant=1 draws a met4 bridge between the VMID and VHV trunks of one stage first: the check must then fail.
require 'json'
pr = JSON.parse(File.read($probes)); ly = RBA::Layout::new; ly.read($input); top = ly.top_cell
ly.flatten(top.cell_index, -1, true)
lay = {"met1"=>[68,20],"via"=>[68,44],"met2"=>[69,20],"via2"=>[69,44],"met3"=>[70,20],"via3"=>[70,44],"met4"=>[71,20],"via4"=>[71,44],"met5"=>[72,20]}
if $plant
  s = pr["stages"][0]; a = s["vmid"]; b = s["vhv"]
  top.shapes(ly.layer(71, 20)).insert(RBA::DBox::new([a[0], b[0]].min, [a[1], b[1]].min, [a[0], b[0]].max, [a[1], b[1]].max))
end
l2n = RBA::LayoutToNetlist::new(RBA::RecursiveShapeIterator::new(ly, top, []))
reg = {}; order = %w(met1 via met2 via2 met3 via3 met4 via4 met5)
order.each { |n| reg[n] = l2n.make_layer(ly.layer(*lay[n]), n); l2n.connect(reg[n]) }
order.each_cons(2) { |a, b| l2n.connect(reg[a], reg[b]) }
l2n.extract_netlist
id = lambda { |p| n = l2n.probe_net(reg[p[2]], RBA::DPoint::new(p[0], p[1])); n ? n.cluster_id : nil }
sup = {}; pr["supply"].each { |k, p| sup[k] = id.call(p) }
bad = Hash.new(0); ins = []; outs = []
pr["stages"].each do |s|
  i = id.call(s["in"]); o = id.call(s["out"]); ins << i; outs << o
  bad["no metal at a probe"] += 1 if [i, o].include?(nil)
  bad["input is not its core pin"] += 1 unless i && i == id.call(s["core_pin"])
  bad["output is not its pad"] += 1 unless o && o == id.call(s["pad"])
  %w(vss vdd vmid vhv).each { |k| bad["supply trunk is not its pad net"] += 1 unless sup[k] && id.call(s[k]) == sup[k] }
end
ctl = pr["control"].map { |c| i = id.call(c["core_pin"]); bad["control pin is not at its slot"] += 1 unless i && i == id.call(c["slot_pin"]); i }
all = ins + outs + sup.values + ctl
bad["nets merged"] = all.size - all.uniq.size
puts JSON.generate({"stages" => pr["stages"].size, "nets_expected" => all.size, "nets_found" => all.compact.uniq.size, "failures" => bad.select { |k, v| v > 0 }})
