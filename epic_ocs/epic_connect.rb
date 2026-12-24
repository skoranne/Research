# Connectivity of the photonic interposer, traced by KLayout through the drawn metal (M1 VIA1 M2 VIA2 M3).
#   klayout -b -r epic_connect.rb -rd input=out/epic_pic.gds -rd probes=out/epic_probes.json [-rd plant=short|open]
# Every probe (bump, bond pad, electrode, ground strip, photodiode contact) carries the net it must be on: all probes of a net on one extracted
# net, different nets on different ones. plant=short bridges two signal nets, plant=open removes one via: the trace must then fail.
require 'json'
pr = JSON.parse(File.read($probes)); ly = RBA::Layout::new; ly.read($input); top = ly.top_cell; ly.flatten(top.cell_index, -1, true)
L = {"M1"=>[11,0], "VIA1"=>[15,0], "M2"=>[13,0], "VIA2"=>[16,0], "M3"=>[14,0]}
if $plant == "short"
  a = pr.select { |p| p[0].start_with?("drv[") && p[3] == "M3" }.sort_by { |p| [p[2], p[1]] }; a, b = a[0], a[1]
  top.shapes(ly.layer(14, 0)).insert(RBA::DBox::new([a[1], b[1]].min, a[2] - 2, [a[1], b[1]].max, a[2] + 2))
elsif $plant == "open"
  p = pr.find { |q| q[0] == "drv[17]" && q[3] == "M1" }; s = top.shapes(ly.layer(15, 0)); hit = []
  s.each_touching(RBA::DBox::new(p[1] - 1258, p[2] - 25, p[1] + 1258, p[2] + 25).to_itype(ly.dbu)) { |x| hit << x }
  hit.each { |x| s.erase(x) }; $stderr.puts "removed #{hit.size} via(s)"
end
l2n = RBA::LayoutToNetlist::new(RBA::RecursiveShapeIterator::new(ly, top, [])); l2n.threads = 4; r = {}; o = %w(M1 VIA1 M2 VIA2 M3)
o.each { |n| r[n] = l2n.make_layer(ly.layer(*L[n]), n); l2n.connect(r[n]) }
o.each_cons(2) { |a, b| l2n.connect(r[a], r[b]) }
l2n.extract_netlist
nets = Hash.new { |h, k| h[k] = [] }; miss = []
pr.each { |net, x, y, l| n = l2n.probe_net(r[l], RBA::DPoint::new(x, y)); n ? nets[net] << n.cluster_id : miss << [net, x, y, l] }
open = nets.select { |k, v| v.uniq.size > 1 }.map { |k, v| [k, v.uniq.size] }; own = Hash.new { |h, k| h[k] = [] }; nets.each { |k, v| v.uniq.each { |i| own[i] |= [k] } }
single = pr.group_by { |p| p[0] }.select { |k, v| v.size < 2 }.keys
puts JSON.generate({"probes"=>pr.size, "nets"=>nets.size, "probe_without_metal"=>miss.first(5), "open"=>open.first(8), "opens"=>open.size, "shorted"=>own.values.select { |v| v.size > 1 }.first(5), "nets_with_one_probe"=>single})
