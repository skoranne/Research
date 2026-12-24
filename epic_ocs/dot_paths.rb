# Which bus feeds which cell, read back from the mask alone.  klayout -b -r dot_paths.rb -rd input=out/dot8.gds -rd n=8 [-rd pd=4] [-rd plant=1]      plant=1 removes one tap
require "json"; ly = RBA::Layout.new; ly.read($input); t = ly.top_cell; n = $n.to_i; npd = $pd ? $pd.to_i : 2; reg = lambda { |l, d| RBA::Region.new(t.begin_shapes_rec(ly.layer(l, d))).merged }
lj = {}; ly.layer_infos.each { |i| lj[[i.layer, i.datatype]] = 1 }; k = JSON.parse(File.read("sp90v/tech.json"))["layers"]; g = lambda { |s| reg.call(*k[s]) }
wg, x, ln, pd, cp = g.call("WG"), g.call("XING"), g.call("LN"), g.call("PD"), g.call("COUPLER"); u = 1000
taps = RBA::Region.new; cp.each { |p| b = p.bbox; taps.insert(p) if [b.width, b.height].min < 30 * u }
if $plant.to_s == "1"; q = taps.each.to_a[n + 3]; wg = wg - (RBA::Region.new(q) - wg.interacting(x).merged.sized(0)); wg = wg.merged; b = q.bbox; end
net = ((wg - x) - ln).merged.each.to_a; idx = RBA::Layout.new; c = idx.create_cell("n"); sh = c.shapes(idx.layer(1, 0)); net.each_with_index { |p, i| sh.insert(p, i) }
at = lambda { |box| r = []; sh.each_touching(box) { |s| r << s.prop_id if (RBA::Region.new(s.polygon) & RBA::Region.new(box)).area > 0 }; r.uniq }
cellnet = {}; pd.each { |p| at.call(p.bbox).each { |i| (cellnet[i] ||= 0); cellnet[i] += 1 } }
par = (0...net.size).to_a; f = lambda { |i| i = par[i] while par[i] != i; i }; src = Hash.new { |h, i| h[i] = [] }
link = lambda { |i, j| ci, cj = cellnet[i], cellnet[j]; if ci then src[i] << j elsif cj then src[j] << i else par[f.call(i)] = f.call(j) end }
x.each { |p| b = p.bbox; m = b.center; e = 200; w = 400
  l = at.call(RBA::Box.new(b.left - e, m.y - w, b.left, m.y + w)); r = at.call(RBA::Box.new(b.right, m.y - w, b.right + e, m.y + w)); o = at.call(RBA::Box.new(m.x - w, b.top, m.x + w, b.top + e)); d = at.call(RBA::Box.new(m.x - w, b.bottom - e, m.x + w, b.bottom))
  link.call(l[0], r[0]) if l[0] && r[0]; link.call(o[0], d[0]) if o[0] && d[0] }
taps.each { |p| a = at.call(p.bbox); cs = a.select { |i| cellnet[i] }; bs = a.reject { |i| cellnet[i] }; cs.each { |i| bs.each { |j| src[i] << j } }; cs.combination(2) { |i, j| src[i] << j; src[j] << i } if bs.empty? }
pairs = cellnet.keys.map { |i| src[i].map { |j| cellnet[j] ? "cell" : f.call(j) }.uniq.sort_by(&:to_s) }; bus = pairs.flatten.uniq; mod = bus.map { |b| ln.interacting(RBA::Region.new(net.each_with_index.select { |_, i| f.call(i) == b }.map(&:first))).count }
ok = pairs.size == n * n && pairs.uniq.size == n * n && pairs.all? { |p| p.size == 2 } && bus.size == 2 * n && bus.all? { |b| pairs.count { |p| p.include?(b) } == n } && cellnet.values.all? { |v| v == npd } && mod.all? { |m| m == 1 }
puts "cells #{pairs.size}, buses #{bus.size}, distinct (row, column) pairs #{pairs.uniq.size}, cells with #{npd} diodes #{cellnet.values.count(npd)}, buses fed by one modulator #{mod.count(1)}: #{ok ? 'PASS' : 'FAIL'}"
