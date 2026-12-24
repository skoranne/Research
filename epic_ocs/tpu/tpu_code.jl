# Codes of the optical link: SECDED(72,64) with odd-weight columns (Hsiao) and CRC-16 (x^16 + x^12 + x^5 + 1, start 0xFFFF) over 64 bit words, as masks.
const COLS = begin w3 = [c for c in 1:255 if count_ones(c) == 3]; w5 = [c for c in 1:255 if count_ones(c) == 5]; vcat(w3, w5[1:8]) end   # column of data bit i (from 0)
ecc_mask(k) = (m = sum(UInt64(1) << i for i in 0:63 if (COLS[i+1] >> k) & 1 == 1); (Int(m & 0xffffffff), Int(m >> 32)))                       # masks on the low and the high half
crc_word(c::Integer, d::UInt64) = (for i in 63:-1:0; f = ((c >> 15) & 1) ⊻ Int((d >> i) & 1); c = ((c << 1) & 0xffff) ⊻ (f == 1 ? 0x1021 : 0); end; Int(c))
const CRC_MASK = [begin mc = sum((((crc_word(1 << j, UInt64(0)) >> k) & 1) << j) for j in 0:15); md = sum(UInt64((crc_word(0, UInt64(1) << j) >> k) & 1) << j for j in 0:63); (mc, Int(md & 0xffffffff), Int(md >> 32)) end for k in 0:15]
# written on their own for the host and the tests: encode and decode bit by bit
ecc(d::UInt64) = foldl(⊻, (COLS[i+1] for i in 0:63 if (d >> i) & 1 == 1); init = 0)
function secded(d::UInt64, c::Integer)                                            # -> data, status (0 clean, 1 corrected, 2 lost)
    s = ecc(d) ⊻ Int(c); s == 0 && return d, 0; iseven(count_ones(s)) && return d, 2; count_ones(s) == 1 && return d, 1
    i = findfirst(==(s), COLS); i === nothing ? (d, 2) : (d ⊻ (UInt64(1) << (i - 1)), 1)
end
