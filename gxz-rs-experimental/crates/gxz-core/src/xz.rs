// SPDX-License-Identifier: MIT
//
// The fixed .xz container structures that gxz_enc.c writes with liblzma's
// public header functions (lzma_stream_header_encode, lzma_block_header_*,
// lzma_index_*, lzma_stream_footer_encode, the LZMA2 filter properties),
// reimplemented natively after the .xz file format specification 1.2.1
// (Collin & Pavlov) and liblzma 5.8 (lzma2_encoder.c, index_encoder.c):
// one Stream, one Block, CRC64, one LZMA2 filter, sizes not stored in the
// Block Header.

use crate::crc::crc32;

pub const STREAM_HEADER_SIZE: usize = 12;
const MAGIC: [u8; 6] = [0xFD, b'7', b'z', b'X', b'Z', 0x00];
const FOOTER_MAGIC: [u8; 2] = [b'Y', b'Z'];
const CHECK_CRC64: u8 = 0x04;
const CHECK_SIZE: u64 = 8;

/// Stream Header (12 bytes).
pub fn stream_header(out: &mut [u8]) {
    out[..6].copy_from_slice(&MAGIC);
    out[6] = 0;
    out[7] = CHECK_CRC64;
    let c = crc32(&out[6..8], 0);
    out[8..12].copy_from_slice(&c.to_le_bytes());
}

fn dist_slot(x: u32) -> u32 {
    if x < 4 {
        return x;
    }
    let n = 31 - x.leading_zeros();
    (n << 1) | ((x >> (n - 1)) & 1)
}

/// LZMA2 Filter Properties: the dictionary size byte
/// (lzma_lzma2_props_encode).
pub fn lzma2_dict_prop(dict_size: u32) -> u8 {
    let mut d = if dict_size > 4096 { dict_size } else { 4096 };
    // Round up to the next 2^n - 1 or 2^n + 2^(n - 1) - 1.
    d -= 1;
    d |= d >> 2;
    d |= d >> 3;
    d |= d >> 4;
    d |= d >> 8;
    d |= d >> 16;
    if d == u32::MAX {
        40
    } else {
        (dist_slot(d + 1) - 24) as u8
    }
}

/// Block Header without stored sizes and with one LZMA2 filter; returns its
/// size (12 bytes).
pub fn block_header(out: &mut [u8], dict_size: u32) -> usize {
    // size byte, flags, filter ID 0x21, properties size 1, properties,
    // padding to a multiple of four, CRC32.
    let size = 12usize;
    out[0] = (size / 4 - 1) as u8;
    out[1] = 0x00; // one filter, no sizes
    out[2] = 0x21;
    out[3] = 0x01;
    out[4] = lzma2_dict_prop(dict_size);
    out[5] = 0;
    out[6] = 0;
    out[7] = 0;
    let c = crc32(&out[..8], 0);
    out[8..12].copy_from_slice(&c.to_le_bytes());
    size
}

fn vli(out: &mut Vec<u8>, mut v: u64) {
    while v >= 0x80 {
        out.push((v as u8) | 0x80);
        v >>= 7;
    }
    out.push(v as u8);
}

/// Unpadded Size of the Block (lzma_block_unpadded_size).
pub fn unpadded_size(header_size: u32, compressed: u64) -> u64 {
    header_size as u64 + compressed + CHECK_SIZE
}

/// Index with one record (lzma_index_buffer_encode).
pub fn index(unpadded: u64, uncompressed: u64) -> Vec<u8> {
    let mut v = Vec::with_capacity(32);
    v.push(0x00); // Index Indicator
    vli(&mut v, 1);
    vli(&mut v, unpadded);
    vli(&mut v, uncompressed);
    while v.len() % 4 != 0 {
        v.push(0);
    }
    let c = crc32(&v, 0);
    v.extend_from_slice(&c.to_le_bytes());
    v
}

/// Stream Footer (12 bytes) for an Index of index_size bytes.
pub fn stream_footer(out: &mut [u8], index_size: u64) {
    let bs = (index_size / 4 - 1) as u32;
    out[4..8].copy_from_slice(&bs.to_le_bytes());
    out[8] = 0;
    out[9] = CHECK_CRC64;
    let c = crc32(&out[4..10], 0);
    out[0..4].copy_from_slice(&c.to_le_bytes());
    out[10..12].copy_from_slice(&FOOTER_MAGIC);
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn dict_props() {
        assert_eq!(lzma2_dict_prop(1 << 26), 28); // xz -9: 0x1C
        assert_eq!(lzma2_dict_prop(4096), 0);
        assert_eq!(lzma2_dict_prop(1), 0);
        assert_eq!(lzma2_dict_prop(3 << 25), 29);
        assert_eq!(lzma2_dict_prop((1 << 26) + 1), 29);
        assert_eq!(lzma2_dict_prop(u32::MAX), 40);
    }
}
