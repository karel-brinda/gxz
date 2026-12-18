// SPDX-License-Identifier: MIT
//
// gxz: CRC64 (ECMA-182, reflected; the .xz integrity check) of the tar
// stream (port of gxz_crc.c), and CRC32 for the .xz headers.
//
// liblzma 5.8.4 computes CRC64 by carry-less multiplication on x86 only;
// on arm64 it falls back to the slice-by-four tables (~0.9 GB/s on an
// Apple M1), which made the checksum the largest single cost of gxz on
// clonal collections. This file folds the stream with the ARMv8 PMULL
// instruction instead: four 128-bit lanes are folded by 512 bits per
// 64 input bytes, merged, and reduced by Barrett reduction. The method
// and the constants for 128- and 512-bit folds are those of
// src/liblzma/check/crc_x86_clmul.h (Collin & Kurdyukov; after Gopal et
// al., "Fast CRC Computation for Generic Polynomials Using PCLMULQDQ
// Instruction", Intel 2009); each fold constant pair is
// { reflect(x^(d+63) mod P), reflect(x^(d-1) mod P) } for a fold
// distance of d bits.
//
// Where the C file calls lzma_crc64 (inputs under 128 bytes, the tail,
// targets without PMULL), this port uses a native slice-by-eight table
// implementation with the same results.

const POLY64: u64 = 0xC96C5795D7870F42;

const fn make_tab64() -> [[u64; 256]; 8] {
    let mut t = [[0u64; 256]; 8];
    let mut i = 0;
    while i < 256 {
        let mut c = i as u64;
        let mut j = 0;
        while j < 8 {
            c = if c & 1 != 0 { (c >> 1) ^ POLY64 } else { c >> 1 };
            j += 1;
        }
        t[0][i] = c;
        i += 1;
    }
    let mut k = 1;
    while k < 8 {
        let mut i = 0;
        while i < 256 {
            let p = t[k - 1][i];
            t[k][i] = (p >> 8) ^ t[0][(p & 0xFF) as usize];
            i += 1;
        }
        k += 1;
    }
    t
}

static TAB64: [[u64; 256]; 8] = make_tab64();

/// lzma_crc64 equivalent (table driven).
pub fn crc64_table(buf: &[u8], crc: u64) -> u64 {
    let t = &TAB64;
    let mut c = !crc;
    let mut chunks = buf.chunks_exact(8);
    for w in &mut chunks {
        let v = c ^ u64::from_le_bytes([w[0], w[1], w[2], w[3], w[4], w[5], w[6], w[7]]);
        c = t[7][(v & 0xFF) as usize]
            ^ t[6][((v >> 8) & 0xFF) as usize]
            ^ t[5][((v >> 16) & 0xFF) as usize]
            ^ t[4][((v >> 24) & 0xFF) as usize]
            ^ t[3][((v >> 32) & 0xFF) as usize]
            ^ t[2][((v >> 40) & 0xFF) as usize]
            ^ t[1][((v >> 48) & 0xFF) as usize]
            ^ t[0][(v >> 56) as usize];
    }
    for &b in chunks.remainder() {
        c = t[0][((c ^ b as u64) & 0xFF) as usize] ^ (c >> 8);
    }
    !c
}

#[cfg(all(target_arch = "aarch64", target_feature = "aes", target_endian = "little", not(gxz_scalar)))]
mod pmull {
    use core::arch::aarch64::*;

    const CRC_K128_LO: u64 = 0xe05dd497ca393ae4;
    const CRC_K128_HI: u64 = 0xdabe95afc7875f40;
    const CRC_K512_LO: u64 = 0x6ae3efbb9dd441f3;
    const CRC_K512_HI: u64 = 0x081f6054a7842df4;
    const CRC_MU: u64 = 0x9c3e466c172963d5;
    const CRC_P: u64 = 0x92d8af2baf0e1e84; // x^64 term handled by a shift

    #[inline(always)]
    unsafe fn crc_load(p: *const u8) -> uint64x2_t {
        vreinterpretq_u64_u8(vld1q_u8(p))
    }

    #[inline(always)]
    unsafe fn p128_u64x2(x: u128) -> uint64x2_t {
        core::mem::transmute::<u128, uint64x2_t>(x)
    }

    /// v.lo * k.lo + v.hi * k.hi (carry-less)
    #[inline(always)]
    unsafe fn crc_fold(v: uint64x2_t, k: poly64x2_t) -> uint64x2_t {
        let p = vreinterpretq_p64_u64(v);
        let a = p128_u64x2(vmull_p64(vgetq_lane_p64::<0>(p), vgetq_lane_p64::<0>(k)));
        let b = p128_u64x2(vmull_high_p64(p, k));
        veorq_u64(a, b)
    }

    pub fn gxz_crc64(buf: &[u8], crc: u64) -> u64 {
        let mut size = buf.len();
        if size < 128 {
            return super::crc64_table(buf, crc);
        }
        unsafe {
            let mut p = buf.as_ptr();
            let k128 = vcombine_p64(vcreate_p64(CRC_K128_LO), vcreate_p64(CRC_K128_HI));
            let k512 = vcombine_p64(vcreate_p64(CRC_K512_LO), vcreate_p64(CRC_K512_HI));

            let mut v0 = veorq_u64(crc_load(p), vcombine_u64(vcreate_u64(!crc), vcreate_u64(0)));
            let mut v1 = crc_load(p.add(16));
            let mut v2 = crc_load(p.add(32));
            let mut v3 = crc_load(p.add(48));
            p = p.add(64);
            size -= 64;

            while size >= 64 {
                v0 = veorq_u64(crc_fold(v0, k512), crc_load(p));
                v1 = veorq_u64(crc_fold(v1, k512), crc_load(p.add(16)));
                v2 = veorq_u64(crc_fold(v2, k512), crc_load(p.add(32)));
                v3 = veorq_u64(crc_fold(v3, k512), crc_load(p.add(48)));
                p = p.add(64);
                size -= 64;
            }

            // Merge the four lanes into one.
            v1 = veorq_u64(v1, crc_fold(v0, k128));
            v2 = veorq_u64(v2, crc_fold(v1, k128));
            let mut v = veorq_u64(v3, crc_fold(v2, k128));

            while size >= 16 {
                v = veorq_u64(crc_fold(v, k128), crc_load(p));
                p = p.add(16);
                size -= 16;
            }

            // 128 -> 64 bits: v.lo * x^(64+63) + v.hi
            let vp = vreinterpretq_p64_u64(v);
            v = veorq_u64(
                p128_u64x2(vmull_p64(vgetq_lane_p64::<0>(vp), vgetq_lane_p64::<1>(k128))),
                vcombine_u64(vget_high_u64(v), vcreate_u64(0)),
            );

            // Barrett reduction
            let t1 = p128_u64x2(vmull_p64(
                vgetq_lane_p64::<0>(vreinterpretq_p64_u64(v)),
                CRC_MU,
            ));
            let t2 = p128_u64x2(vmull_p64(
                vgetq_lane_p64::<0>(vreinterpretq_p64_u64(t1)),
                CRC_P,
            ));
            v = veorq_u64(v, vcombine_u64(vcreate_u64(0), vget_low_u64(t1)));
            v = veorq_u64(v, t2);
            let crc = !vgetq_lane_u64::<1>(v);

            // The last < 16 bytes continue from the reduced value.
            if size == 0 {
                crc
            } else {
                super::crc64_table(core::slice::from_raw_parts(p, size), crc)
            }
        }
    }
}

/// CRC64 of the .xz integrity check (same contract as lzma_crc64).
#[cfg(all(target_arch = "aarch64", target_feature = "aes", target_endian = "little", not(gxz_scalar)))]
pub fn gxz_crc64(buf: &[u8], crc: u64) -> u64 {
    pmull::gxz_crc64(buf, crc)
}

/// CRC64 of the .xz integrity check (same contract as lzma_crc64).
#[cfg(not(all(target_arch = "aarch64", target_feature = "aes", target_endian = "little", not(gxz_scalar))))]
pub fn gxz_crc64(buf: &[u8], crc: u64) -> u64 {
    crc64_table(buf, crc)
}

const fn make_tab32() -> [u32; 256] {
    let mut t = [0u32; 256];
    let mut i = 0;
    while i < 256 {
        let mut c = i as u32;
        let mut j = 0;
        while j < 8 {
            c = if c & 1 != 0 { (c >> 1) ^ 0xEDB88320 } else { c >> 1 };
            j += 1;
        }
        t[i] = c;
        i += 1;
    }
    t
}

static TAB32: [u32; 256] = make_tab32();

/// lzma_crc32 equivalent (for the fixed .xz header structures).
pub fn crc32(buf: &[u8], crc: u32) -> u32 {
    let mut c = !crc;
    for &b in buf {
        c = TAB32[((c ^ b as u32) & 0xFF) as usize] ^ (c >> 8);
    }
    !c
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn vectors() {
        assert_eq!(crc64_table(b"123456789", 0), 0x995DC9BBDF1939FA);
        assert_eq!(crc32(b"123456789", 0), 0xCBF43926);
        let mut v = vec![0u8; 100_003];
        let mut x = 1u32;
        for b in v.iter_mut() {
            x = x.wrapping_mul(1103515245).wrapping_add(12345);
            *b = (x >> 16) as u8;
        }
        for n in [0usize, 1, 127, 128, 129, 143, 144, 191, 192, 1000, 100_003] {
            assert_eq!(gxz_crc64(&v[..n], 0), crc64_table(&v[..n], 0), "n={}", n);
            let c = gxz_crc64(&v[..n / 2], 7);
            assert_eq!(gxz_crc64(&v[n / 2..n], c), crc64_table(&v[..n], 7));
        }
    }
}
