// SPDX-License-Identifier: MIT
//
// SeqKit v2.14.0 "sum -t dna" for normalized linear FASTA (port of
// gxz_seqkit.c).
// https://github.com/shenwei356/seqkit/blob/v2.14.0/seqkit/cmd/sum.go
// Only the optional Phylo index uses this fingerprint. It has 64 bits of
// information even though SeqKit presents it as an MD5 digest.

use gxz_api::die;

// XXH64, seed zero, per the xxHash specification:
// https://github.com/Cyan4973/xxHash/blob/dev/doc/xxhash_spec.md
const P1: u64 = 11400714785074694791;
const P2: u64 = 14029467366897019727;
const P3: u64 = 1609587929392839161;
const P4: u64 = 9650029242287828579;
const P5: u64 = 2870177450012600261;

#[inline]
fn round64(acc: u64, word: u64) -> u64 {
    acc.wrapping_add(word.wrapping_mul(P2)).rotate_left(31).wrapping_mul(P1)
}

#[inline]
fn read_le(p: &[u8], bytes: usize) -> u64 {
    let mut word = 0u64;
    for (i, &b) in p[..bytes].iter().enumerate() {
        word |= (b as u64) << (8 * i);
    }
    word
}

// Fold ASCII in a private stripe. The uppercase archive buffer must remain
// untouched. Binary hash lists bypass the conversion.
#[inline]
fn lower_ascii(dst: &mut [u8], src: &[u8]) {
    for (d, &s) in dst.iter_mut().zip(src.iter()) {
        *d = s.wrapping_add(((s.wrapping_sub(b'A') < 26) as u8) << 5);
    }
}

fn xxh64(p: &[u8], fold: bool) -> u64 {
    let mut lower = [0u8; 32];
    let mut p: &[u8] = p;
    let mut h = P5;
    let len = p.len() as u64;
    if p.len() >= 32 {
        let mut lane = [P1.wrapping_add(P2), P2, 0, 0u64.wrapping_sub(P1)];
        loop {
            let s: &[u8] = if fold {
                lower_ascii(&mut lower, &p[..32]);
                &lower
            } else {
                &p[..32]
            };
            for i in 0..4 {
                lane[i] = round64(lane[i], read_le(&s[8 * i..], 8));
            }
            p = &p[32..];
            if p.len() < 32 {
                break;
            }
        }
        h = lane[0]
            .rotate_left(1)
            .wrapping_add(lane[1].rotate_left(7))
            .wrapping_add(lane[2].rotate_left(12))
            .wrapping_add(lane[3].rotate_left(18));
        for l in lane.iter() {
            h = (h ^ round64(0, *l)).wrapping_mul(P1).wrapping_add(P4);
        }
    }
    h = h.wrapping_add(len);
    let n = p.len();
    let mut tail = [0u8; 32];
    if fold {
        lower_ascii(&mut tail[..n], p);
        p = &tail[..n];
    }
    while p.len() >= 8 {
        h = (h ^ round64(0, read_le(p, 8))).rotate_left(27).wrapping_mul(P1).wrapping_add(P4);
        p = &p[8..];
    }
    if p.len() >= 4 {
        h = (h ^ read_le(p, 4).wrapping_mul(P1)).rotate_left(23).wrapping_mul(P2).wrapping_add(P3);
        p = &p[4..];
    }
    for &b in p {
        h = (h ^ (b as u64).wrapping_mul(P5)).rotate_left(11).wrapping_mul(P1);
    }
    h = (h ^ (h >> 33)).wrapping_mul(P2);
    h = (h ^ (h >> 29)).wrapping_mul(P3);
    h ^ (h >> 32)
}

// RFC 1321, sections 3.1-3.5. The only possible input is the eight
// little-endian bytes of the aggregate XXH64, hence one fixed block.
fn md5_word(word: u64) -> [u8; 32] {
    const T: [u32; 64] = [
        0xd76aa478, 0xe8c7b756, 0x242070db, 0xc1bdceee, 0xf57c0faf, 0x4787c62a, 0xa8304613, 0xfd469501,
        0x698098d8, 0x8b44f7af, 0xffff5bb1, 0x895cd7be, 0x6b901122, 0xfd987193, 0xa679438e, 0x49b40821,
        0xf61e2562, 0xc040b340, 0x265e5a51, 0xe9b6c7aa, 0xd62f105d, 0x02441453, 0xd8a1e681, 0xe7d3fbc8,
        0x21e1cde6, 0xc33707d6, 0xf4d50d87, 0x455a14ed, 0xa9e3e905, 0xfcefa3f8, 0x676f02d9, 0x8d2a4c8a,
        0xfffa3942, 0x8771f681, 0x6d9d6122, 0xfde5380c, 0xa4beea44, 0x4bdecfa9, 0xf6bb4b60, 0xbebfbc70,
        0x289b7ec6, 0xeaa127fa, 0xd4ef3085, 0x04881d05, 0xd9d4d039, 0xe6db99e5, 0x1fa27cf8, 0xc4ac5665,
        0xf4292244, 0x432aff97, 0xab9423a7, 0xfc93a039, 0x655b59c3, 0x8f0ccc92, 0xffeff47d, 0x85845dd1,
        0x6fa87e4f, 0xfe2ce6e0, 0xa3014314, 0x4e0811a1, 0xf7537e82, 0xbd3af235, 0x2ad7d2bb, 0xeb86d391,
    ];
    const SHIFT: [[u32; 4]; 4] = [[7, 12, 17, 22], [5, 9, 14, 20], [4, 11, 16, 23], [6, 10, 15, 21]];
    let mut block = [0u32; 16];
    block[0] = word as u32;
    block[1] = (word >> 32) as u32;
    block[2] = 0x80;
    block[14] = 64;
    let mut state: [u32; 4] = [0x67452301, 0xefcdab89, 0x98badcfe, 0x10325476];
    let (mut a, mut b, mut c, mut d) = (state[0], state[1], state[2], state[3]);
    for i in 0..64usize {
        let (f, j) = match i / 16 {
            0 => ((b & c) | (!b & d), i),
            1 => ((d & b) | (!d & c), 5 * i + 1),
            2 => (b ^ c ^ d, 3 * i + 5),
            _ => (c ^ (b | !d), 7 * i),
        };
        let x = a.wrapping_add(f).wrapping_add(T[i]).wrapping_add(block[j % 16]);
        let s = SHIFT[i / 16][i % 4];
        a = d;
        d = c;
        c = b;
        b = b.wrapping_add(x.rotate_left(s));
    }
    state[0] = state[0].wrapping_add(a);
    state[1] = state[1].wrapping_add(b);
    state[2] = state[2].wrapping_add(c);
    state[3] = state[3].wrapping_add(d);
    const DIGITS: &[u8; 16] = b"0123456789abcdef";
    let mut hex = [0u8; 32];
    for i in 0..16 {
        let byte = (state[i / 4] >> (8 * (i % 4))) as u8;
        hex[2 * i] = DIGITS[(byte >> 4) as usize];
        hex[2 * i + 1] = DIGITS[(byte & 15) as usize];
    }
    hex
}

/// SeqKit v2.14.0 sum -t dna on a normalized FASTA with count records
/// (gxz_seqkit_sum). A leading headerless sequence has no SeqKit
/// fingerprint ("-").
pub fn seqkit_sum(g: &[u8], count: usize) -> Vec<u8> {
    if !g.is_empty() && g[0] != b'>' {
        // GXZ accepts a leading headerless sequence. SeqKit rejects it.
        return b"-".to_vec();
    }
    if count > usize::MAX / 8 - 2 {
        die!("too many sequences for --index");
    }
    let bytes = (count + 2) * 8;
    let mut hashes: Vec<u64> = Vec::new();
    if hashes.try_reserve_exact(count + 2).is_err() {
        die!("out of memory ({} bytes)", bytes);
    }

    // Each normalized record has one header and one sequence line,
    // including an empty line if the record has no bases. SeqKit counts
    // embedded spaces and tabs here, unlike total_sequence_length.
    let mut p = 0usize;
    let mut total = 0usize;
    for _ in 0..count {
        let header_end = g[p..].iter().position(|&c| c == b'\n');
        if header_end.is_none() || g[p] != b'>' {
            die!("invalid normalized FASTA header in --index");
        }
        p += header_end.unwrap() + 1;
        let nl = match g[p..].iter().position(|&c| c == b'\n') {
            Some(i) => i,
            None => die!("invalid normalized FASTA sequence in --index"),
        };
        hashes.push(xxh64(&g[p..p + nl], true));
        total += nl;
        p += nl + 1;
    }

    // Sort as unsigned integers before serializing. Retain duplicates,
    // then append total length and record count, in that order.
    hashes.sort_unstable();
    hashes.push(total as u64);
    hashes.push(count as u64);
    let mut packed = Vec::with_capacity(bytes);
    for h in hashes.iter() {
        packed.extend_from_slice(&h.to_le_bytes());
    }
    let hex = md5_word(xxh64(&packed, false));

    // v2.14.0 emits no alphabet code for a file with zero records.
    let mut s = Vec::with_capacity(64);
    s.extend_from_slice(b"seqkit.v0.1_");
    if count != 0 {
        s.push(b'D');
    }
    s.extend_from_slice(b"LS_k0_");
    s.extend_from_slice(&hex);
    s
}
