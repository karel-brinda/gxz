// SPDX-License-Identifier: MIT
//
// SeqKit v2.14.0 "sum -t dna" for normalized linear FASTA.
// https://github.com/shenwei356/seqkit/blob/v2.14.0/seqkit/cmd/sum.go
// Only the optional Phylo index uses this fingerprint. It has 64 bits
// of information even though SeqKit presents it as an MD5 digest.

#include "gxz.h"

#include <stdlib.h>
#include <string.h>


// XXH64, seed zero, per the xxHash specification:
// https://github.com/Cyan4973/xxHash/blob/dev/doc/xxhash_spec.md
static const uint64_t p1 = UINT64_C(11400714785074694791);
static const uint64_t p2 = UINT64_C(14029467366897019727);
static const uint64_t p3 = UINT64_C(1609587929392839161);
static const uint64_t p4 = UINT64_C(9650029242287828579);
static const uint64_t p5 = UINT64_C(2870177450012600261);

static uint64_t
rol64(uint64_t x, unsigned shift)
{
	return (x << shift) | (x >> (64 - shift));
}

static uint64_t
round64(uint64_t acc, uint64_t word)
{
	return rol64(acc + word * p2, 31) * p1;
}

static uint64_t
read_le(const uint8_t *p, unsigned bytes)
{
	uint64_t word = 0;
	for (unsigned i = 0; i < bytes; ++i)
		word |= (uint64_t)p[i] << (8 * i);
	return word;
}

static void
write_le64(uint8_t *p, uint64_t word)
{
	for (unsigned i = 0; i < 8; ++i)
		p[i] = (uint8_t)(word >> (8 * i));
}

// Fold ASCII in a private stripe. The uppercase archive buffer must
// remain untouched. Binary hash lists bypass the conversion.
static void
lower_ascii(uint8_t *dst, const uint8_t *src, size_t n)
{
	for (size_t i = 0; i < n; ++i)
		dst[i] = (uint8_t)(src[i] + (((uint8_t)(src[i] - 'A') < 26) << 5));
}

static uint64_t
xxh64(const uint8_t *p, size_t n, bool fold)
{
	uint8_t lower[32];
	uint64_t h = p5;
	const size_t len = n;
	if (n >= 32) {
		uint64_t lane[4] = { p1 + p2, p2, 0, 0 - p1 };
		do {
			if (fold)
				lower_ascii(lower, p, 32);
			const uint8_t *s = fold ? lower : p;
			for (unsigned i = 0; i < 4; ++i)
				lane[i] = round64(lane[i], read_le(s + 8 * i, 8));
			p += 32;
			n -= 32;
		} while (n >= 32);
		h = rol64(lane[0], 1) + rol64(lane[1], 7)
				+ rol64(lane[2], 12) + rol64(lane[3], 18);
		for (unsigned i = 0; i < 4; ++i)
			h = (h ^ round64(0, lane[i])) * p1 + p4;
	}
	h += len;
	if (fold) {
		lower_ascii(lower, p, n);
		p = lower;
	}
	while (n >= 8) {
		h = rol64(h ^ round64(0, read_le(p, 8)), 27) * p1 + p4;
		p += 8;
		n -= 8;
	}
	if (n >= 4) {
		h = rol64(h ^ (read_le(p, 4) * p1), 23) * p2 + p3;
		p += 4;
		n -= 4;
	}
	for (size_t i = 0; i < n; ++i)
		h = rol64(h ^ (p[i] * p5), 11) * p1;
	h = (h ^ (h >> 33)) * p2;
	h = (h ^ (h >> 29)) * p3;
	return h ^ (h >> 32);
}


// RFC 1321, sections 3.1-3.5. The only possible input is the eight
// little-endian bytes of the aggregate XXH64, hence one fixed block.
static void
md5_word(char hex[33], uint64_t word)
{
	static const uint32_t t[64] = {
		0xd76aa478, 0xe8c7b756, 0x242070db, 0xc1bdceee,
		0xf57c0faf, 0x4787c62a, 0xa8304613, 0xfd469501,
		0x698098d8, 0x8b44f7af, 0xffff5bb1, 0x895cd7be,
		0x6b901122, 0xfd987193, 0xa679438e, 0x49b40821,
		0xf61e2562, 0xc040b340, 0x265e5a51, 0xe9b6c7aa,
		0xd62f105d, 0x02441453, 0xd8a1e681, 0xe7d3fbc8,
		0x21e1cde6, 0xc33707d6, 0xf4d50d87, 0x455a14ed,
		0xa9e3e905, 0xfcefa3f8, 0x676f02d9, 0x8d2a4c8a,
		0xfffa3942, 0x8771f681, 0x6d9d6122, 0xfde5380c,
		0xa4beea44, 0x4bdecfa9, 0xf6bb4b60, 0xbebfbc70,
		0x289b7ec6, 0xeaa127fa, 0xd4ef3085, 0x04881d05,
		0xd9d4d039, 0xe6db99e5, 0x1fa27cf8, 0xc4ac5665,
		0xf4292244, 0x432aff97, 0xab9423a7, 0xfc93a039,
		0x655b59c3, 0x8f0ccc92, 0xffeff47d, 0x85845dd1,
		0x6fa87e4f, 0xfe2ce6e0, 0xa3014314, 0x4e0811a1,
		0xf7537e82, 0xbd3af235, 0x2ad7d2bb, 0xeb86d391,
	};
	static const unsigned shift[4][4] = {
		{ 7, 12, 17, 22 }, { 5, 9, 14, 20 },
		{ 4, 11, 16, 23 }, { 6, 10, 15, 21 }
	};
	const uint32_t block[16] = {
		(uint32_t)word, (uint32_t)(word >> 32), 0x80, [14] = 64
	};
	uint32_t state[4] = { 0x67452301, 0xefcdab89, 0x98badcfe, 0x10325476 };
	uint32_t a = state[0], b = state[1], c = state[2], d = state[3];
	for (unsigned i = 0; i < 64; ++i) {
		uint32_t f;
		unsigned j;
		switch (i / 16) {
		case 0: f = (b & c) | (~b & d); j = i; break;
		case 1: f = (d & b) | (~d & c); j = 5 * i + 1; break;
		case 2: f = b ^ c ^ d; j = 3 * i + 5; break;
		default: f = c ^ (b | ~d); j = 7 * i; break;
		}
		const uint32_t x = a + f + t[i] + block[j % 16];
		const unsigned s = shift[i / 16][i % 4];
		a = d;
		d = c;
		c = b;
		b += (x << s) | (x >> (32 - s));
	}
	state[0] += a;
	state[1] += b;
	state[2] += c;
	state[3] += d;
	static const char digits[] = "0123456789abcdef";
	for (unsigned i = 0; i < 16; ++i) {
		const uint8_t byte = (uint8_t)(state[i / 4] >> (8 * (i % 4)));
		hex[2 * i] = digits[byte >> 4];
		hex[2 * i + 1] = digits[byte & 15];
	}
	hex[32] = '\0';
}


static int
compare_hashes(const void *a, const void *b)
{
	const uint64_t x = *(const uint64_t *)a;
	const uint64_t y = *(const uint64_t *)b;
	return (x > y) - (x < y);
}


void
gxz_seqkit_sum(const gxz_buf *g, size_t count, char sum[GXZ_SEQKIT_SIZE])
{
	if (g->len && g->buf[0] != '>') {
		// GXZ accepts a leading headerless sequence. SeqKit rejects it.
		strcpy(sum, "-");
		return;
	}
	if (count > SIZE_MAX / sizeof(uint64_t) - 2)
		gxz_die("too many sequences for --index");
	const size_t bytes = (count + 2) * sizeof(uint64_t);
	uint64_t *hashes = malloc(bytes);
	if (!hashes)
		gxz_die("out of memory (%zu bytes)", bytes);

	// Each normalized record has one header and one sequence line,
	// including an empty line if the record has no bases. SeqKit counts
	// embedded spaces and tabs here, unlike total_sequence_length.
	const uint8_t *p = g->buf;
	const uint8_t *end = p + g->len;
	size_t total = 0;
	for (size_t i = 0; i < count; ++i) {
		const uint8_t *header_end = memchr(p, '\n', (size_t)(end - p));
		if (!header_end || *p != '>')
			gxz_die("invalid normalized FASTA header in --index");
		p = header_end + 1;
		const uint8_t *nl = memchr(p, '\n', (size_t)(end - p));
		if (!nl)
			gxz_die("invalid normalized FASTA sequence in --index");
		const size_t n = (size_t)(nl - p);
		hashes[i] = xxh64(p, n, true);
		total += n;
		p = nl + 1;
	}

	// Sort as unsigned integers before serializing in place. Retain
	// duplicates, then append total length and record count, in that order.
	qsort(hashes, count, sizeof(*hashes), compare_hashes);
	hashes[count] = total;
	hashes[count + 1] = count;
	uint8_t *packed = (uint8_t *)hashes;
	for (size_t i = 0; i < count + 2; ++i)
		write_le64(packed + 8 * i, hashes[i]);
	char hex[33];
	md5_word(hex, xxh64(packed, bytes, false));
	free(hashes);

	// v2.14.0 emits no alphabet code for a file with zero records.
	snprintf(sum, GXZ_SEQKIT_SIZE, "seqkit.v0.1_%sLS_k0_%s",
			count ? "D" : "", hex);
}
