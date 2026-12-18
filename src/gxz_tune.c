// SPDX-License-Identifier: MIT
//
// gxz - encoder settings: one table, one resolver.
//
// Every tunable of the encoder has an index (the numeric --tune=IDX:VALUE
// of development scripts); the ones meant for experiments also have a
// name, a unit and checked dependencies (--tune=NAME=VALUE, --help=tune).
// gxz_settings_resolve() is the only place where values are decided:
//
//   1. shared defaults            (tune_base)
//   2. preset: --fast, --small    (tune_base)
//   3. data mode: phylo, bms      (mode_policy)
//   4. explicit overrides         (--tune)
//   5. derived values and checks  (thread count, dependencies, memory)
//
// The command line validates with it before an output is opened,
// --show-settings and --help=tune print from it, and the encoder
// (gxz_genome_open) reads its result: nothing about a preset or a data
// mode is decided anywhere else.

#include "gxz.h"

#include <errno.h>
#include <limits.h>
#include <stdarg.h>
#include <stdlib.h>
#include <string.h>
#include <unistd.h>


#define NA (-1) // preset column: as the shared default

// Shared defaults and what the presets change. The comments say what an
// index is; the reasons for the values are in gxz_enc.c where each is
// used (gxz_genome_open).
static const struct {
	uint8_t idx;
	unsigned shared;
	int fast;
	int small;
} tune_base[] = {
	{ 0, 16, NA, NA },       // seed length of the sampled index (bases)
	{ 1, 2, 4, NA },         // log2 of the fine sampling stride
	{ 2, 25, NA, NA },       // log2 of the index buckets
	{ 3, 8, 2, 64 },         // index candidates per probe
	{ 4, 4, NA, NA },        // lc
	{ 5, 0, NA, NA },        // lp
	{ 6, 0, NA, NA },        // pb
	// 7: slice size in MiB, derived from the thread count
	// 8: shortest accepted match, derived from the seed length
	{ 9, 24, NA, NA },       // diagonal limit
	{ 10, 8, NA, NA },       // bytes from which a diagonal is accepted
	{ 11, 24, NA, NA },      // demotion limit
	{ 12, 3, NA, NA },       // slices per pool thread
	{ 13, 64, 13, NA },      // text: nice length
	{ 14, 8, 1, NA },        // text: chain depth (3-byte chain)
	{ 15, 6, NA, NA },       // diagonal penalty
	{ 16, 64, NA, NA },      // switch length
	{ 17, 256, NA, 4096 },   // comparison horizon of candidates (bytes)
	{ 18, 4, 6, 2 },         // log2 of the coarse sampling stride
	{ 19, 64, NA, NA },      // copies up to this length are indexed finely
	{ 20, 1024, 64, 0 },     // misses before probing gets sparse (0: never)
	{ 21, 2, 4, 0 },         // back-off of re-probe checks
	// 22, 23: probes of a re-probe check, derived from the strides
	{ 22, 0, 8, NA },
	{ 24, 96, NA, NA },      // smallest genome parsed in parallel (KiB)
	{ 25, 1, NA, NA },       // parallel indexing
	{ 26, 1U << 20, 3, NA }, // text: skip of the search in earlier waves
	{ 28, 4, 5, NA },        // log2 of the coarse stride in waves of several slices
	{ 29, 50, NA, NA },      // fine pre-indexing (percent)
	{ 30, 1, NA, NA },       // incremental indexing
	{ 31, 0, 32, NA },       // diagonals shorter than this keep probing sparse
	{ 32, 1, 0, NA },        // parser: 0 wave, 1 optimal
	{ 33, 13, NA, NA },      // longest seed of the nearest-occurrence tables
	{ 34, 0x10, NA, 0x7F0 }, // seed lengths with a table of their own (bit mask)
	{ 35, 1, NA, NA },       // shortest region that is parsed optimally
	{ 36, 64, NA, NA },      // nice length of the optimal parse
	{ 37, 1, NA, NA },       // seed-table insertions inside copies
	{ 38, 32, NA, NA },      // matches from this length on are kept (anchors)
	{ 39, 1, NA, NA },       // literal + rep0 moves
	{ 40, 1, NA, NA },       // text priced with the live model
	{ 41, 128, 0, 512 },     // text: depth of the 6-byte chain
	{ 42, 0, NA, NA },       // earlier occurrences of the longest seed
	{ 43, 64, NA, GXZ_DICT_AUTO }, // history in MiB
	{ 44, 0, NA, NA },       // slide space in MiB (0: automatic)
	{ 45, 0, NA, NA },       // limit of the occurrence ring in MiB (0: automatic)
	{ 46, 16, 0, 0 },        // text: inherit the previous match from this length
	{ 47, 0, NA, NA },       // text: depth divisor of inherited positions
	{ 48, 0, NA, NA },       // far seed: bases (0: none; see gxz_enc.c, far_*)
	{ 49, 3, NA, NA },       // log2 of the far seed's sampling interval
};


// What a data mode changes in a preset. BMS superstrings (data mode MS):
//
// --fast. A superstring of k-mers has few repeats of k or more bases; its
// redundancy is in shorter repeats (17...30 bases at k = 31: flanks shared
// by variants) and in diverged copies with a mismatch every few bases
// (error k-mers of read sets). The sparse index of Phylo --fast (a 16-mer
// at every 16th position, every 64th in the coarse pass) finds a repeat
// of L bases with probability about (L - 15) / 16; at every 4th position
// all repeats of 19 or more bases are found. Diagonals are followed
// through denser mismatches (accepted from 4 matching bytes on, probing
// switched after 4), and candidates are compared over the next 32 bytes,
// not 256. 100 MB prefixes, vs. xz -9, Phylo policy -> this policy:
// E. coli pangenome k=31 +12.4% -> +4.2% (3.1 -> 4.0 s), human microbiome
// k=31 +5.3% -> +2.6%, k=15 sets +1.9% unchanged; 150 MB of human RNA-seq
// k=31: +12.9% with only the denser index at every 8th position, +7.4%
// with all rows (8.0 -> 9.6 s); the full RNA-seq set was +13.7%, over the
// cap, before.
//
// Default and --small: the same locus occurs in several variants far
// apart, and the nearest occurrence of a seed is often not the one that
// continues longest. The optimal parse also tries earlier occurrences of
// the longest seed (E. coli pangenome, k = 31, 100 MB prefix, vs. xz -9:
// +1.31% with the nearest only, +0.95%, +0.80%, +0.62%, +0.50%, +0.38%
// with 1, 2, 4, 8, 32 more; Phylo prefixes change by -0.2...+0.1% and
// take 20-30% longer, so the Phylo policy does not use it).
//
// --small without the tables of the seeds of 5...10 bases: on
// superstrings with k = 15 (few repeats of any length) they give +2.1%
// instead of -0.9% vs. xz -9 (short chance matches).
static const struct {
	enum gxz_data data;
	enum gxz_mode mode;
	uint8_t idx;
	unsigned val;
} mode_policy[] = {
	{ GXZ_DATA_MS, GXZ_MODE_FAST, 1, 2 },   // fine grid: every 4th position
	{ GXZ_DATA_MS, GXZ_MODE_FAST, 18, 2 },  // coarse grid: the same
	{ GXZ_DATA_MS, GXZ_MODE_FAST, 3, 4 },   // index candidates per probe
	{ GXZ_DATA_MS, GXZ_MODE_FAST, 10, 4 },  // diagonal accepted from 4 bytes
	{ GXZ_DATA_MS, GXZ_MODE_FAST, 16, 4 },  // switch length
	{ GXZ_DATA_MS, GXZ_MODE_FAST, 17, 32 }, // horizon of the comparison
	{ GXZ_DATA_MS, GXZ_MODE_DEFAULT, 42, 4 },
	{ GXZ_DATA_MS, GXZ_MODE_SMALL, 42, 32 },
	{ GXZ_DATA_MS, GXZ_MODE_SMALL, 34, 0x10 },
};


// Named settings: the controls meant for experiments. Values are given
// in ordinary units; `kind` says how a value maps to the index.
enum { K_INT, K_POW2, K_PARSER, K_DICT };

static const struct {
	const char *name;
	uint8_t idx;
	uint8_t kind;
	unsigned lo, hi; // range of the value as the user writes it
	const char *unit;
	const char *help;
} tune_named[] = {
	{ "parser", 32, K_PARSER, 0, 1, "",
		"wave (greedy, parallel) or optimal (priced, -T1 only)" },
	{ "dict", 43, K_DICT, 64, 1500, "",
		"history: 64MiB...1500MiB, or auto (what the input needs, up "
		"to 1500MiB and a third of the memory); wave: 64MiB only" },
	{ "seed", 0, K_INT, 8, 16, "bases",
		"seed length of the sampled index" },
	{ "stride", 1, K_POW2, 1, 64, "positions",
		"fine sampling interval of the index (power of two)" },
	{ "coarse-stride", 18, K_POW2, 1, 64, "positions",
		"sampling interval inside long copies (power of two, at "
		"least stride)" },
	{ "candidates", 3, K_INT, 1, 4096, "",
		"index candidates compared per probe" },
	{ "horizon", 17, K_INT, 8, 1U << 20, "bytes",
		"how far candidates are compared" },
	{ "dp-min", 35, K_INT, 1, 1U << 30, "bytes",
		"shortest region that is parsed optimally (optimal)" },
	{ "dp-anchor", 38, K_INT, 0, 1U << 30, "bytes",
		"matches from this length on are kept as anchors (optimal)" },
	{ "chain", 42, K_INT, 0, 4096, "",
		"earlier occurrences of the longest seed tried (optimal)" },
	{ "text-depth", 14, K_INT, 0, 65536, "",
		"text search: depth of the 3-byte chain" },
	{ "text-depth2", 41, K_INT, 0, 65536, "",
		"text search: depth of the 6-byte chain (0: none)" },
	{ "text-nice", 13, K_INT, 4, 273, "bytes",
		"text search: stop at a match of this length" },
	{ "far-seed", 48, K_INT, 0, 32, "bases",
		"exact seed of the long-distance search, 0 = none (optimal; "
		"replaces chain; bms -k sets it for --small)" },
	{ "far-sample", 49, K_POW2, 1, 64, "positions",
		"sampling interval of the far seed (power of two)" },
};

#define N_NAMED (sizeof(tune_named) / sizeof(tune_named[0]))


static int
named_of(unsigned idx)
{
	for (size_t j = 0; j < N_NAMED; ++j)
		if (tune_named[j].idx == idx)
			return (int)j;
	return -1;
}


#if defined(__GNUC__) || defined(__clang__)
__attribute__((format(printf, 3, 4)))
#endif
static bool
fail(char *err, size_t errlen, const char *fmt, ...)
{
	va_list ap;
	va_start(ap, fmt);
	vsnprintf(err, errlen, fmt, ap);
	va_end(ap);
	return false;
}


static unsigned
log2u(unsigned v)
{
	unsigned l = 0;
	while ((1U << l) < v)
		++l;
	return l;
}


// Largest history that the automatic choice allows on this host: the
// window (1.25 x history) and the tables together stay under a third of
// the physical memory; never more than the 1500 MiB of the reference.
static uint64_t
hist_host_limit(void)
{
	uint64_t h = (uint64_t)GXZ_DICT_MAX_MIB << 20;
	const long pages = sysconf(_SC_PHYS_PAGES);
	const long psize = sysconf(_SC_PAGESIZE);
	if (pages > 0 && psize > 0) {
		const uint64_t ram = (uint64_t)pages * (uint64_t)psize;
		const uint64_t fixed = (uint64_t)1400 << 20;
		const uint64_t room = ram / 3 > fixed
				? (ram / 3 - fixed) / 5 * 4 : 0;
		if (h > room)
			h = room;
	}
	return h;
}


uint64_t
gxz_dict_encoded(uint64_t dict)
{
	// LZMA2 declares 2^n or 2^n + 2^(n-1), from 4 KiB to 4 GiB - 1.
	for (unsigned d = 0; d < 40; ++d) {
		const uint64_t s = (uint64_t)(2 | (d & 1)) << (d / 2 + 11);
		if (s >= dict)
			return s;
	}
	return UINT32_MAX;
}


bool
gxz_settings_resolve(const gxz_opts *o, gxz_settings *s, char *err,
		size_t errlen)
{
	memset(s, 0, sizeof(*s));
	const bool fast = o->mode == GXZ_MODE_FAST;
	const bool small = o->mode == GXZ_MODE_SMALL;
	const int threads = o->pool_threads > 0 ? o->pool_threads : o->threads;

	// 1 and 2: shared defaults, preset.
	for (size_t j = 0; j < sizeof(tune_base) / sizeof(tune_base[0]); ++j) {
		const unsigned i = tune_base[j].idx;
		s->v[i] = tune_base[j].shared;
		s->src[i] = GXZ_SRC_DEFAULT;
		const int p = fast ? tune_base[j].fast
				: small ? tune_base[j].small : NA;
		if (p != NA) {
			s->v[i] = (unsigned)p;
			s->src[i] = GXZ_SRC_PRESET;
		}
	}
	// 3: data mode.
	for (size_t j = 0; j < sizeof(mode_policy) / sizeof(mode_policy[0]);
			++j)
		if (mode_policy[j].data == o->data
				&& mode_policy[j].mode == o->mode) {
			s->v[mode_policy[j].idx] = mode_policy[j].val;
			s->src[mode_policy[j].idx] = GXZ_SRC_MODE;
		}
	// 4: explicit overrides. Numeric 43:0, 44:0 mean "not given", as
	// they always did.
	for (unsigned i = 0; i < GXZ_NTUNE; ++i) {
		if (o->tune[i] <= 0)
			continue;
		const unsigned val = (unsigned)(o->tune[i] - 1);
		if ((i == 43 || i == 44) && val == 0)
			continue;
		s->v[i] = val;
		s->src[i] = GXZ_SRC_USER;
		s->custom = true;
	}
#define NAMED(i) (o->tune_kind[i] == GXZ_TUNE_NAMED)
#define GIVEN(i) (s->src[i] == GXZ_SRC_USER)

	// 5: derived values and dependencies.
	// Strides: the coarse grid is never finer than the fine one.
	if (s->v[1] > 6)
		return fail(err, errlen, "stride (index 1): at most 64 "
				"(log2 at most 6)");
	if (s->v[18] < s->v[1]) {
		if (NAMED(18))
			return fail(err, errlen, "coarse-stride=%u is smaller "
				"than stride=%u", 1U << s->v[18], 1U << s->v[1]);
		s->v[18] = s->v[1];
		s->src[18] = GXZ_SRC_DERIVED;
	}
	if (s->v[28] < s->v[1]) {
		s->v[28] = s->v[1];
		s->src[28] = GXZ_SRC_DERIVED;
	}
	// Probes of a re-probe check: one fine step (--fast: 8), and one
	// coarse step after a long copy.
	if (s->src[22] == GXZ_SRC_DEFAULT) {
		s->v[22] = 1U << s->v[1];
		s->src[22] = GXZ_SRC_DERIVED;
	}
	if (!GIVEN(23)) {
		s->v[23] = s->v[18] < 31 ? 1U << s->v[18] : 0;
		s->src[23] = GXZ_SRC_DERIVED;
	}
	if (s->v[22] < 1 || s->v[22] > 64 || s->v[23] < 1 || s->v[23] > 64)
		return fail(err, errlen, "strides and re-probe checks "
				"(indices 1, 18, 22, 23): a check covers 1 to 64 "
				"positions (coarse-stride at most 64)");
	// One 4 MiB slice per wave at -T1; 2 MiB slices with a pool.
	if (!GIVEN(7)) {
		s->v[7] = threads > 1 ? 2 : 4;
		s->src[7] = GXZ_SRC_DERIVED;
	}
	if (!GIVEN(8)) {
		s->v[8] = s->v[0];
		s->src[8] = GXZ_SRC_DERIVED;
	}
	// Parser: the optimal parse follows the coder in stream order and
	// is not available to waves of several slices.
	s->optimal = s->v[32] != 0;
	if (s->optimal && threads > 1) {
		if (NAMED(32))
			return fail(err, errlen, "parser=optimal needs -T1 "
				"(%d threads requested)", threads);
		s->optimal = false;
		s->parser_switched = true;
		s->v[32] = 0;
		s->src[32] = GXZ_SRC_DERIVED;
	}
	if (!s->optimal && s->v[42] != 0) {
		if (NAMED(42))
			return fail(err, errlen, "chain=%u needs parser=optimal",
					s->v[42]);
		s->v[42] = 0;
		s->src[42] = GXZ_SRC_DERIVED;
	}
	// Far seed (BMS superstrings, --small): from k when gxz bms -k
	// gives it (provisional rule). A match that reaches back a gigabyte
	// pays off from about 16 bases (distance about 30 bits, literals
	// about 3.4 bits per base). At k = 31 most repeats are shorter than
	// k (hmicrou_k31: 0.8% of the matched bytes in matches over 32
	// bases), so the seed is k/2 + 1 = 16 bases. At large k a pangenome
	// is a set of diverged copies: ecoli_k63 codes 41% of its bytes as
	// rep0 after a mismatch, new matches are mostly 33...64 bases, and
	// matches of more than k bases occur (repeated k-mers). Rep0 follows
	// a copy once one exact stretch is found, so the seed stops at 20
	// bases, short enough to fit between SNPs. None for k <= 20.
	// Not yet within the --small target (development runs, loaded host,
	// ecoli_k31 prefixes): 100 MB +0.47% superstring member, 0.56x the
	// CPU time; 400 MB +2.06%, 0.21x the CPU time and 1.34 instead of
	// 2.21 GiB. The far-seed archive splits matches of 25...32 bases
	// into 9...24-base pieces (sampling 1/8 misses about 13% of
	// 30-base matches; buckets of 4 evict old positions).
	if (o->data == GXZ_DATA_MS && small && o->kmer > 0 && !GIVEN(48)) {
		const unsigned f = o->kmer / 2 + 1;
		s->v[48] = o->kmer <= 20 ? 0 : f > 20 ? 20 : f < 12 ? 12 : f;
		s->src[48] = GXZ_SRC_DERIVED;
	}
	if (s->v[48] != 0 && (s->v[48] < 12 || s->v[48] > 32))
		return fail(err, errlen, "far-seed=%u: 0 or 12...32 bases",
				s->v[48]);
	if (s->v[49] > 6)
		return fail(err, errlen, "far-sample: at most 64 (log2 at "
				"most 6)");
	if (!s->optimal && s->v[48] != 0) {
		if (NAMED(48))
			return fail(err, errlen, "far-seed=%u needs "
					"parser=optimal", s->v[48]);
		s->v[48] = 0;
		s->src[48] = GXZ_SRC_DERIVED;
	}
	// The far seed replaces the chain of earlier occurrences.
	if (s->v[48] != 0 && s->v[42] != 0 && !GIVEN(42)) {
		s->v[42] = 0;
		s->src[42] = GXZ_SRC_DERIVED;
	}
	for (size_t j = 0; j < N_NAMED; ++j) {
		const unsigned i = tune_named[j].idx;
		if (!s->optimal && NAMED(i) && (i == 35 || i == 38))
			return fail(err, errlen, "%s needs parser=optimal%s",
					tune_named[j].name, s->parser_switched
					? " (-T1)" : "");
	}
	// Text search.
	if (s->v[13] < 4) {
		if (NAMED(13))
			return fail(err, errlen, "text-nice=%u: 4...273",
					s->v[13]);
		s->v[13] = 4;
		s->src[13] = GXZ_SRC_DERIVED;
	}
	// Ranges that the encoder relies on.
	const unsigned ksmask = s->v[34];
	unsigned nsm = 0;
	for (unsigned k = 3; k + 3 <= s->v[33] && k < 16; ++k)
		if (ksmask & (1U << k))
			++nsm;
	if (s->v[33] < 6 || s->v[33] > 14 || nsm + 3 > 10)
		return fail(err, errlen, "seed tables (indices 33, 34): "
				"longest seed 6...14, at most 7 tables of their own");
	if (s->v[35] < 1)
		return fail(err, errlen, "dp-min (index 35): at least 1");
	if (s->v[36] < 8)
		return fail(err, errlen, "index 36 (nice length of the "
				"optimal parse): at least 8");
	if (s->v[0] < 8 || s->v[0] > 16)
		return fail(err, errlen, "seed (index 0): 8...16 bases");
	if (s->v[2] < 16 || s->v[2] > 28)
		return fail(err, errlen, "index 2 (log2 of the index "
				"buckets): 16...28");
	if (s->v[4] + s->v[5] > 4 || s->v[6] > 4)
		return fail(err, errlen, "indices 4, 5, 6 (lc, lp, pb): "
				"lc + lp at most 4, pb at most 4");
	if (s->v[3] < 1)
		return fail(err, errlen, "candidates (index 3): at least 1");
	if (s->v[10] < 2)
		return fail(err, errlen, "index 10 (diagonal acceptance): "
				"at least 2");
	if (s->v[7] < 1 || s->v[7] > 1024)
		return fail(err, errlen, "index 7 (slice size in MiB): "
				"1...1024");
	// History. The wave parser reaches 64 MiB back; the optimal parse
	// reaches further through the nearest-occurrence tables.
	s->hist_auto = s->v[43] == GXZ_DICT_AUTO;
	s->hist_limit = hist_host_limit();
	if (s->hist_limit < GXZ_DICT_SIZE)
		s->hist_limit = GXZ_DICT_SIZE;
	if (!s->hist_auto && s->v[43] < 64) {
		if (NAMED(43))
			return fail(err, errlen, "dict=%uMiB: at least 64MiB in "
					"this version", s->v[43]);
		s->v[43] = 64; // numeric scripts: raised, as before
		s->src[43] = GXZ_SRC_DERIVED;
	}
	const unsigned dict = s->v[43];
	if (!s->optimal) {
		if (!s->hist_auto && dict != 64)
			return fail(err, errlen, "dict=%uMiB: the wave parser "
					"supports 64MiB only", dict);
		s->hist = GXZ_DICT_SIZE;
		s->hist_fixed = true;
	} else if (s->hist_auto) {
		uint64_t h = s->hist_limit;
		if (o->size_hint > 0 && h > o->size_hint)
			h = o->size_hint;
		if (h < GXZ_DICT_SIZE)
			h = GXZ_DICT_SIZE;
		s->hist = h;
		s->hist_fixed = false;
	} else {
		if (dict > GXZ_DICT_MAX_MIB)
			return fail(err, errlen, "dict=%uMiB: at most %uMiB",
					dict, GXZ_DICT_MAX_MIB);
		s->hist = (uint64_t)dict << 20;
		s->hist_fixed = true;
	}
	// Named values in their documented ranges (numeric indices keep
	// the semantics of development scripts and are checked above only
	// as far as the encoder needs).
	for (size_t j = 0; j < N_NAMED; ++j) {
		const unsigned i = tune_named[j].idx;
		if (!NAMED(i) || tune_named[j].kind == K_PARSER
				|| tune_named[j].kind == K_DICT)
			continue;
		const unsigned val = tune_named[j].kind == K_POW2
				? 1U << s->v[i] : s->v[i];
		if (val < tune_named[j].lo || val > tune_named[j].hi)
			return fail(err, errlen, "%s=%u: %u...%u",
				tune_named[j].name, val, tune_named[j].lo,
				tune_named[j].hi);
	}
#undef NAMED
#undef GIVEN
	return true;
}


// Parses a decimal number with an optional unit; *end is set past it.
static bool
parse_u(const char *t, const char **end, unsigned long max, unsigned *out)
{
	if (*t < '0' || *t > '9')
		return false;
	errno = 0;
	char *e;
	const unsigned long v = strtoul(t, &e, 10);
	if (errno != 0 || v > max)
		return false;
	*out = (unsigned)v;
	*end = e;
	return true;
}


bool
gxz_tune_parse(gxz_opts *o, const char *arg, char *err, size_t errlen)
{
	const char *t = arg;
	if (*t == '\0')
		return fail(err, errlen, "--tune: empty");
	while (*t != '\0') {
		const char *item = t;
		size_t ilen = strcspn(t, ",");
		char buf[64];
		if (ilen == 0 || ilen >= sizeof(buf))
			return fail(err, errlen, "--tune: malformed item in "
					"'%s'", arg);
		memcpy(buf, item, ilen);
		buf[ilen] = '\0';
		t = item + ilen;
		if (*t == ',') {
			++t;
			if (*t == '\0')
				return fail(err, errlen, "--tune: trailing comma "
						"in '%s'", arg);
		}
		const char *end;
		unsigned idx, val;
		if (buf[0] >= '0' && buf[0] <= '9') {
			// IDX:VALUE (development indices)
			if (!parse_u(buf, &end, GXZ_NTUNE - 1, &idx) || *end != ':'
					|| !parse_u(end + 1, &end, INT_MAX - 1, &val)
					|| *end != '\0')
				return fail(err, errlen, "--tune: '%s' is not "
					"IDX:VALUE with IDX below %d", buf, GXZ_NTUNE);
			if (o->tune_kind[idx] == GXZ_TUNE_NAMED)
				return fail(err, errlen, "--tune: index %u is also "
					"given as %s", idx,
					tune_named[named_of(idx)].name);
			o->tune[idx] = (int)val + 1; // a later numeric item wins
			o->tune_kind[idx] = GXZ_TUNE_NUMERIC;
			continue;
		}
		char *eq = strchr(buf, '=');
		if (eq == NULL || eq == buf || eq[1] == '\0')
			return fail(err, errlen, "--tune: '%s' is not NAME=VALUE "
				"(names: gxz --help=tune)", buf);
		*eq = '\0';
		const char *vs = eq + 1;
		size_t j = 0;
		while (j < N_NAMED && strcmp(tune_named[j].name, buf) != 0)
			++j;
		if (j == N_NAMED)
			return fail(err, errlen, "--tune: unknown setting '%s' "
				"(names: gxz --help=tune)", buf);
		idx = tune_named[j].idx;
		if (o->tune_kind[idx] == GXZ_TUNE_NAMED)
			return fail(err, errlen, "--tune: %s is given twice",
					buf);
		if (o->tune_kind[idx] == GXZ_TUNE_NUMERIC)
			return fail(err, errlen, "--tune: %s is also given as "
					"index %u", buf, idx);
		switch (tune_named[j].kind) {
		case K_PARSER:
			if (strcmp(vs, "wave") == 0)
				val = 0;
			else if (strcmp(vs, "optimal") == 0)
				val = 1;
			else
				return fail(err, errlen, "--tune: parser=%s: "
					"wave or optimal", vs);
			break;
		case K_DICT:
			if (strcmp(vs, "auto") == 0) {
				val = GXZ_DICT_AUTO;
				break;
			}
			if (!parse_u(vs, &end, 1U << 20, &val))
				return fail(err, errlen, "--tune: dict=%s: a size "
					"such as 256MiB, or auto", vs);
			if (strcmp(end, "GiB") == 0)
				val *= 1024;
			else if (strcmp(end, "MiB") != 0)
				return fail(err, errlen, "--tune: dict=%s: the "
					"unit is MiB or GiB", vs);
			if (val == 0 || val >= GXZ_DICT_AUTO)
				return fail(err, errlen, "--tune: dict=%s: "
					"64MiB...%uMiB, or auto", vs, GXZ_DICT_MAX_MIB);
			break;
		case K_POW2:
			if (!parse_u(vs, &end, 1U << 30, &val) || *end != '\0'
					|| val == 0 || (val & (val - 1)) != 0)
				return fail(err, errlen, "--tune: %s=%s: a power "
					"of two", buf, vs);
			val = log2u(val);
			break;
		default:
			if (!parse_u(vs, &end, INT_MAX - 1, &val) || *end != '\0')
				return fail(err, errlen, "--tune: %s=%s: a "
					"non-negative integer", buf, vs);
			break;
		}
		o->tune[idx] = (int)val + 1;
		o->tune_kind[idx] = GXZ_TUNE_NAMED;
	}
	return true;
}


static const char *const src_name[] = {
	"default", "preset", "mode", "option", "derived",
};


// Value of a named setting as the user writes it.
static void
named_value(const gxz_settings *s, size_t j, char *out, size_t n)
{
	const unsigned v = s->v[tune_named[j].idx];
	switch (tune_named[j].kind) {
	case K_PARSER:
		snprintf(out, n, "%s", v ? "optimal" : "wave");
		break;
	case K_DICT:
		if (v == GXZ_DICT_AUTO)
			snprintf(out, n, "auto");
		else
			snprintf(out, n, "%uMiB", v);
		break;
	case K_POW2:
		snprintf(out, n, "%u", 1U << v);
		break;
	default:
		snprintf(out, n, "%u", v);
		break;
	}
}


static const char *
preset_name(const gxz_opts *o)
{
	return o->mode == GXZ_MODE_FAST ? "fast"
			: o->mode == GXZ_MODE_SMALL ? "small" : "default";
}


// Settings of the optimal parse: without it they have no effect, and
// giving them by name is refused.
static bool
optimal_only(unsigned idx)
{
	return idx == 35 || idx == 38 || idx == 42;
}


// The complete configuration as one --tune argument: with it, the same
// command reproduces this configuration whatever the defaults of the
// preset and of the data mode are. (With the wave parser the settings of
// the optimal parse are listed by index, which is not refused.)
static void
replay(FILE *f, const gxz_settings *s)
{
	char val[32];
	fputs("--tune=", f);
	for (size_t j = 0; j < N_NAMED; ++j) {
		if (!s->optimal && optimal_only(tune_named[j].idx))
			continue;
		named_value(s, j, val, sizeof(val));
		fprintf(f, "%s%s=%s", j ? "," : "", tune_named[j].name, val);
	}
	for (unsigned i = 0; i < GXZ_NTUNE; ++i) {
		if ((named_of(i) >= 0 && (s->optimal || !optimal_only(i)))
				|| i == 27)
			continue;
		// Automatic sizes stay automatic.
		if ((i == 44 || i == 45) && s->src[i] != GXZ_SRC_USER)
			continue;
		fprintf(f, ",%u:%u", i, s->v[i]);
	}
}


void
gxz_settings_print(FILE *f, const gxz_opts *o, const gxz_settings *s,
		bool json)
{
	const bool ms = o->data == GXZ_DATA_MS;
	const char *cmd = o->raw ? "raw" : ms ? "bms" : "phylo";
	const char *policy = ms ? "superstring" : "phylo";
	const int threads = o->pool_threads > 0 ? o->pool_threads : o->threads;
	char val[32];
	const unsigned long long lim = (unsigned long long)(s->hist_limit >> 20);
	if (json) {
		fprintf(f, "{\n \"gxz\": \"%s\",\n \"command\": \"%s\",\n",
				GXZ_VERSION, cmd);
		if (o->raw)
			fprintf(f, " \"policy\": \"%s\",\n", policy);
		fprintf(f, " \"preset\": \"%s\",\n \"threads\": %d,\n"
			" \"custom\": %s,\n \"settings\": [\n",
			preset_name(o), threads, s->custom ? "true" : "false");
		for (size_t j = 0; j < N_NAMED; ++j) {
			const unsigned i = tune_named[j].idx;
			named_value(s, j, val, sizeof(val));
			const bool num = tune_named[j].kind == K_INT
					|| tune_named[j].kind == K_POW2;
			fprintf(f, "  {\"name\": \"%s\", \"index\": %u, \"value\": "
				"%s%s%s, \"unit\": \"%s\", \"source\": \"%s\", "
				"\"used\": %s},\n",
				tune_named[j].name, i, num ? "" : "\"", val,
				num ? "" : "\"", tune_named[j].unit,
				src_name[s->src[i]],
				!s->optimal && optimal_only(i) ? "false" : "true");
		}
		bool first = true;
		for (unsigned i = 0; i < GXZ_NTUNE; ++i) {
			if (named_of(i) >= 0 || i == 27)
				continue;
			fprintf(f, "%s  {\"index\": %u, \"value\": %u, "
				"\"source\": \"%s\"}", first ? "" : ",\n", i,
				s->v[i], src_name[s->src[i]]);
			first = false;
		}
		fprintf(f, "\n ],\n \"history\": {\"automatic\": %s, ",
				s->hist_fixed ? "false" : "true");
		if (s->hist_fixed)
			fprintf(f, "\"bytes\": %llu, \"encoded_dictionary_bytes\""
				": %llu},\n", (unsigned long long)s->hist,
				(unsigned long long)gxz_dict_encoded(s->hist));
		else
			fprintf(f, "\"rule\": \"input size, at least 64 MiB, at "
				"most %llu MiB on this host\", \"limit_bytes\": "
				"%llu},\n", lim, (unsigned long long)s->hist_limit);
		fputs(" \"replay\": \"", f);
		replay(f, s);
		fputs("\"\n}\n", f);
		return;
	}
	fprintf(f, "gxz %s settings: %s%s%s, preset %s%s, -T%d\n\n", GXZ_VERSION,
			cmd, o->raw ? " --" : "", o->raw ? policy : "",
			preset_name(o), s->custom ? " (custom)" : "", threads);
	fprintf(f, "%-14s %-9s %-10s %-8s %s\n", "setting", "value", "unit",
			"source", "index");
	for (size_t j = 0; j < N_NAMED; ++j) {
		const unsigned i = tune_named[j].idx;
		named_value(s, j, val, sizeof(val));
		fprintf(f, "%-14s %-9s %-10s %-8s %u%s\n", tune_named[j].name,
				val, tune_named[j].unit, src_name[s->src[i]], i,
				!s->optimal && optimal_only(i)
				? "   (not used by the wave parser)" : "");
	}
	fputs("\nhistory:        ", f);
	if (s->hist_fixed)
		fprintf(f, "%llu MiB (dictionary declared in the .xz: %llu "
			"MiB)\n", (unsigned long long)(s->hist >> 20),
			(unsigned long long)(gxz_dict_encoded(s->hist) >> 20));
	else
		fprintf(f, "automatic: the input size, at least 64 MiB, at most "
			"%llu MiB on this host\n", lim);
	fputs("other indices: ", f);
	for (unsigned i = 0; i < GXZ_NTUNE; ++i) {
		if (named_of(i) >= 0 || i == 27)
			continue;
		fprintf(f, " %u=%u%s", i, s->v[i],
				s->src[i] == GXZ_SRC_USER ? "*" : "");
	}
	fputs("\n                (* = given with --tune; 44, 45: 0 = "
			"automatic; meanings: gxz --help=tune)\n", f);
	fputs("replay:         ", f);
	replay(f, s);
	fputc('\n', f);
}


void
gxz_tune_help(FILE *f)
{
	fputs(
"Expert settings of gxz (all commands). The presets --fast, default and\n"
"--small are complete configurations; nothing here is needed for normal\n"
"use, and a run with overrides is no longer covered by the size target of\n"
"its preset.\n"
"\n"
"  --show-settings[=json]  print the configuration that the given command,\n"
"                          preset, -T and --tune options select, with the\n"
"                          source of every value and a --tune line that\n"
"                          reproduces it, and exit (no input is read)\n"
"  --tune=NAME=VALUE[,...] override settings (repeatable; applied after\n"
"                          the preset and the data mode, in any order)\n"
"  --tune=IDX:VALUE[,...]  the same by index (development scripts)\n"
"\n"
"Named settings:\n", f);
	for (size_t j = 0; j < N_NAMED; ++j)
		fprintf(f, "  %-14s %s\n", tune_named[j].name, tune_named[j].help);
	fputs(
"\n"
"Rules: a name is given at most once, and not together with its index;\n"
"parser=optimal needs -T1; dp-min, dp-anchor and chain need\n"
"parser=optimal; with parser=wave the history is 64MiB; dict=auto takes\n"
"what the input needs (at least 64MiB, at most 1500MiB and what a third\n"
"of the memory of the host allows): the choice of a run is printed with\n"
"-v. Invalid values and combinations are refused before any output is\n"
"created.\n"
"\n"
"Defaults (-T1):\n"
"                 phylo                       bms\n"
"                 fast     default  small     fast     default  small\n", f);
	gxz_settings s[6];
	char err[160];
	static const enum gxz_mode modes[3] = {
		GXZ_MODE_FAST, GXZ_MODE_DEFAULT, GXZ_MODE_SMALL,
	};
	for (int d = 0; d < 2; ++d)
		for (int m = 0; m < 3; ++m) {
			gxz_opts o;
			memset(&o, 0, sizeof(o));
			o.threads = 1;
			o.data = d ? GXZ_DATA_MS : GXZ_DATA_PHYLO;
			o.mode = modes[m];
			if (!gxz_settings_resolve(&o, &s[d * 3 + m], err,
					sizeof(err)))
				gxz_die("%s", err);
		}
	for (size_t j = 0; j < N_NAMED; ++j) {
		fprintf(f, "  %-14s", tune_named[j].name);
		for (int c = 0; c < 6; ++c) {
			char val[32];
			named_value(&s[c], j, val, sizeof(val));
			fprintf(f, " %-8s%s", val, c == 2 ? "  " : "");
		}
		fputc('\n', f);
	}
	fputs(
"\n"
"Other indices (IDX:VALUE only; see gxz_tune.c and gxz_genome_open):\n"
"  2 log2 of index buckets, 4/5/6 lc/lp/pb, 7 slice MiB, 8 shortest match,\n"
"  9-11, 15, 16 diagonal following, 12 slices per thread, 19-26, 28-31\n"
"  indexing and probing, 33/34 seed tables, 36 nice length of the optimal\n"
"  parse, 37 insertions inside copies, 39/40 parse moves and text prices,\n"
"  44 slide space MiB, 45 occurrence ring MiB, 46/47 text inheritance.\n", f);
}
