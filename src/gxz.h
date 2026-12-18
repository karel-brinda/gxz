// SPDX-License-Identifier: MIT
//
// gxz (called bxz, "bacterial xz", in Stage 1 from 2026-11-29) - genome
// archiver emitting MiniPhy-style .tar.xz
//
// Shared declarations: input normalization, ustar framing, engines.

#ifndef GXZ_H
#define GXZ_H

#include <stddef.h>
#include <stdint.h>
#include <stdbool.h>
#include <stdio.h>

#if defined(__GNUC__) || defined(__clang__)
#	define GXZ_LIKELY(x) __builtin_expect(!!(x), 1)
#	define GXZ_UNLIKELY(x) __builtin_expect(!!(x), 0)
#	ifdef GXZ_PROFILE
		// Profiling build (-DGXZ_PROFILE): helpers stay out of line, so
		// that a sampling profiler attributes time to them (slower).
#		define GXZ_INLINE static __attribute__((noinline))
#	else
#		define GXZ_INLINE static inline __attribute__((always_inline))
#	endif
#	define GXZ_NOINLINE __attribute__((noinline))
#else
#	define GXZ_LIKELY(x) (x)
#	define GXZ_UNLIKELY(x) (x)
#	define GXZ_INLINE static inline
#	define GXZ_NOINLINE
#endif

#define GXZ_DICT_SIZE (UINT32_C(1) << 26) // 64 MiB, preset -9
#define GXZ_DICT_MAX_MIB 1500U // longest history (MiB): that of the reference BMM
#define GXZ_DICT_AUTO 65535U   // setting 43 (MiB): what the input needs
#define GXZ_NTUNE 50           // indices of encoder settings

#ifndef GXZ_VERSION
#	define GXZ_VERSION "unknown" // set by the build (CMakeLists.txt)
#endif

////////////////////////////////////////////////////////////////////////
// Input: FASTA loading + MiniPhy normalization, ustar headers
////////////////////////////////////////////////////////////////////////

typedef struct {
	uint8_t *buf;
	size_t len;
	size_t cap;
} gxz_buf;

/// Uppercase only ASCII a-z in a sequence. dst may equal src or precede it.
void gxz_copy_upper(uint8_t *dst, const uint8_t *src, size_t n);

/// Normalize FASTA into ">header\nSEQUENCE\n" records: unwrap sequence
/// lines, strip CR, skip blank lines, uppercase ASCII sequence letters,
/// keep header lines verbatim. dst may equal src (in-place) provided the
/// buffer has room for n + 1 bytes; returns SIZE_MAX if in-place output
/// would overtake the input (records with empty sequences), in which case
/// the caller must retry out-of-place with a buffer of 2 * n + 2 bytes.
size_t gxz_normalize(uint8_t *dst, const uint8_t *src, size_t n);

/// Load (raw or gzip) and normalize one genome. Returns 0 on success.
int gxz_load_genome(const char *path, gxz_buf *g);

/// SeqKit v2.14.0 sum -t dna on a normalized FASTA with count records.
/// A leading headerless sequence has no SeqKit fingerprint ("-").
#define GXZ_SEQKIT_SIZE (sizeof("seqkit.v0.1_DLS_k0_") + 32)
void gxz_seqkit_sum(const gxz_buf *g, size_t count, char sum[GXZ_SEQKIT_SIZE]);

/// Ask the kernel to read a file into its cache in the background (no
/// effect where the platform has no such call, or on error). The archiver
/// names the next input files this way, so that reading them later does
/// not wait for the disk; it creates no thread of its own.
void gxz_advise_file(const char *path);

/// Archive member name: [dir/]basename with a trailing ".gz" stripped.
/// For FASTA on "-" use stdin_name verbatim. Returns malloc'd string.
char *gxz_member_name(const char *path, const char *dir, const char *stdin_name);

/// Write the ustar header(s) for a regular file. Returns the number of
/// bytes written (512, or more when a PAX extended header is required).
/// out must have room for 2048 + 2 * strlen(name) bytes.
size_t gxz_tar_header(uint8_t *out, const char *name, uint64_t size);

////////////////////////////////////////////////////////////////////////
// Options
////////////////////////////////////////////////////////////////////////

enum gxz_engine {
	GXZ_ENGINE_GENOME = 0, // domain-specific LZMA2 encoder (default)
	GXZ_ENGINE_STOCK = 1,  // liblzma preset encoder (reference path)
};

enum gxz_mode {
	GXZ_MODE_DEFAULT = 0,
	GXZ_MODE_SMALL = 1,
	GXZ_MODE_FAST = 2,
};

/// Data mode: selects the input adapter (gxz.c, gxz_ms.c) and the encoder
/// policy (the defaults in gxz_genome_open); it changes nothing in the
/// LZMA2 coder or in the .xz serialization.
enum gxz_data {
	GXZ_DATA_PHYLO = 0, // ordered genome collection -> .tar.xz
	GXZ_DATA_MS = 1,    // BMS components (masked superstrings)
};

typedef struct {
	int threads;
	int pool_threads; // threads of the engine's pool (calling thread included)
	enum gxz_mode mode;
	enum gxz_data data;
	enum gxz_engine engine;
	// Raw stream: the archive is one .xz Stream of the bytes given to
	// add_raw, without tar framing (no headers, padding or tar EOF).
	bool raw;
	const char *dir;      // archive directory prefix or NULL
	uint64_t batch_bytes; // 0 = disabled
	int verbose;
	// Optional work for a pool thread while a wave is being processed
	// (the CLI reads the next genomes with it). It runs inside calls
	// into the archive, never at the same time as the caller's own code.
	void (*side_job)(void *ctx);
	void *side_ctx;
	int side_jobs; // how many such jobs a wave may run at once (>= 1)
	// Total number of input bytes if known in advance, else 0 (--small
	// then declares no larger dictionary than the input needs).
	uint64_t size_hint;
	// k of the k-mers of a BMS superstring (gxz bms -k), 0 = not given:
	// sets the far seed of --small (gxz_tune.c).
	unsigned kmer;
	// Explicit overrides of encoder settings (--tune): value + 1, 0 = not
	// given; tune_kind says how each was given. See gxz_tune.c.
	int tune[GXZ_NTUNE];
	uint8_t tune_kind[GXZ_NTUNE];
} gxz_opts;

////////////////////////////////////////////////////////////////////////
// Encoder settings (gxz_tune.c)
////////////////////////////////////////////////////////////////////////

enum { GXZ_TUNE_NUMERIC = 1, GXZ_TUNE_NAMED = 2 };

/// Where the value of a setting comes from (the stages of the resolver).
enum gxz_src {
	GXZ_SRC_DEFAULT = 0, // shared default
	GXZ_SRC_PRESET = 1,  // --fast or --small
	GXZ_SRC_MODE = 2,    // data mode (phylo, bms)
	GXZ_SRC_USER = 3,    // --tune
	GXZ_SRC_DERIVED = 4, // follows from other settings or the thread count
};

/// The resolved configuration of the genome encoder: the value of every
/// index, where it comes from, and what follows for parser and history.
typedef struct {
	unsigned v[GXZ_NTUNE];
	uint8_t src[GXZ_NTUNE]; // enum gxz_src
	bool custom;            // at least one explicit override
	bool optimal;           // parser: optimal parse (false: wave parser)
	bool parser_switched;   // the preset's optimal parse gave way to -T<N>
	bool hist_auto;         // dict=auto
	bool hist_fixed;        // hist does not depend on the input
	uint64_t hist_limit;    // automatic history: upper bound on this host
	uint64_t hist;          // history in bytes (for opts->size_hint if automatic)
} gxz_settings;

/// Resolve the settings of opts (mode, data, threads, --tune, size_hint).
/// Returns false with a message in err if a value or a combination is not
/// supported.
bool gxz_settings_resolve(const gxz_opts *opts, gxz_settings *s, char *err,
		size_t errlen);

/// Parse one --tune argument (NAME=VALUE or IDX:VALUE items, comma
/// separated) into opts. Returns false with a message in err.
bool gxz_tune_parse(gxz_opts *opts, const char *arg, char *err,
		size_t errlen);

/// --show-settings: the resolved configuration, as text or JSON.
void gxz_settings_print(FILE *f, const gxz_opts *opts,
		const gxz_settings *s, bool json);

/// --help=tune.
void gxz_tune_help(FILE *f);

/// Dictionary size that an .xz declares for a history of dict bytes.
uint64_t gxz_dict_encoded(uint64_t dict);

////////////////////////////////////////////////////////////////////////
// Archive writer interface (one .tar.xz per instance)
////////////////////////////////////////////////////////////////////////

typedef struct gxz_archive gxz_archive;

struct gxz_archive {
	/// Append one tar member (header + payload + padding). The payload
	/// buffer is only valid during the call.
	int (*add)(gxz_archive *a, const char *name,
			const uint8_t *data, size_t len);
	/// Raw streams only (opts->raw): append bytes as they are. The
	/// buffer is only valid during the call; any byte values are
	/// allowed, and the bytes may be given in pieces of any size.
	int (*add_raw)(gxz_archive *a, const uint8_t *data, size_t len);
	/// Compressed bytes produced so far, for soft size batching. Called
	/// at genome boundaries with the batch limit: an engine that buffers
	/// input encodes it first when the limit may have been reached, so
	/// that the answer is exact near the limit and a lower bound
	/// otherwise.
	uint64_t (*emitted)(gxz_archive *a, uint64_t limit);
	/// Write tar EOF (not for raw streams), finish the .xz Stream and
	/// free the instance. The output file stays open.
	int (*finish)(gxz_archive *a);
};

////////////////////////////////////////////////////////////////////////
// Output files (gxz_out.c)
////////////////////////////////////////////////////////////////////////

/// Name an input file. Call for every input (lists included) before the
/// first gxz_out_open.
void gxz_input_register(const char *path);

/// Open an output ("-" = stdout). Dies if the path is the same file as a
/// registered input (same device and inode). A regular file is written
/// to a temporary sibling. Only replace an existing file if force is set.
FILE *gxz_out_open(const char *path, bool force);

/// Open a separate Phylo index before writing the first archive.
FILE *gxz_index_open(const char *path, bool force);

/// Close an archive or index and move it to its destination.
void gxz_out_close(FILE *f);

/// Close an output without keeping it (its temporary file is removed).
void gxz_out_discard(FILE *f);

/// Open an archive instance with the engine named in opts (gxz.c).
gxz_archive *gxz_archive_open(FILE *out, const gxz_opts *opts);

////////////////////////////////////////////////////////////////////////
// MS data mode (gxz_ms.c)
////////////////////////////////////////////////////////////////////////

/// Pack BMS components into the BMS archive out_path (ustar of one .xz
/// and up to three .bz2 streams). paths: superstring, mask, joins,
/// abundances; the last two may be NULL. Only the superstring is
/// uppercased. The separate mask and other components stay byte-exact.
/// An existing out_path is replaced only with force (never an input).
int gxz_ms_main(const gxz_opts *opts, const char *const paths[4],
		const char *out_path, bool force);

/// The stream of `bzip2 -9` for a file, written to out by the unmodified
/// libbz2 encoder; with threads > 1 block by block in parallel, with the
/// same bytes (gxz_bz2.c). Returns the number of input bytes; *blocks is
/// the number of blocks spliced by the parallel path (0: one stream).
uint64_t gxz_bz2_stream(FILE *in, const char *in_path, FILE *out,
		int threads, uint64_t *blocks);

/// One file of raw bytes -> one .xz Stream (gxz raw, "-" = stdin/stdout).
int gxz_raw_main(const gxz_opts *opts, const char *in_path,
		const char *out_path, bool force);

gxz_archive *gxz_stock_open(FILE *out, const gxz_opts *opts);
gxz_archive *gxz_genome_open(FILE *out, const gxz_opts *opts);

/// CRC64 of the .xz integrity check (same contract as lzma_crc64);
/// carry-less multiplication on arm64 with PMULL, liblzma otherwise.
uint64_t gxz_crc64(const uint8_t *buf, size_t size, uint64_t crc);

void gxz_die(const char *fmt, ...)
#if defined(__GNUC__) || defined(__clang__)
	__attribute__((format(printf, 1, 2), noreturn))
#endif
	;

#endif
