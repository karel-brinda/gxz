// SPDX-License-Identifier: MIT
//
// gxz (called bxz, "bacterial xz", in Stage 1 from 2026-11-29) - genome
// archiver emitting MiniPhy-style .tar.xz
//
// CLI, genome list handling, batching driver.

#include "gxz.h"

#include <lzma.h>

#include <errno.h>
#include <pthread.h>
#include <stdarg.h>
#include <stdlib.h>
#include <string.h>
#include <sys/stat.h>
#include <unistd.h>


void
gxz_die(const char *fmt, ...)
{
	va_list ap;
	va_start(ap, fmt);
	fputs("gxz: ", stderr);
	vfprintf(stderr, fmt, ap);
	fputc('\n', stderr);
	va_end(ap);
	exit(1);
}


// The command chooses the input adapter. The raw adapter can use either
// encoder policy, independently of how input bytes are read.
static enum { CLI_PHYLO, CLI_BMS, CLI_RAW, CLI_GENERAL } command = CLI_PHYLO;

static void
usage(FILE *f)
{
	if (command == CLI_GENERAL)
		fputs(
"Usage: gxz <command> [options] ...\n"
"\n"
"Domain-specialized XZ encoders: every output decompresses with stock\n"
"xz (and stock bzip2 for the bit vectors of BMS archives).\n"
"\n"
"Commands:\n"
"  phylo   ordered collection of bacterial genomes -> MiniPhy-style .tar.xz\n"
"  bms     components of a BMS (BiGreedy Masked Superstring) archive -> .bms\n"
"  raw     one byte stream -> .xz (Phylo or superstring compression)\n"
"\n"
"Phylo uppercases FASTA sequences. BMS stores the superstring in uppercase\n"
"and the mask exactly. Raw preserves every input byte.\n"
"\n"
"`gxz <command> -h` prints the options of a command. Without a command,\n"
"`gxz [options] [INPUT ...] OUTPUT` is `gxz phylo`.\n"
"`gxz --version` prints the version.\n", f);
	else if (command == CLI_RAW)
		fputs(
"Usage: gxz raw [options] [INPUT] OUTPUT\n"
"\n"
"Compress one byte stream to .xz. No FASTA processing, case conversion,\n"
"gzip decoding or tar framing. Decode with xz -dc.\n"
"With no INPUT, read stdin. Use - as INPUT for stdin or OUTPUT for stdout.\n"
"\n"
"      --phylo         use the Phylo encoder policy (default)\n"
"      --superstring   use the BMS superstring encoder policy\n"
"      --fast          maximum throughput\n"
"      --small         smallest archive\n"
"  -T, --threads=N     compute threads (default 1, 0 = half of the cores)\n"
"                      --superstring needs --fast for multiple threads\n"
"  -f, --force         replace an existing output, never the input\n"
"      --stock         use the unmodified liblzma preset 9 encoder\n"
"  -v, --verbose       print statistics to stderr\n"
"  -h, --help          this help\n"
"      --help=tune     expert settings (--tune, --show-settings)\n", f);
	else if (command == CLI_BMS)
		fputs(
"Usage: gxz bms [options] <superstring> <mask> <output.bms>\n"
"\n"
"Pack the components of one k-mer set, as written by `kmercamel bms` or\n"
"`kmercamel ms2mssep`, into a BMS archive: a tar of independently\n"
"compressed members, named after the input files, that stock tar, xz and\n"
"bzip2 can unpack.\n"
"\n"
"  <superstring>         one DNA sequence line   -> .xz  (gxz encoder)\n"
"  <mask>                one line of 0/1         -> .bz2 (bzip2 -9)\n"
"  -j, --joins=FILE      unitig joins, 0/1       -> .bz2 (bzip2 -9)\n"
"  -a, --abundances=FILE one number per unitig   -> .bz2 (bzip2 -9)\n"
"  -k, --kmer=K          k of the k-mers (optional): sets the long-distance\n"
"                        seed of --small from k (see --help=tune, far-seed)\n"
"\n"
"GXZ stores every nucleotide in order, in uppercase. The separate 0/1\n"
"mask is preserved byte for byte, as are joins and abundances. Split\n"
"case-encoded input with kmercamel ms2mssep before changing case.\n"
"\n"
"Mask and joins must be digits 0 and 1, one per position of the\n"
"superstring (a final line feed is optional and not counted), and there\n"
"must be as many abundances as the mask and the joins encode unitigs.\n"
"\n"
"Effort preset of the superstring encoder (at most one; none = default):\n"
"      --fast          maximum throughput\n"
"      --small         smallest archive\n"
"\n"
"  -T, --threads=N     compute threads of the superstring encoder (default 1;\n"
"                      0 = half of the cores; N > 1 with --fast only)\n"
"  -d, --dir=DIR       directory prefix of archive members (--prefix)\n"
"  -f, --force         replace an existing archive, never an input file\n"
"      --stock         superstring with the unmodified liblzma -9 encoder\n"
"  -v, --verbose       print sizes and times per component to stderr\n"
"  -h, --help          this help\n"
"      --help=tune     expert settings (--tune, --show-settings)\n", f);
	else
		fputs(
"Usage: gxz phylo [options] [INPUT ...] OUTPUT\n"
"\n"
"INPUTs are FASTA files, or lists of paths with -l, in supplied order.\n"
"With no INPUT, read stdin. Use - as INPUT for stdin or OUTPUT for stdout.\n"
"\n"
"Archive phylogenetically ordered bacterial genome FASTA files (raw or\n"
".gz) as a MiniPhy-style .tar.xz (ustar, LZMA2, CRC64) readable with\n"
"stock xz and tar. Uppercase and lowercase bases are equivalent. GXZ\n"
"writes each sequence on one uppercase line and preserves header case.\n"
"\n"
"Effort preset (at most one; none = default effort):\n"
"      --fast          maximum throughput\n"
"      --small         smallest archive\n"
"\n"
"  -T, --threads=N     compute threads (default 1; 0 = half of the cores)\n"
"  -d, --dir=DIR       directory prefix of archive members (--prefix)\n"
"      --batch-size=S  soft compressed size per archive in MB\n"
"                      writes <prefix>__NNNN.tar.xz (no stdout)\n"
"  -l, --list          read one genome path per line from each input\n"
"      --index=FILE    TSV of member sizes, counts, lengths, CRC64 and SeqKit sums\n"
"      --name=NAME     member name for FASTA on stdin (default stdin.fa)\n"
"  -f, --force         replace existing archives, never input files\n"
"      --stock         use the unmodified liblzma -9 encoder\n"
"  -v, --verbose       print statistics to stderr\n"
"  -h, --help          this help\n"
"      --help=tune     expert settings (--tune, --show-settings)\n", f);
}


typedef struct {
	char **v;
	size_t n;
	size_t cap;
} strvec;


static void
strvec_push(strvec *sv, const char *s, size_t len)
{
	if (sv->n == sv->cap) {
		sv->cap = sv->cap ? sv->cap * 2 : 256;
		sv->v = realloc(sv->v, sv->cap * sizeof(char *));
		if (sv->v == NULL)
			gxz_die("out of memory");
	}
	char *c = malloc(len + 1);
	if (c == NULL)
		gxz_die("out of memory");
	memcpy(c, s, len);
	c[len] = '\0';
	sv->v[sv->n++] = c;
}


static void
strvec_free(strvec *sv)
{
	for (size_t i = 0; i < sv->n; ++i)
		free(sv->v[i]);
	free(sv->v);
	sv->v = NULL;
	sv->n = 0;
	sv->cap = 0;
}


static void
read_list(const char *path, strvec *sv)
{
	FILE *f = strcmp(path, "-") == 0 ? stdin : fopen(path, "rb");
	if (f == NULL)
		gxz_die("%s: %s", path, strerror(errno));

	size_t cap = 1 << 16;
	size_t n = 0;
	char *buf = malloc(cap);
	if (buf == NULL)
		gxz_die("out of memory");
	for (;;) {
		if (n == cap) {
			cap *= 2;
			buf = realloc(buf, cap);
			if (buf == NULL)
				gxz_die("out of memory");
		}
		const size_t r = fread(buf + n, 1, cap - n, f);
		if (r == 0)
			break;
		n += r;
	}
	if (ferror(f))
		gxz_die("%s: read error", path);
	if (f != stdin)
		fclose(f);

	size_t i = 0;
	while (i < n) {
		size_t j = i;
		while (j < n && buf[j] != '\n')
			++j;
		size_t e = j;
		while (e > i && (buf[e - 1] == '\r' || buf[e - 1] == ' '
				|| buf[e - 1] == '\t'))
			--e;
		size_t b = i;
		while (b < e && (buf[b] == ' ' || buf[b] == '\t'))
			++b;
		if (e > b) {
			if (memchr(buf + b, 0, e - b) != NULL)
				gxz_die("%s: NUL in genome path", path);
			if (e - b == 1 && buf[b] == '-')
				gxz_die("%s: expected a file path in the list, "
						"got '-'", path);
			strvec_push(sv, buf + b, e - b);
		}
		i = j + 1;
	}
	free(buf);
}


static uint64_t
parse_size_mb(const char *s)
{
	char *end;
	errno = 0;
	const double v = strtod(s, &end);
	if (end == s || errno != 0 || v < 0)
		gxz_die("invalid size: %s", s);
	double mul = 1e6;
	if (*end != '\0') {
		switch (*end) {
		case 'k': case 'K': mul = 1e3; break;
		case 'm': case 'M': mul = 1e6; break;
		case 'g': case 'G': mul = 1e9; break;
		case 'b': case 'B': mul = 1; break;
		default: gxz_die("invalid size suffix: %s", s);
		}
		++end;
		// Accept "MB", "MiB"-style tails loosely (decimal semantics).
		while (*end == 'i' || *end == 'b' || *end == 'B')
			++end;
		if (*end != '\0')
			gxz_die("invalid size: %s", s);
	}
	const double b = v * mul;
	if (b >= 1.8e19)
		gxz_die("size too large: %s", s);
	return (uint64_t)(b + 0.5);
}


/// Thread count: decimal digits only (0 = automatic), at most 64.
static int
parse_threads(const char *s)
{
	if (*s == '\0' || strlen(s) > 4)
		gxz_die("invalid thread count: '%s'", s);
	int v = 0;
	for (const char *c = s; *c != '\0'; ++c) {
		if (*c < '0' || *c > '9')
			gxz_die("invalid thread count: '%s'", s);
		v = v * 10 + (*c - '0');
	}
	return v;
}


/// k of gxz bms -k: decimal, 1...1023.
static unsigned
parse_kmer(const char *s)
{
	if (*s == '\0' || strlen(s) > 4)
		gxz_die("invalid k: '%s'", s);
	unsigned v = 0;
	for (const char *c = s; *c != '\0'; ++c) {
		if (*c < '0' || *c > '9')
			gxz_die("invalid k: '%s'", s);
		v = v * 10 + (unsigned)(*c - '0');
	}
	if (v < 1 || v > 1023)
		gxz_die("invalid k: '%s' (1...1023)", s);
	return v;
}


// Returns the option argument for "-x VAL", "-xVAL", "--long VAL" or
// "--long=VAL"; advances *i when the value is a separate argv element.
static const char *
opt_arg(int argc, char **argv, int *i, const char *inl)
{
	if (inl != NULL)
		return inl;
	if (*i + 1 >= argc)
		gxz_die("option %s requires an argument", argv[*i]);
	return argv[++*i];
}


static bool
long_opt(const char *arg, const char *name, const char **inl)
{
	const size_t n = strlen(name);
	if (strncmp(arg, name, n) != 0)
		return false;
	if (arg[n] == '\0') {
		*inl = NULL;
		return true;
	}
	if (arg[n] == '=') {
		*inl = arg + n + 1;
		return true;
	}
	return false;
}


gxz_archive *
gxz_archive_open(FILE *out, const gxz_opts *opts)
{
#ifdef GXZ_HAVE_GENOME_ENGINE
	if (opts->engine == GXZ_ENGINE_GENOME)
		return gxz_genome_open(out, opts);
#endif
	return gxz_stock_open(out, opts);
}


static char **dup_names;

static int
dup_cmp(const void *a, const void *b)
{
	const size_t ia = *(const size_t *)a;
	const size_t ib = *(const size_t *)b;
	const int c = strcmp(dup_names[ia], dup_names[ib]);
	if (c != 0)
		return c;
	return ia < ib ? -1 : ia > ib;
}


////////////////////////////////////////////////////////////////////////
// Read-ahead loader (-T4 and above): one thread reads, decompresses and
// normalizes the next genomes while the engine works. It takes one of
// the N threads; -T1 never creates it.
////////////////////////////////////////////////////////////////////////

#define ADVISE_AHEAD 24 // files named to the kernel ahead of the -T1 loader
#define LOADER_SLOTS 16
#define LOADER_AHEAD ((size_t)32 << 20) // bytes read ahead per wave

typedef struct {
	char **paths;
	size_t n;
	size_t loaded; // genomes 0 .. loaded - 1 are ready or failed
	size_t taken;  // genomes 0 .. taken - 1 have been consumed
	size_t advised; // genomes 0 .. advised - 1 were named to the kernel
	// Read-ahead jobs of one wave claim genomes under the mutex and load
	// them in parallel; all of them have finished when the wave returns.
	pthread_mutex_t mu;
	size_t wave_bytes; // bytes read ahead since the main loop last ran
	gxz_buf buf[LOADER_SLOTS];
	int status[LOADER_SLOTS];
} loader_t;


/// Load the next genome into its slot (main loop; no read-ahead job is
/// running). The caller checked that a slot is free.
static void
loader_step(loader_t *L)
{
	const size_t k = L->loaded;
	// The kernel reads the files of the following waves meanwhile.
	while (L->advised < L->n && L->advised < k + 1 + 2 * LOADER_SLOTS)
		gxz_advise_file(L->paths[L->advised++]);
	L->status[k % LOADER_SLOTS] = gxz_load_genome(L->paths[k],
			&L->buf[k % LOADER_SLOTS]);
	L->loaded = k + 1;
}


/// Side job of the engine's pool: while a wave is parsed and range
/// coded, one thread reads and normalizes the genomes of the next wave.
/// It only runs while the main loop is inside a call into the archive,
/// so the two never touch the loader at the same time.
static void
loader_side(void *vp)
{
	loader_t *L = vp;
	pthread_mutex_lock(&L->mu);
	// Several of these jobs run at once: each claims the next genome,
	// loads it without the lock, and accounts for it afterwards.
	while (L->loaded < L->n && L->loaded - L->taken < LOADER_SLOTS
			&& L->wave_bytes < LOADER_AHEAD) {
		const size_t k = L->loaded++;
		while (L->advised < L->n
				&& L->advised < k + 1 + 2 * LOADER_SLOTS)
			gxz_advise_file(L->paths[L->advised++]);
		gxz_buf *b = &L->buf[k % LOADER_SLOTS];
		// Count the claim at once (by the size of the previous
		// occupant of the slot or 1 MiB), so that the jobs together
		// stop near the budget.
		const size_t guess = b->len > 0 ? b->len : (size_t)1 << 20;
		L->wave_bytes += guess;
		pthread_mutex_unlock(&L->mu);
		const int st = gxz_load_genome(L->paths[k], b);
		pthread_mutex_lock(&L->mu);
		L->status[k % LOADER_SLOTS] = st;
	}
	pthread_mutex_unlock(&L->mu);
}


static const char *
archive_basename(const char *path)
{
	const char *slash = strrchr(path, '/');
	return slash == NULL ? path : slash + 1;
}


static void
check_index_field(const char *name)
{
	if (strpbrk(name, "\t\r\n") != NULL)
		gxz_die("--index: tabs and line breaks in names cannot be "
				"represented in TSV");
}


// Count the records of the normalized member while its buffer is still
// owned by the caller. A header can have an empty sequence. A leading
// sequence without a header is a single additional record.
static void
index_member(FILE *f, const char *path, const char *member, const gxz_buf *g)
{
	size_t count = 0;
	size_t length = 0;
	const uint8_t *p = g->buf;
	const uint8_t *end = p + g->len;
	while (p < end) {
		const uint8_t *nl = memchr(p, '\n', (size_t)(end - p));
		if (nl == NULL)
			nl = end;
		if (*p == '>') {
			++count;
		} else {
			if (p == g->buf)
				++count;
			for (const uint8_t *q = p; q < nl; ++q)
				length += *q != ' ' && (*q < '\t' || *q > '\r');
		}
		p = nl == end ? end : nl + 1;
	}
	char seqkit[GXZ_SEQKIT_SIZE];
	gxz_seqkit_sum(g, count, seqkit);
	const uint64_t crc = gxz_crc64(g->buf, g->len, 0);
	if (fprintf(f, "%s\t%s\t%zu\t%zu\t%zu\t%016llx\t%s\n",
			archive_basename(path), member, g->len, count, length,
			(unsigned long long)crc, seqkit) < 0)
		gxz_die("cannot write Phylo index: %s", strerror(errno));
}


int
main(int argc, char **argv)
{
	gxz_opts opts;
	memset(&opts, 0, sizeof(opts));
	opts.threads = 1;
#ifdef GXZ_HAVE_GENOME_ENGINE
	opts.engine = GXZ_ENGINE_GENOME;
#else
	opts.engine = GXZ_ENGINE_STOCK;
#endif

	strvec inputs = { NULL, 0, 0 };
	strvec pos = { NULL, 0, 0 };
	const char *stdin_name = NULL;
	const char *index_path = NULL;
	bool lists = false;
	bool policy_set = false;
	bool force = false;
	bool no_more_opts = false;
	bool have_tune = false;
	bool show_settings = false;
	bool show_json = false;
	const char *ms_paths[4] = { NULL, NULL, NULL, NULL };

	// Command: the first argument. Without one the arguments are those
	// of `gxz phylo`.
	int first = 1;
	opts.data = GXZ_DATA_PHYLO;
	if (argc > 1 && strcmp(argv[1], "phylo") == 0) {
		first = 2;
	} else if (argc > 1 && strcmp(argv[1], "raw") == 0) {
		command = CLI_RAW;
		opts.raw = true;
		first = 2;
	} else if (argc > 1 && strcmp(argv[1], "bms") == 0) {
		command = CLI_BMS;
		opts.data = GXZ_DATA_MS;
		first = 2;
	} else if (argc < 2 || strcmp(argv[1], "-h") == 0
			|| strcmp(argv[1], "--help") == 0) {
		command = CLI_GENERAL;
		usage(argc < 2 ? stderr : stdout);
		return argc < 2 ? 2 : 0;
	} else if (argc > 1 && (strcmp(argv[1], "-V") == 0
			|| strcmp(argv[1], "--version") == 0)) {
		printf("gxz %s (liblzma %s)\n", GXZ_VERSION,
				lzma_version_string());
		return 0;
	}

	for (int i = first; i < argc; ++i) {
		const char *a = argv[i];
		const char *inl = NULL;

		if (no_more_opts || a[0] != '-' || a[1] == '\0') {
			strvec_push(&pos, a, strlen(a));
			continue;
		}

		if (a[1] == '-') {
			if (a[2] == '\0') {
				no_more_opts = true;
			} else if (long_opt(a, "--threads", &inl)) {
				opts.threads = parse_threads(
						opt_arg(argc, argv, &i, inl));
			} else if (long_opt(a, "--dir", &inl)
					|| long_opt(a, "--prefix", &inl)) {
				opts.dir = opt_arg(argc, argv, &i, inl);
			} else if (long_opt(a, "--batch-size", &inl)
					|| long_opt(a, "--max-size", &inl)) {
				if (command != CLI_PHYLO)
					gxz_die("--batch-size requires gxz phylo");
				opts.batch_bytes = parse_size_mb(
						opt_arg(argc, argv, &i, inl));
			} else if (strcmp(a, "--small") == 0) {
				if (opts.mode == GXZ_MODE_FAST)
					gxz_die("--fast and --small are mutually "
							"exclusive");
				opts.mode = GXZ_MODE_SMALL;
			} else if (strcmp(a, "--fast") == 0) {
				if (opts.mode == GXZ_MODE_SMALL)
					gxz_die("--fast and --small are mutually "
							"exclusive");
				opts.mode = GXZ_MODE_FAST;
			} else if (command == CLI_BMS
					&& long_opt(a, "--joins", &inl)) {
				ms_paths[2] = opt_arg(argc, argv, &i, inl);
			} else if (command == CLI_BMS
					&& long_opt(a, "--abundances", &inl)) {
				ms_paths[3] = opt_arg(argc, argv, &i, inl);
			} else if (command == CLI_BMS
					&& long_opt(a, "--kmer", &inl)) {
				opts.kmer = parse_kmer(opt_arg(argc, argv, &i, inl));
			} else if (strcmp(a, "--list") == 0) {
				lists = true;
			} else if (strcmp(a, "--force") == 0) {
				force = true;
			} else if (long_opt(a, "--index", &inl)) {
				if (command != CLI_PHYLO || index_path != NULL)
					gxz_die("--index is allowed once with gxz phylo");
				index_path = opt_arg(argc, argv, &i, inl);
			} else if (long_opt(a, "--name", &inl)) {
				stdin_name = opt_arg(argc, argv, &i, inl);
			} else if (command == CLI_RAW && (strcmp(a, "--phylo") == 0
					|| strcmp(a, "--superstring") == 0)) {
				const enum gxz_data policy = strcmp(a, "--phylo") == 0
						? GXZ_DATA_PHYLO : GXZ_DATA_MS;
				if (policy_set && policy != opts.data)
					gxz_die("--phylo and --superstring are "
							"mutually exclusive");
				opts.data = policy;
				policy_set = true;
			} else if (strcmp(a, "--raw") == 0) {
				gxz_die("use 'gxz raw%s' instead of --raw",
						command == CLI_BMS ? " --superstring" : "");
			} else if (strcmp(a, "--stock") == 0) {
				opts.engine = GXZ_ENGINE_STOCK;
			} else if (strcmp(a, "--verbose") == 0) {
				++opts.verbose;
			} else if (long_opt(a, "--tune", &inl)) {
				// --tune=NAME=VALUE[,...] or IDX:VALUE[,...]
				char err[256];
				if (!gxz_tune_parse(&opts, opt_arg(argc, argv, &i, inl),
						err, sizeof(err)))
					gxz_die("%s", err);
				have_tune = true;
			} else if (long_opt(a, "--show-settings", &inl)) {
				show_settings = true;
				if (inl != NULL && strcmp(inl, "json") == 0)
					show_json = true;
				else if (inl != NULL && strcmp(inl, "text") != 0)
					gxz_die("--show-settings=%s: text or json", inl);
			} else if (long_opt(a, "--help", &inl)) {
				if (inl == NULL) {
					usage(stdout);
				} else if (strcmp(inl, "tune") == 0) {
					gxz_tune_help(stdout);
				} else {
					gxz_die("--help=%s: unknown topic (try "
							"--help=tune)", inl);
				}
				return 0;
			} else {
				gxz_die("unknown option: %s (try --help)", a);
			}
			continue;
		}

		// Short options (possibly clustered: -lv, -T4, -dDIR).
		for (const char *c = a + 1; *c != '\0'; ++c) {
			if (*c == 'v') {
				++opts.verbose;
			} else if (*c == 'h') {
				usage(stdout);
				return 0;
			} else if (command == CLI_BMS && *c == 'k') {
				opts.kmer = parse_kmer(opt_arg(argc, argv, &i,
						c[1] != '\0' ? c + 1 : NULL));
				break;
			} else if (command == CLI_BMS
					&& (*c == 'j' || *c == 'a')) {
				ms_paths[*c == 'j' ? 2 : 3] = opt_arg(argc, argv,
						&i, c[1] != '\0' ? c + 1 : NULL);
				break;
			} else if (*c == 'l') {
				lists = true;
			} else if (*c == 'f') {
				force = true;
			} else if (*c == 'T' || *c == 'd') {
				const char *val = opt_arg(argc, argv, &i,
						c[1] != '\0' ? c + 1 : NULL);
				if (*c == 'T')
					opts.threads = parse_threads(val);
				else
					opts.dir = val;
				break;
			} else {
				gxz_die("unknown option: -%c (try --help)", *c);
			}
		}
	}

	if (command != CLI_PHYLO && (lists || stdin_name != NULL))
		gxz_die("--list and --name require gxz phylo");
	if (command == CLI_RAW && opts.dir != NULL)
		gxz_die("gxz raw does not take a directory prefix");

	if (opts.threads < 0)
		gxz_die("invalid thread count");
	if (opts.threads == 0) {
		// Auto-detect: half of the logical cores (never all of them).
		const long nc = sysconf(_SC_NPROCESSORS_ONLN);
		opts.threads = nc > 1 ? (int)(nc / 2) : 1;
	}
	if (opts.threads > 64)
		opts.threads = 64;

	if (opts.data == GXZ_DATA_MS) {
		// The optimal parse of the default and --small presets is
		// serial; only --fast has a parser for waves of several slices.
		if (opts.threads != 1 && opts.mode != GXZ_MODE_FAST
				&& opts.engine == GXZ_ENGINE_GENOME)
			gxz_die("%s: multiple threads require --fast",
					opts.raw ? "raw --superstring" : "bms");
	}
	// The settings are resolved once here, so that an unsupported value
	// or combination is refused before any output is created;
	// --show-settings prints them and ends (no input is needed).
	if (opts.engine != GXZ_ENGINE_GENOME) {
		if (have_tune || show_settings)
			gxz_die("--tune and --show-settings belong to the gxz "
					"encoder: not available with --stock");
	} else {
		gxz_settings st;
		char err[256];
		if (!gxz_settings_resolve(&opts, &st, err, sizeof(err)))
			gxz_die("%s", err);
		if (show_settings) {
			gxz_settings_print(stdout, &opts, &st, show_json);
			return 0;
		}
	}

	if (command == CLI_RAW) {
		if (pos.n < 1 || pos.n > 2) {
			usage(stderr);
			return 2;
		}
		const char *in = pos.n == 1 ? "-" : pos.v[0];
		const int ret = gxz_raw_main(&opts, in, pos.v[pos.n - 1], force);
		strvec_free(&pos);
		return ret;
	}

	if (command == CLI_BMS) {
		if (pos.n != 3) {
			usage(stderr);
			return 2;
		}
		opts.pool_threads = opts.threads;
		if (opts.dir != NULL && opts.dir[0] == '\0')
			opts.dir = NULL;
		ms_paths[0] = pos.v[0];
		ms_paths[1] = pos.v[1];
		const int ms_ret = gxz_ms_main(&opts, ms_paths, pos.v[2], force);
		strvec_free(&pos);
		return ms_ret;
	}

	if (pos.n == 0) {
		usage(stderr);
		return 2;
	}
	const char *out_path = pos.v[pos.n - 1];
	if (opts.batch_bytes > 0 && strcmp(out_path, "-") == 0)
		gxz_die("--batch-size cannot write to stdout");

	// Only the last positional argument is the output. An omitted
	// input is equivalent to one explicit "-" in either input mode.
	const size_t nsrc = pos.n - 1;
	bool have_stdin = nsrc == 0;
	for (size_t i = 0; i < nsrc; ++i) {
		if (strcmp(pos.v[i], "-") == 0) {
			if (have_stdin)
				gxz_die("stdin may only be read once");
			have_stdin = true;
		}
	}
	if (stdin_name != NULL) {
		if (lists || !have_stdin)
			gxz_die("--name requires FASTA input on stdin");
		if (*stdin_name == '\0' || strpbrk(stdin_name, "/\\\r\n") != NULL
				|| strcmp(stdin_name, ".") == 0
				|| strcmp(stdin_name, "..") == 0)
			gxz_die("--name expects a single file name");
	} else {
		stdin_name = "stdin.fa";
	}

	for (size_t i = 0; i < (nsrc ? nsrc : 1); ++i) {
		const char *src = nsrc ? pos.v[i] : "-";
		if (lists) {
			gxz_input_register(src);
			read_list(src, &inputs);
		} else {
			strvec_push(&inputs, src, strlen(src));
		}
	}

	if (opts.dir != NULL && opts.dir[0] == '\0')
		opts.dir = NULL;

	for (size_t k = 0; k < inputs.n; ++k)
		gxz_input_register(inputs.v[k]);

	// Upper bound of the tar stream, so that --small declares no larger
	// dictionary than the input can use: file sizes (eight times the
	// size for names ending in .gz) plus headers. A wrong guess only
	// changes how far back matches reach, never what is decoded.
	{
		uint64_t hint = 1024;
		for (size_t k = 0; k < inputs.n; ++k) {
			struct stat st;
			const size_t nl = strlen(inputs.v[k]);
			if (strcmp(inputs.v[k], "-") == 0
					|| stat(inputs.v[k], &st) != 0 || st.st_size < 0) {
				hint = 0; // unknown: the loader reports it
				break;
			}
			const bool gz = nl > 3
					&& strcmp(inputs.v[k] + nl - 3, ".gz") == 0;
			hint += (uint64_t)st.st_size * (gz ? 8 : 1) + 2048;
		}
		opts.size_hint = hint;
	}

	// Two inputs must not map to the same archive member (the batch
	// number is not part of the comparison: order is global). Checked
	// before any output is created.
	{
		char **names = malloc((inputs.n + 1) * sizeof(char *));
		size_t *order = malloc((inputs.n + 1) * sizeof(size_t));
		if (names == NULL || order == NULL)
			gxz_die("out of memory");
		for (size_t k = 0; k < inputs.n; ++k) {
			names[k] = gxz_member_name(inputs.v[k], NULL, stdin_name);
			if (index_path != NULL)
				check_index_field(names[k]);
			order[k] = k;
		}
		dup_names = names;
		qsort(order, inputs.n, sizeof(size_t), &dup_cmp);
		for (size_t k = 1; k < inputs.n; ++k)
			if (strcmp(names[order[k - 1]], names[order[k]]) == 0)
				gxz_die("inputs '%s' and '%s' map to the same "
					"archive member '%s'",
					inputs.v[order[k - 1]], inputs.v[order[k]],
					names[order[k]]);
		for (size_t k = 0; k < inputs.n; ++k)
			free(names[k]);
		free(names);
		free(order);
	}

	const bool batching = opts.batch_bytes > 0;
	char *prefix = NULL;
	char *dir_base = NULL;
	if (batching) {
		size_t plen = strlen(out_path);
		if (plen >= 7 && strcmp(out_path + plen - 7, ".tar.xz") == 0)
			plen -= 7;
		prefix = malloc(plen + 32);
		if (prefix == NULL)
			gxz_die("out of memory");
		memcpy(prefix, out_path, plen);
		prefix[plen] = '\0';
		if (opts.dir != NULL) {
			size_t dlen = strlen(opts.dir);
			while (dlen > 0 && opts.dir[dlen - 1] == '/')
				--dlen;
			dir_base = malloc(dlen + 1);
			if (dir_base == NULL)
				gxz_die("out of memory");
			memcpy(dir_base, opts.dir, dlen);
			dir_base[dlen] = '\0';
		}
	}

	FILE *index_out = NULL;
	if (index_path != NULL) {
		check_index_field(archive_basename(out_path));
		if (opts.dir != NULL)
			check_index_field(opts.dir);
		index_out = gxz_index_open(index_path, force);
		if (fputs("archive\tmember\tuncompressed_bytes\tsequence_count"
				"\ttotal_sequence_length\tmember_crc64\tseqkit_sum\n", index_out) == EOF)
			gxz_die("%s: write error: %s", index_path, strerror(errno));
	}

	gxz_buf g = { NULL, 0, 0 };

	// Thread budget: with four or more threads one of them reads ahead.
	// Thread budget: all N threads belong to the engine's pool; with two
	// or more of them, reading ahead is a job of that pool (one of the
	// jobs of every wave), not a thread of its own.
	const bool use_loader = opts.threads >= 2 && inputs.n > 1;
	opts.pool_threads = opts.threads;
	loader_t *L = NULL;
	if (use_loader) {
		L = calloc(1, sizeof(*L));
		if (L == NULL)
			gxz_die("out of memory");
		L->paths = inputs.v;
		L->n = inputs.n;
		pthread_mutex_init(&L->mu, NULL);
		opts.side_job = &loader_side;
		opts.side_ctx = L;
		// Two read-ahead jobs per wave from four threads on (one job
		// reads and normalizes about 2.7 GB/s, less than four threads
		// parse on clonal collections).
		opts.side_jobs = opts.threads >= 4 ? 2 : 1;
	}
	gxz_archive *ar = NULL;
	FILE *out = NULL;
	size_t advised = 0;
	unsigned batch_no = 0;
	char *batch_dir = NULL;
	char *batch_path = NULL;
	int ret = 0;

	for (size_t k = 0; k <= inputs.n; ++k) {
		// Close the active batch at a genome boundary once the soft
		// limit is reached (or at the end of the input).
		if (ar != NULL && (k == inputs.n
				|| (batching && ar->emitted(ar, opts.batch_bytes)
					>= opts.batch_bytes))) {
			if (index_out != NULL && fflush(index_out) != 0)
				gxz_die("%s: write error: %s", index_path, strerror(errno));
			if (ar->finish(ar) != 0)
				gxz_die("write error");
			ar = NULL;
			gxz_out_close(out);
			out = NULL;
		}

		if (ar == NULL && (k < inputs.n || batch_no == 0)) {
			++batch_no;
			if (batching) {
				free(batch_path);
				const size_t plen = strlen(prefix);
				batch_path = malloc(plen + 32);
				if (batch_path == NULL)
					gxz_die("out of memory");
				snprintf(batch_path, plen + 32, "%s__%04u.tar.xz",
						prefix, batch_no);
				out = gxz_out_open(batch_path, force);
				if (dir_base != NULL) {
					free(batch_dir);
					const size_t dlen = strlen(dir_base);
					batch_dir = malloc(dlen + 32);
					if (batch_dir == NULL)
						gxz_die("out of memory");
					snprintf(batch_dir, dlen + 32, "%s__%04u",
							dir_base, batch_no);
				}
			} else {
				out = gxz_out_open(out_path, force);
			}
			ar = gxz_archive_open(out, &opts);
			if (ar == NULL)
				gxz_die("cannot initialize encoder");
		}

		if (k == inputs.n) {
			if (ar != NULL) {
				// Empty input list: emit an empty archive.
				if (ar->finish(ar) != 0)
					gxz_die("write error");
				ar = NULL;
				gxz_out_close(out);
				out = NULL;
			}
			break;
		}

		const gxz_buf *gp = &g;
		if (L != NULL) {
			// Slots below k are free; genome k is loaded here if
			// the pool has not read that far ahead.
			L->taken = k;
			L->wave_bytes = 0;
			while (L->loaded <= k)
				loader_step(L);
			if (L->status[k % LOADER_SLOTS] != 0) {
				ret = 1;
				break;
			}
			gp = &L->buf[k % LOADER_SLOTS];
		} else {
			// -T1: no read-ahead of our own; name the next files to
			// the kernel so that their reads do not wait for the
			// disk.
			while (advised < inputs.n && advised < k + 1 + ADVISE_AHEAD)
				gxz_advise_file(inputs.v[advised++]);
			if (gxz_load_genome(inputs.v[k], &g) != 0) {
				ret = 1;
				break;
			}
		}
		char *name = gxz_member_name(inputs.v[k],
				batching ? batch_dir : opts.dir, stdin_name);
		if (index_out != NULL)
			index_member(index_out, batching ? batch_path : out_path,
					name, gp);
		if (ar->add(ar, name, gp->buf, gp->len) != 0)
			gxz_die("write error");
		free(name);
	}

	if (L != NULL) {
		for (int i = 0; i < LOADER_SLOTS; ++i)
			free(L->buf[i].buf);
		pthread_mutex_destroy(&L->mu);
		free(L);
	}

	if (ret != 0) {
		// Do not leave a truncated archive behind (an archive that
		// was there before stays as it was).
		gxz_out_discard(out);
		gxz_out_discard(index_out);
		return ret;
	}

	// Publish only after every archive has been closed successfully.
	if (index_out != NULL)
		gxz_out_close(index_out);

	// Nothing stays allocated after a successful run (leak checkers then
	// report only real leaks; an error exit frees nothing).
	free(g.buf);
	free(prefix);
	free(dir_base);
	free(batch_dir);
	free(batch_path);
	strvec_free(&inputs);
	strvec_free(&pos);
	return 0;
}
