// SPDX-License-Identifier: MIT
//
// gxz - output files that cannot destroy an input.
//
// Every input path is registered before the first output is opened. An
// output that is the same file as an input (same device and inode: the
// same path spelled differently, a symbolic link or a hard link) is
// refused before anything is truncated. A regular-file output is written
// to a temporary file next to its destination and published after a
// successful close, so that an existing file is replaced only by a
// complete archive; the temporary file is removed when the program stops
// for any reason before that. A destination that is a symbolic link is
// resolved first, so the same holds for its target. If the temporary file
// cannot be created the run fails; nothing is ever written in place over
// a regular file.

#include "gxz.h"

#include <errno.h>
#include <fcntl.h>
#include <stdlib.h>
#include <string.h>
#include <sys/stat.h>
#include <unistd.h>

typedef struct {
	dev_t dev;
	ino_t ino;
	char *path;
} in_id;

static in_id *ins;
static size_t nins, ins_cap;

// A Phylo index stays open across all of the archives it describes.
typedef struct {
	FILE *file;
	char *dest;
	char *tmp; // NULL for devices and FIFOs
	bool force;
} output;

static output archive, index_file;
static bool cleanup_set;


static void
out_cleanup(void)
{
	if (archive.tmp != NULL)
		unlink(archive.tmp);
	if (index_file.tmp != NULL)
		unlink(index_file.tmp);
}


void
gxz_input_register(const char *path)
{
	struct stat st;
	if (strcmp(path, "-") == 0) {
		// Standard input redirected from a regular file counts.
		if (fstat(STDIN_FILENO, &st) != 0 || !S_ISREG(st.st_mode))
			return;
		path = "(standard input)";
	} else if (stat(path, &st) != 0) {
		return; // missing: reported when it is opened
	}
	if (nins == ins_cap) {
		ins_cap = ins_cap * 2 + 64;
		ins = realloc(ins, ins_cap * sizeof(in_id));
		if (ins == NULL)
			gxz_die("out of memory");
	}
	ins[nins].dev = st.st_dev;
	ins[nins].ino = st.st_ino;
	ins[nins].path = strdup(path);
	if (ins[nins].path == NULL)
		gxz_die("out of memory");
	++nins;
}


static FILE *
open_output(output *o, const char *path, bool force)
{
	if (o->file != NULL)
		gxz_die("internal error: two outputs open");
	struct stat st;
	if (strcmp(path, "-") == 0) {
		// Redirection can make stdout the same regular file as the
		// index. Even --force must not replace the resulting archive.
		struct stat idx;
		if (index_file.file != NULL && fstat(STDOUT_FILENO, &st) == 0
				&& stat(index_file.dest, &idx) == 0
				&& st.st_dev == idx.st_dev && st.st_ino == idx.st_ino)
			gxz_die("the index and archive cannot share stdout");
		return stdout;
	}

	const bool exists = stat(path, &st) == 0;
	if (exists) {
		if (o == &index_file && !S_ISREG(st.st_mode))
			gxz_die("%s: --index requires a regular file", path);
		for (size_t i = 0; i < nins; ++i)
			if (ins[i].dev == st.st_dev && ins[i].ino == st.st_ino)
				gxz_die("%s: the output is the input file %s; "
					"nothing was written", path, ins[i].path);
		if (S_ISDIR(st.st_mode))
			gxz_die("%s: is a directory", path);
		if (!force && S_ISREG(st.st_mode))
			gxz_die("%s: already exists (use --force to replace it)", path);
	}
	// A symbolic link is followed: its target is the destination (and
	// is replaced by rename like any regular file; the link stays).
	char *real = NULL;
	struct stat lst;
	if (lstat(path, &lst) == 0 && S_ISLNK(lst.st_mode)) {
		real = realpath(path, NULL);
		if (real == NULL)
			gxz_die("%s: symbolic link that cannot be resolved: %s",
					path, strerror(errno));
	}
	o->dest = real != NULL ? real : strdup(path);
	if (o->dest == NULL)
		gxz_die("out of memory");
	// Anything that exists and is not a regular file (a device, a FIFO)
	// is written in place.
	if (exists && !S_ISREG(st.st_mode)) {
		o->file = fopen(o->dest, "wb");
		if (o->file == NULL)
			gxz_die("%s: %s", path, strerror(errno));
		return o->file;
	}
	o->force = force;
	const size_t n = strlen(o->dest) + 40;
	o->tmp = malloc(n);
	if (o->tmp == NULL)
		gxz_die("out of memory");
	snprintf(o->tmp, n, "%s.gxz-tmp.%ld", o->dest, (long)getpid());
	if (!cleanup_set) {
		atexit(&out_cleanup);
		cleanup_set = true;
	}
	// A replacement never has wider permissions than the file it
	// replaces (a new file gets the usual 0666 under the umask).
	const mode_t mode = exists ? (st.st_mode & 0777) : 0666;
	const int fd = open(o->tmp, O_WRONLY | O_CREAT | O_EXCL, mode);
	if (fd >= 0 && exists)
		fchmod(fd, mode); // exactly the old mode, whatever the umask
	if (fd < 0) {
		const int err = errno;
		free(o->tmp);
		o->tmp = NULL;
		gxz_die("%s: cannot create the temporary output file next to "
				"it: %s", path, strerror(err));
	}
	o->file = fdopen(fd, "wb");
	if (o->file == NULL)
		gxz_die("%s: %s", o->tmp, strerror(errno));
	return o->file;
}


FILE *
gxz_out_open(const char *path, bool force)
{
	return open_output(&archive, path, force);
}


FILE *
gxz_index_open(const char *path, bool force)
{
	if (*path == '\0' || strcmp(path, "-") == 0)
		gxz_die("--index requires a file name");
	FILE *f = open_output(&index_file, path, force);
	// Protect an existing index and the pending file from all batches,
	// including aliases. For two identical new destinations the second
	// exclusive creation of the temporary sibling also fails.
	gxz_input_register(path);
	gxz_input_register(index_file.tmp);
	return f;
}


void
gxz_out_close(FILE *f)
{
	if (f == stdout) {
		if (fflush(f) != 0)
			gxz_die("write error: %s", strerror(errno));
		return;
	}
	output *o = f == index_file.file ? &index_file : &archive;
	if (f == NULL || f != o->file)
		gxz_die("internal error: unknown output");
	o->file = NULL;
	if (fclose(f) != 0)
		gxz_die("%s: write error: %s", o->dest, strerror(errno));
	if (o->tmp != NULL) {
		// link() refuses an existing destination atomically, even if
		// another writer created it while we compressed the input.
		if (o->force) {
			if (rename(o->tmp, o->dest) != 0)
				gxz_die("%s: %s", o->dest, strerror(errno));
		} else {
			if (link(o->tmp, o->dest) != 0)
				gxz_die("%s: %s", o->dest, strerror(errno));
			if (unlink(o->tmp) != 0)
				gxz_die("%s: %s", o->tmp, strerror(errno));
		}
		free(o->tmp);
		o->tmp = NULL;
	}
	free(o->dest);
	o->dest = NULL;
}


void
gxz_out_discard(FILE *f)
{
	output *o = f == index_file.file ? &index_file : &archive;
	if (f == NULL || f == stdout || f != o->file)
		return;
	o->file = NULL;
	fclose(f);
	if (o->tmp != NULL)
		unlink(o->tmp);
	free(o->tmp);
	o->tmp = NULL;
	free(o->dest);
	o->dest = NULL;
}
