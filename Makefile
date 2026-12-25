CC      ?= cc
CFLAGS  ?= -O2 -g
override CFLAGS += -std=gnu11 -Wall -Wextra -Wno-unused-parameter -pthread
PREFIX  ?= /usr/local

# Optional libraries, each given as the directory it is installed in (with include/ and lib/) and
# linked statically. Run 'make clean' when changing them ('make static' does).
#   ISAL=DIR  decompress the reads with Intel ISA-L, the fastest choice; masks do not change.
#             If DIR/lib holds only the shared library (as in conda), that one is linked.
#   ZLIB=DIR  another zlib, e.g. zlib-ng built with -DZLIB_COMPAT=ON; masks stay readable by every
#             version, but their compressed bytes may differ from those written with zlib
ifdef ISAL
override CFLAGS += -DRR_ISAL -I$(ISAL)/include
ifeq ($(notdir $(firstword $(wildcard $(ISAL)/lib/libisal.a $(ISAL)/lib/libisal.so))),libisal.so)
override LDLIBS += -L$(ISAL)/lib -lisal -Wl,-rpath,$(abspath $(ISAL))/lib
else
override LDLIBS += -L$(ISAL)/lib -l:libisal.a
endif
endif
ifdef ZLIB
override CFLAGS += -I$(ZLIB)/include
override LDLIBS += -L$(ZLIB)/lib -L$(ZLIB)/lib64 -l:libz.a -pthread
else
override LDLIBS += -lz -pthread
endif

SRC = src/main.c src/util.c src/md5.c src/crc.c src/hash.c src/fastq.c src/out.c src/mask.c \
      src/cmd_apply.c src/cmd_derive.c src/cmd_fromsam.c src/cmd_info.c src/cmd_jointrimmed.c
OBJ = $(SRC:.c=.o)

all: readreplay

readreplay: $(OBJ)
	$(CC) $(CFLAGS) $(LDFLAGS) -o $@ $(OBJ) $(LDLIBS)

src/%.o: src/%.c src/rr.h
	$(CC) $(CFLAGS) -c -o $@ $<

static:
	$(MAKE) clean
	$(MAKE) LDFLAGS="-static"

test: readreplay
	bash tests/run_tests.sh

install: readreplay
	install -d $(DESTDIR)$(PREFIX)/bin
	install -m 755 readreplay scripts/readreplay-clean scripts/readreplay-bench $(DESTDIR)$(PREFIX)/bin/

check: test

clean:
	rm -f readreplay $(OBJ)

.PHONY: all static test check install clean
