CC      ?= cc
CFLAGS  ?= -O2 -g
override CFLAGS += -std=gnu11 -Wall -Wextra -Wno-unused-parameter -pthread
override LDLIBS += -lz -pthread
PREFIX  ?= /usr/local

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
