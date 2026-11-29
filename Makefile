##############################################################################
#   TollerTR 0.1.0rc1 (2026) - Portable Makefile (zero autoconf/automake)
#   Derived from Tandem Repeats Finder (TRF) v4.09.1
#   Copyright (C) 1999-2020 Gary Benson
#
#   This program is free software: you can redistribute it and/or modify
#   it under the terms of the GNU Affero General Public License as
#   published by the Free Software Foundation, either version 3 of
#   the License, or (at your option) any later version.
#
#   This program is distributed in the hope that it will be useful,
#   but WITHOUT ANY WARRANTY; without even the implied warranty of
#   MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See
#   the GNU Affero General Public License for more details.
#
#   You should have received a copy of the GNU Affero General Public
#   License along with this program.  If not, see <https://www.gnu.org/licenses/>.
##############################################################################

SHELL   = /bin/sh
CC     ?= cc

USE_LIBDEFLATE ?= auto
USE_ZLIB       ?= auto

BASE_CFLAGS    := -std=gnu11 -D_POSIX_C_SOURCE=200809L -DUNIXCONSOLE -Wall -O3
EXTRA_CPPFLAGS := -Isrc
EXTRA_LIBS     := -lm

# Detect libdeflate (MIT, strictly AGPL-3.0 compatible) for fast native .fa.gz input
ifeq ($(USE_LIBDEFLATE),auto)
  PKG_LIBDEFLATE := $(shell pkg-config --exists libdeflate 2>/dev/null && echo yes)
  ifeq ($(PKG_LIBDEFLATE),yes)
    EXTRA_CPPFLAGS += -DHAVE_LIBDEFLATE $(shell pkg-config --cflags libdeflate)
    EXTRA_LIBS     += $(shell pkg-config --libs libdeflate)
  else ifneq ($(wildcard /opt/homebrew/include/libdeflate.h),)
    EXTRA_CPPFLAGS += -DHAVE_LIBDEFLATE -I/opt/homebrew/include
    EXTRA_LIBS     += -L/opt/homebrew/lib -ldeflate
  else ifneq ($(wildcard /usr/local/include/libdeflate.h),)
    EXTRA_CPPFLAGS += -DHAVE_LIBDEFLATE -I/usr/local/include
    EXTRA_LIBS     += -L/usr/local/lib -ldeflate
  else ifneq ($(wildcard /usr/include/libdeflate.h),)
    EXTRA_CPPFLAGS += -DHAVE_LIBDEFLATE
    EXTRA_LIBS     += -ldeflate
  endif
else ifeq ($(USE_LIBDEFLATE),1)
  PKG_LIBDEFLATE := $(shell pkg-config --exists libdeflate 2>/dev/null && echo yes)
  ifeq ($(PKG_LIBDEFLATE),yes)
    EXTRA_CPPFLAGS += -DHAVE_LIBDEFLATE $(shell pkg-config --cflags libdeflate)
    EXTRA_LIBS     += $(shell pkg-config --libs libdeflate)
  else ifneq ($(wildcard /opt/homebrew/include/libdeflate.h),)
    EXTRA_CPPFLAGS += -DHAVE_LIBDEFLATE -I/opt/homebrew/include
    EXTRA_LIBS     += -L/opt/homebrew/lib -ldeflate
  else ifneq ($(wildcard /usr/local/include/libdeflate.h),)
    EXTRA_CPPFLAGS += -DHAVE_LIBDEFLATE -I/usr/local/include
    EXTRA_LIBS     += -L/usr/local/lib -ldeflate
  else
    EXTRA_CPPFLAGS += -DHAVE_LIBDEFLATE
    EXTRA_LIBS     += -ldeflate
  endif
endif

# Clean zlib fallback when libdeflate is disabled or absent
ifeq ($(findstring HAVE_LIBDEFLATE,$(EXTRA_CPPFLAGS)),)
  ifneq ($(USE_ZLIB),0)
    EXTRA_CPPFLAGS += -DHAVE_ZLIB
    EXTRA_LIBS     += -lz
  endif
endif

ALL_CFLAGS = $(BASE_CFLAGS) $(EXTRA_CPPFLAGS) $(CFLAGS)
LFLAGS     = $(EXTRA_LIBS) $(LDFLAGS)

TARGET  = tollertr
SOURCES = src/trf.c src/toller_io.c src/toller_parallel.c
HEADERS = src/tr30dat.h src/tr30dat.c src/trfclean.h src/trfrun.h src/toller_io.h src/toller_parallel.h
OBJECTS = $(SOURCES:.c=.o)

INSTALLDIR = /usr/local/bin

all: $(TARGET)

$(TARGET): $(OBJECTS)
	$(CC) $(ALL_CFLAGS) -o $@ $^ $(LFLAGS)

src/%.o: src/%.c $(HEADERS)
	$(CC) $(ALL_CFLAGS) -c -o $@ $<

install: $(TARGET)
	install -d -m 0755 $(INSTALLDIR)
	install -m 0755 $(TARGET) $(INSTALLDIR)

uninstall:
	-rm -f $(INSTALLDIR)/$(TARGET)

clean:
	-rm -f $(OBJECTS)

distclean: clean
	-rm -f $(TARGET) trf

.PHONY: all install uninstall clean distclean
