CC      ?= gcc
CFLAGS  ?= -O3 -march=native -std=c11 -Wall -Wextra -Wno-unused-parameter -pthread
PNGCFLAGS := $(shell pkg-config --cflags libpng)
PNGLIBS   := $(shell pkg-config --libs libpng)

SRC := src/main.c src/mem.c src/geometry.c src/octree.c src/render.c \
       src/viewpath.c src/validate.c src/server.c
OBJ := $(SRC:.c=.o)

bin/sparseview: $(OBJ)
	@mkdir -p bin
	$(CC) $(CFLAGS) -o $@ $(OBJ) $(PNGLIBS) -lm

%.o: %.c
	$(CC) $(CFLAGS) $(PNGCFLAGS) -Isrc -c $< -o $@

clean:
	rm -f $(OBJ) bin/sparseview

.PHONY: clean
