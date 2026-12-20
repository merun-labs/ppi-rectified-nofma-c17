CC ?= cc
CFLAGS = -O2 -std=c17 -Wall -Wextra -Werror -pthread -ffp-contract=off
LDFLAGS = -lm -pthread

all: ppi_bench

ppi_q16_tu.o: ppi_q16_tu.c ppi_q16.h
	$(CC) $(CFLAGS) -c ppi_q16_tu.c -o ppi_q16_tu.o

ppi_bench: ppi_bench.c ppi_q16_tu.o ppi_q16.h ppi_fp64.h
	$(CC) $(CFLAGS) ppi_bench.c ppi_q16_tu.o -o ppi_bench $(LDFLAGS)

run: ppi_bench
	./ppi_bench

disasm: ppi_q16_tu.o
	objdump -d -M intel ppi_q16_tu.o > ppi_q16_tu_gcc.asm

prove:
	python3 verify_ppi_z3.py

test: all disasm run

clean:
	rm -f ppi_bench ppi_bench.exe ppi_bench.obj ppi_q16_tu.o ppi_q16_tu.obj ppi_q16_tu_gcc.asm ppi_q16_tu_msvc.asm

.PHONY: all run disasm prove test clean
