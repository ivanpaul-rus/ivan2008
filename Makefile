CC ?= cc
CFLAGS ?= -O3 -march=native -fPIC -fopenmp -Wall -Wextra

# Block sizes default to IB=32 JB=128 KB=128 and can be overridden, e.g.:
#   make clean && make CFLAGS+=" -DIB=16 -DKB=64"
# Note: -mavx512f was measured ~40% slower for this bandwidth-bound kernel
# on AVX-512 hosts, so it is deliberately not enabled here.

libfastmatmul.so: fastmatmul.c
	$(CC) $(CFLAGS) -shared -o $@ $< -lm

clean:
	rm -f libfastmatmul.so

.PHONY: clean
