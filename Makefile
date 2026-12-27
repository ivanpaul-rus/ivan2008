CC ?= cc
CFLAGS ?= -O3 -march=native -fPIC -fopenmp -Wall -Wextra

# Block sizes default to IB=64 JB=128 KB=256 for float64 and
# IB_F32=64 JB_F32=256 KB_F32=128 for float32 (best measured at n=1024/2048)
# and can be overridden, e.g.:
#   make clean && make CFLAGS+=" -DIB=32 -DKB=128"
# No -mavx512f build flag: the register-blocked microkernel is compiled with
# a target attribute and dispatched at runtime via __builtin_cpu_supports,
# so one library serves both AVX2 and AVX-512 hosts.

libfastmatmul.so: fastmatmul.c kernels.inc
	$(CC) $(CFLAGS) -shared -o $@ fastmatmul.c -lm

clean:
	rm -f libfastmatmul.so

.PHONY: clean
