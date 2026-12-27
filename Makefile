CC ?= cc
CFLAGS ?= -O3 -march=native -fPIC -fopenmp -Wall -Wextra

# Block sizes default to IB=96 JB=256 KB=128 (best measured for both
# precisions at n=1024/2048/4096; IB is a multiple of lcm(6,4)=12) and
# can be overridden, e.g.:
#   make clean && make CFLAGS+=" -DIB=32 -DKB=128"
# No -mavx512f build flag: the register-blocked microkernel is compiled with
# a target attribute and dispatched at runtime via __builtin_cpu_supports,
# so one library serves both AVX2 and AVX-512 hosts.

libfastmatmul.so: fastmatmul.c kernels.inc
	$(CC) $(CFLAGS) -shared -o $@ fastmatmul.c -lm

clean:
	rm -f libfastmatmul.so

.PHONY: clean
