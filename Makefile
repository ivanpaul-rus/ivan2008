CC ?= cc
CFLAGS ?= -O3 -march=native -fPIC -fopenmp -Wall -Wextra

libfastmatmul.so: fastmatmul.c
	$(CC) $(CFLAGS) -shared -o $@ $< -lm

clean:
	rm -f libfastmatmul.so

.PHONY: clean
