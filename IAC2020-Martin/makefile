CC = gcc
CFLAGS = -Wall -Wextra -pedantic -ansi -O3
LDFLAGS = -lm

all: best-fc-cpu best-fc-opencl

best-fc-cpu: best-fc-cpu.c
	$(CC) -o $@ $^ $(CFLAGS) $(LDFLAGS)
	strip $@

best-fc-opencl: best-fc-opencl.c
	$(CC) -o $@ $^ $(CFLAGS) $(LDFLAGS) -lOpenCL -Wno-overlength-strings
	strip $@

clean:
	rm -f best-fc-cpu
	rm -f best-fc-opencl

.PHONY: all clean
