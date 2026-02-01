CC = gcc
CFLAGS = -Wall -Wextra -pedantic -ansi -O3 -I/usr/local/cuda-10.1/targets/x86_64-linux/include/
LDFLAGS = -lm

all: best-fc-opencl best-j2-fc

best-fc-opencl: best-fc-opencl.c
	$(CC) -o $@ $^ $(CFLAGS) $(LDFLAGS) -lOpenCL -Wno-overlength-strings
	strip $@

best-j2-fc: best-j2-fc.c
	$(CC) -o $@ $^ $(CFLAGS) $(LDFLAGS)

clean:
	rm -f best-fc-opencl
	rm -f best-j2-fc

.PHONY: all clean
