CC = gcc
CFLAGS = -Wall -Wextra -pedantic -ansi -O3
LDFLAGS = -lm

all: sort-fc-by-angular-distance best-fc-opencl

sort-fc-by-angular-distance: sort-fc-by-angular-distance.c
	$(CC) -o $@ $^ $(CFLAGS) $(LDFLAGS)
	strip $@

best-fc-opencl: best-fc-opencl.c
	$(CC) -o $@ $^ $(CFLAGS) $(LDFLAGS) -lOpenCL -Wno-overlength-strings
	strip $@

clean:
	rm -f sort-fc-by-angular-distance
	rm -f best-fc-opencl

.PHONY: all clean
