COMPILER = gcc -Iinclude -g

all:
	mkdir -p build
	$(COMPILER) -c src/astro.c -o build/astro.o
	$(COMPILER) -c src/parse.c -o build/parse.o
	$(COMPILER) -c src/tmath.c -o build/tmath.o
	$(COMPILER) -c src/util.c -o build/util.o
	$(COMPILER) src/tsky.c build/*.o -o build/tsky -lncurses -lm

clean:
	rm -r build
