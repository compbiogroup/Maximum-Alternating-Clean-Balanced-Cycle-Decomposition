.PHONY: clean test debug all
CC=gcc
CXX=g++

all:
	cmake -DCMAKE_C_COMPILER=$(CC) -DCMAKE_CXX_COMPILER=$(CXX) -H. -Bbuild -DCMAKE_BUILD_TYPE=Release
	cmake --build build
	mv build/dec .

debug:
	cmake -DCMAKE_C_COMPILER=$(CC) -DCMAKE_CXX_COMPILER=$(CXX)  -H. -Bbuild -DCMAKE_BUILD_TYPE=Debug
	cmake --build build
	mv build/dec .

clean:
	cd build && make clean
