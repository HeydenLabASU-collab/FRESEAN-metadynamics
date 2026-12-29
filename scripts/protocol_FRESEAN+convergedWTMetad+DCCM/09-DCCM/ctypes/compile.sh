#!/bin/bash

gcc -O3 -fopenmp -fpic -c unwrap.c
gcc -shared -fopenmp unwrap.o -o libunwrap.so

gcc -O3 -fopenmp -fpic -c align.c
gcc -shared -fopenmp align.o -o libalign.so
