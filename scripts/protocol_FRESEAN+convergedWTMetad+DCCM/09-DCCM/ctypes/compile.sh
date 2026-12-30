#!/bin/bash

gcc -O3 -fpic -c unwrap.c
gcc -shared unwrap.o -o libunwrap.so

gcc -O3 -fpic -c align.c
gcc -shared align.o -o libalign.so
