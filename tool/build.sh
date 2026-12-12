#!/bin/sh
set -eu
cd "$(dirname "$0")"
${CXX:-g++} -std=c++20 -O3 -DNDEBUG -pthread -Wall -Wextra -Wno-missing-field-initializers main.cpp io.cpp short.cpp short_reads.cpp short_link.cpp long.cpp polish.cpp -ldl -o estuary
