# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Ozan Güven. Original author of g-lam: https://github.com/ozan-g/g-lam
# Writes a table file as a C++ array, for compilers without .incbin (Microsoft's).
#   cmake -DIN=zero.bin -DOUT=table_zero.cpp -DNAME=glam_table_zero -P embed_table.cmake
# The array holds little-endian 64-bit words, as the file does; every platform of g-lam is little-endian.
file(SIZE "${IN}" n)
math(EXPR odd "${n} % 8")
if(n EQUAL 0 OR NOT odd EQUAL 0)
  message(FATAL_ERROR "${IN}: ${n} bytes, not a multiple of 8")
endif()
file(READ "${IN}" h HEX)
string(REGEX REPLACE "(..)(..)(..)(..)(..)(..)(..)(..)" "0x\\8\\7\\6\\5\\4\\3\\2\\1,\n" h "${h}")
file(WRITE "${OUT}" "// Written by cmake/embed_table.cmake\n#include <cstdint>\n#include \"glam_table_arrays.hpp\"\nextern \"C\" alignas(64) const std::uint64_t ${NAME}[] = {\n${SKIP}${h}};\n")
