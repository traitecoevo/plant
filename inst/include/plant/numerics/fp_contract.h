// -*-c++-*-
#ifndef PLANT_FP_CONTRACT_H_
#define PLANT_FP_CONTRACT_H_

// No fused multiply-add. A forward pass runs at double and a sweep records the
// same arithmetic through the active scalar's operators, and the two must agree
// to the last bit: a sweep differentiates the run it replays. Clang contracts
// a * b + c into one fma in double code by default, and never through an
// operator call, so the two can differ by an ulp -- which a leaf solve then
// amplifies to ~1e-8 (the state-Jacobian ladder, macOS only, after #700).
//
// ⚠️ THIS MUST PRECEDE EVERY PLANT AND ODELIA HEADER IN A TRANSLATION UNIT.
// Clang fixes a function's contraction where the function is DEFINED, so a
// template defined above this line keeps the default. plant.h includes it first,
// which covers the generated RcppExports.cpp and RcppR6.cpp; every other source
// file includes it as its first line. A pragma, not -ffp-contract=off in
// src/Makevars, because R CMD check reports any -f flag in PKG_CXXFLAGS as a
// non-portable WARNING.
//
// GCC contracts by default too, and through an operator call once it is
// inlined, wherever the target has a fused multiply-add: every aarch64 build,
// and x86-64 built with -mfma or -march=native. It announces such a target by
// defining __FP_FAST_FMA, and there its optimize pragma sets the contraction
// of every function defined below this line, and of whatever they inline. A
// function defined above it keeps the default where it is compiled out of
// line, and will not inline one defined below, which is the second reason
// this header comes first. An x86-64 build for the generic target (CRAN, the
// CI runners) has no such instruction, defines nothing, and is compiled
// exactly as it was.
//
// test-fp-contract.R asks a compiled a * b + c for the answer that tells the
// two apart, on every platform the tests run on.
#if defined(__clang__)
#pragma clang fp contract(off)
#elif defined(__GNUC__) && defined(__FP_FAST_FMA)
#pragma GCC optimize("fp-contract=off")
#endif

#endif
