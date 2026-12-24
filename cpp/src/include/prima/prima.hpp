//===----------------------------------------------------------------------===//
// prima/prima.hpp
//
// Prima's core in C++: the LP in canonical form, the sparse matrix, KKT evaluation,
// infeasibility certificates, scaling, the restarted PDHG solver on float64 kernels, presolve
// with postsolve, and the MPS reader. A port of the Rust `prima-core` (itself a port of the
// Scala one), held to the same answers bit for bit by the fixtures in ../fixtures.
//===----------------------------------------------------------------------===//

#ifndef PRIMA_PRIMA_HPP
#define PRIMA_PRIMA_HPP

#include "prima/certificates.hpp"
#include "prima/expected.hpp"
#include "prima/kkt.hpp"
#include "prima/mps.hpp"
#include "prima/pdhg.hpp"
#include "prima/presolve.hpp"
#include "prima/problem.hpp"
#include "prima/reproducible.hpp"
#include "prima/scaling.hpp"
#include "prima/solve_status.hpp"
#include "prima/sparse.hpp"

#endif // PRIMA_PRIMA_HPP
