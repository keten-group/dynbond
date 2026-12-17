/* -*- c++ -*- ----------------------------------------------------------
   LAMMPS - Large-scale Atomic/Molecular Massively Parallel Simulator
   https://www.lammps.org/, Sandia National Laboratories
   LAMMPS development team: developers@lammps.org

   Copyright (2003) Sandia Corporation.  Under the terms of Contract
   DE-AC04-94AL85000 with Sandia Corporation, the U.S. Government retains
   certain rights in this software.  This software is distributed under
   the GNU General Public License.

   See the README file in the top-level LAMMPS directory.
------------------------------------------------------------------------- */

#ifndef LMP_COUNTER_RNG_H
#define LMP_COUNTER_RNG_H

// Header-only counter-based RNG: Philox 4x32-10.
//
// Algorithm from J. K. Salmon, M. A. Moraes, R. O. Dror, D. E. Shaw,
// "Parallel random numbers: as easy as 1, 2, 3", SC'11.  A counter-based
// generator is a pure function u = f(key, counter): any rank that assembles
// the same (key, counter) obtains bitwise-identical uniforms with zero
// communication.  fix bond/kinetic keys every draw on the global IDs of the
// participating atoms plus (timestep, channel, subcycle), so owner and ghost
// ranks agree on every tentative event time by construction.

#include <cmath>
#include <cstdint>

namespace LAMMPS_NS {
namespace CounterRNG {

  inline void mulhilo32(uint32_t a, uint32_t b, uint32_t &hi, uint32_t &lo)
  {
    const uint64_t p = static_cast<uint64_t>(a) * static_cast<uint64_t>(b);
    hi = static_cast<uint32_t>(p >> 32);
    lo = static_cast<uint32_t>(p);
  }

  // one block of Philox 4x32 with 10 rounds
  inline void philox4x32(const uint32_t ctr[4], const uint32_t key[2], uint32_t out[4])
  {
    constexpr uint32_t PHILOX_M0 = 0xD2511F53u;
    constexpr uint32_t PHILOX_M1 = 0xCD9E8D57u;
    constexpr uint32_t PHILOX_W0 = 0x9E3779B9u;    // golden ratio
    constexpr uint32_t PHILOX_W1 = 0xBB67AE85u;    // sqrt(3) - 1

    uint32_t x0 = ctr[0], x1 = ctr[1], x2 = ctr[2], x3 = ctr[3];
    uint32_t k0 = key[0], k1 = key[1];

    for (int round = 0; round < 10; ++round) {
      uint32_t hi0, lo0, hi1, lo1;
      mulhilo32(PHILOX_M0, x0, hi0, lo0);
      mulhilo32(PHILOX_M1, x2, hi1, lo1);
      const uint32_t y0 = hi1 ^ x1 ^ k0;
      const uint32_t y1 = lo1;
      const uint32_t y2 = hi0 ^ x3 ^ k1;
      const uint32_t y3 = lo0;
      x0 = y0; x1 = y1; x2 = y2; x3 = y3;
      k0 += PHILOX_W0; k1 += PHILOX_W1;
    }
    out[0] = x0; out[1] = x1; out[2] = x2; out[3] = x3;
  }

  // uniform in (0,1): (x + 0.5) * 2^-32 can never return 0 or 1
  inline double u01(uint32_t x)
  {
    return (static_cast<double>(x) + 0.5) * 2.328306436538696e-10;
  }

  // One block of four uniforms for an event candidate.
  //
  // key     = (id_lo(min), id_lo(max)) mixed with the user seed
  // counter = (step_lo, step_hi ^ id_hi bits ^ extra, channel | subcycle, 0)
  //
  // id1, id2 must already be ordered (id1 = min global ID, id2 = max).
  // extra folds a third participant ID (exchange channel) into the stream.
  inline void event_uniforms(uint64_t id1, uint64_t id2, uint64_t step, int channel,
                             int subcycle, int seed, uint64_t extra, double u[4])
  {
    const uint32_t key[2] = {
      static_cast<uint32_t>(id1) ^ static_cast<uint32_t>(seed),
      static_cast<uint32_t>(id2) ^ (static_cast<uint32_t>(seed) * 2654435761u)};
    const uint32_t ctr[4] = {
      static_cast<uint32_t>(step),
      static_cast<uint32_t>(step >> 32) ^ (static_cast<uint32_t>(id1 >> 32) << 16) ^
          static_cast<uint32_t>(id2 >> 32) ^ (static_cast<uint32_t>(extra) * 0x85EBCA6Bu) ^
          static_cast<uint32_t>(extra >> 32),
      static_cast<uint32_t>(channel) | (static_cast<uint32_t>(subcycle) << 8),
      0u};
    uint32_t out[4];
    philox4x32(ctr, key, out);
    u[0] = u01(out[0]);
    u[1] = u01(out[1]);
    u[2] = u01(out[2]);
    u[3] = u01(out[3]);
  }


  // One block of four uniforms for the SSA reaction loop.
  //
  // A separate stream from event_uniforms: that one packs
  // channel | (subcycle << 8) into ctr[2] and leaves ctr[3] unused, so the
  // SSA draw index is placed full width across ctr[2] and ctr[3] and the
  // key carries a domain tag.  No bit field of the two streams overlaps.
  //
  // draw is a within-window draw index that must be wide enough that it
  // never wraps inside one reaction window.
  inline void ssa_uniforms(uint64_t step, uint64_t draw, int seed, double u[4])
  {
    const uint32_t key[2] = {
      static_cast<uint32_t>(seed) ^ 0x53534100u,          // SSA domain tag    
      static_cast<uint32_t>(seed) * 2654435761u ^ 0x9E3779B9u};
    const uint32_t ctr[4] = {
      static_cast<uint32_t>(step),
      static_cast<uint32_t>(step >> 32),
      static_cast<uint32_t>(draw),
      static_cast<uint32_t>(draw >> 32)};
    uint32_t out[4];
    philox4x32(ctr, key, out);
    u[0] = u01(out[0]);
    u[1] = u01(out[1]);
    u[2] = u01(out[2]);
    u[3] = u01(out[3]);
  }

}    // namespace CounterRNG
}    // namespace LAMMPS_NS

#endif
