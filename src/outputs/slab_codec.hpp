#ifndef OUTPUTS_SLAB_CODEC_HPP_
#define OUTPUTS_SLAB_CODEC_HPP_
//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file slab_codec.hpp
//! \brief lossless block codec of the packed restart and binary outputs
//! (<output>/compress), host only, no library. One block = an (n3, n2, n1) array of float
//! or double, or of 5-byte words (a 40-bit float of radvet::Rst40), or bytes (kept raw):
//! the bits as ordered integers (5-byte words sign-extended), differences along the
//! axes of `mask` (the best of five sets on sampled rows), zigzag, then groups of 32
//! values packed with the width of the largest. A block carries a checksum of its
//! payload, decodes alone and is stored raw where packing does not shrink it.
//! Little-endian. The Python decoder is vis/python/athpack.py.
//!
//! block: BlockHead, then raw: the values; packed: one width byte per group, the groups
//! (4*width bytes each, value i at bit i*width)

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <type_traits>
#include <vector>

namespace slab_codec {

struct BlockHead {
  // element bytes; 0 raw, 1 packed; axes; low bits dropped (0 in every value)
  std::uint8_t esize, packed, mask, shift;
  std::uint32_t n1, n2, n3;
  std::uint64_t sum;                       // Checksum(payload)
};
static_assert(sizeof(BlockHead) == 24, "BlockHead is written as it is");

// any change inside one 8-byte word changes it (odd multipliers)
inline std::uint64_t Checksum(const char *p, const std::size_t n) {
  std::uint64_t h = n, w;
  std::size_t i = 0;
  for (; 8*(i + 1) <= n; ++i) {
    std::memcpy(&w, p + 8*i, 8);
    h += w*(2*i + 1);
  }
  if (8*i < n) {
    w = 0;
    std::memcpy(&w, p + 8*i, n - 8*i);
    h += w*(2*i + 1);
  }
  return h;
}

// n elements of es bytes <-> integers U in the order of the values (es = 5: U 8 bytes)
// (sh: out, the low bits that are 0 in all of them, dropped)
template <typename U>
inline void Load(const char *p, const std::size_t n, const int es, U *v, int &sh) {
  if (es == static_cast<int>(sizeof(U))) {
    std::memcpy(v, p, n*sizeof(U));
  } else {
    for (std::size_t q = 0; q < n; ++q) {
      U u = 0;
      std::memcpy(&u, p + q*es, es);
      v[q] = (u >> (8*es - 1)) ? (u | (static_cast<U>(~U{0}) << (8*es - 1))) : u;
    }
  }
  U any = 0;
  for (std::size_t q = 0; q < n; ++q) any |= v[q];
  sh = (any == 0) ? 0 : std::min(__builtin_ctzll(static_cast<std::uint64_t>(any)),
                                 8*es - 2);
  const U low = static_cast<U>(~U{0}) >> (8*(sizeof(U) - es) + 1 + sh);
  for (std::size_t q = 0; q < n; ++q) {
    const bool neg = (v[q] >> (8*sizeof(U) - 1)) != 0;   // (the shift keeps the sign)
    const U w = (v[q] >> sh) | (neg && sh > 0 ? ~(static_cast<U>(~U{0}) >> sh) : U{0});
    v[q] = neg ? (w ^ low) : w;
  }
}
template <typename U>
inline void Store(U *v, const std::size_t n, const int es, const int sh, char *p) {
  const U low = static_cast<U>(~U{0}) >> (8*(sizeof(U) - es) + 1 + sh);
  for (std::size_t q = 0; q < n; ++q) {
    v[q] = ((v[q] >> (8*sizeof(U) - 1)) ? (v[q] ^ low) : v[q]) << sh;
  }
  if (es == static_cast<int>(sizeof(U))) {
    std::memcpy(p, v, n*sizeof(U));
  } else {
    for (std::size_t q = 0; q < n; ++q) std::memcpy(p + q*es, &v[q], es);
  }
}
template <typename U> inline U Zig(const U r) {
  return (r << 1) ^ (static_cast<U>(0) - (r >> (8*sizeof(U) - 1)));
}
template <typename U> inline U Zag(const U z) {
  return (z >> 1) ^ (static_cast<U>(0) - (z & 1));
}
template <typename U> inline int Width(const U x) {
  return (x == 0) ? 0 : 64 - __builtin_clzll(static_cast<std::uint64_t>(x));
}

// row (k, j) of the differences of v along the axes of mask (1: i, 2: j, 4: k)
template <typename U>
inline void DiffRow(const U *v, const int mask, const int k, const int j,
                    const std::size_t n1, const std::size_t n2, U *r) {
  const U *a = v + (k*n2 + j)*n1;
  const bool dj = (mask & 2) && j > 0, dk = (mask & 4) && k > 0;
  const std::size_t pl = n1*n2;
  if (dj && dk) {
    const U *b = a - n1, *c = a - pl, *d = a - pl - n1;
    for (std::size_t i = 0; i < n1; ++i) r[i] = a[i] - b[i] - c[i] + d[i];
  } else if (dj || dk) {
    const U *b = dj ? a - n1 : a - pl;
    for (std::size_t i = 0; i < n1; ++i) r[i] = a[i] - b[i];
  } else {
    std::copy(a, a + n1, r);
  }
  if (mask & 1) {
    U p = 0;
    for (std::size_t i = 0; i < n1; ++i) {
      const U x = r[i];
      r[i] = x - p;
      p = x;
    }
  }
}

template <typename U>
void EncodeT(const char *src, const std::size_t n1, const std::size_t n2,
             const std::size_t n3, BlockHead &h, std::vector<char> &out) {
  const std::size_t n = n1*n2*n3, hs = sizeof(BlockHead), ng = (n + 31)/32;
  std::vector<U> v(n), r(32*ng + n1);
  const std::size_t es = h.esize;
  int sh = 0;
  Load(src, n, h.esize, v.data(), sh);
  h.shift = static_cast<std::uint8_t>(sh);
  // the axis set: least bits on up to 64 sampled rows
  constexpr int ms[5] = {7, 3, 6, 1, 2};
  std::size_t cost[5] = {0, 0, 0, 0, 0};
  const std::size_t nr = n2*n3, st = std::max<std::size_t>(nr/64, 1);
  for (std::size_t q = st/2; q < nr; q += st) {
    for (int e = 0; e < 5; ++e) {
      DiffRow(v.data(), ms[e], static_cast<int>(q/n2), static_cast<int>(q%n2), n1, n2,
              r.data());
      for (std::size_t i = 0; i < n1; i += 32) {
        U o = 0;
        for (std::size_t s = i; s < std::min(i + 32, n1); ++s) o |= Zig(r[s]);
        cost[e] += Width(o);
      }
    }
  }
  h.mask = ms[std::min_element(cost, cost + 5) - cost];
  for (std::size_t q = 0; q < nr; ++q) {
    DiffRow(v.data(), h.mask, static_cast<int>(q/n2), static_cast<int>(q%n2), n1, n2,
            r.data() + q*n1);
  }
  std::fill(r.begin() + n, r.end(), U{0});
  std::vector<U>().swap(v);
  out.resize(hs + ng + n*es + 16);
  char *o = out.data() + hs + ng;
  const char *lim = out.data() + hs + n*es;   // (from here raw is as small)
  for (std::size_t g = 0; g < ng; ++g) {
    U *x = r.data() + 32*g, m = 0;
    for (int i = 0; i < 32; ++i) {
      x[i] = Zig(x[i]);
      m |= x[i];
    }
    const int w = Width(m);
    out[hs + g] = static_cast<char>(w);
    if (o + 4*w >= lim) {
      h.packed = 0;
      return;
    }
    std::uint64_t acc = 0;
    int nb = 0;
    for (int i = 0; i < 32 && w > 0; ++i) {
      const std::uint64_t z = x[i];
      acc |= z << nb;
      nb += w;
      if (nb >= 64) {
        std::memcpy(o, &acc, 8);
        o += 8;
        nb -= 64;
        acc = (nb > 0) ? z >> (w - nb) : 0;
      }
    }
    if (nb > 0) {   // (32 w is a multiple of 32: half a word)
      std::memcpy(o, &acc, 4);
      o += 4;
    }
  }
  h.packed = 1;
  out.resize(o - out.data());
}

//! the block of n3*n2*n1 elements of esize bytes at src, into out
inline void Encode(const char *src, const int esize, const std::size_t n1,
                   const std::size_t n2, const std::size_t n3, std::vector<char> &out) {
  BlockHead h = {static_cast<std::uint8_t>(esize), 0, 0, 0,
                 static_cast<std::uint32_t>(n1), static_cast<std::uint32_t>(n2),
                 static_cast<std::uint32_t>(n3), 0};
  const std::size_t hs = sizeof(h), nb = n1*n2*n3*esize;
  if (nb > 0 && esize == 4) EncodeT<std::uint32_t>(src, n1, n2, n3, h, out);
  if (nb > 0 && (esize == 8 || esize == 5))
    EncodeT<std::uint64_t>(src, n1, n2, n3, h, out);
  if (h.packed == 0) {
    h.mask = h.shift = 0;
    out.resize(hs + nb);
    if (nb > 0) std::memcpy(out.data() + hs, src, nb);
  }
  h.sum = Checksum(out.data() + hs, out.size() - hs);
  std::memcpy(out.data(), &h, hs);
}

template <typename U>
bool DecodeT(const char *p, const std::size_t np, const BlockHead &h, char *dst) {
  const std::size_t n1 = h.n1, n2 = h.n2, n3 = h.n3, n = n1*n2*n3, ng = (n + 31)/32;
  if (np < ng || h.shift > 8*h.esize - 2) return false;
  std::vector<U> r(32*ng);
  const char *o = p + ng, *end = p + np;
  for (std::size_t g = 0; g < ng; ++g) {
    const int w = static_cast<unsigned char>(p[g]);
    if (w > static_cast<int>(8*sizeof(U)) || o + 4*w > end) return false;
    if (w == 0) continue;
    std::uint64_t b[34] = {0};
    std::memcpy(b, o, 4*w);
    o += 4*w;
    const std::uint64_t mk = (w == 64) ? ~std::uint64_t{0} : (std::uint64_t{1} << w) - 1;
    for (int i = 0; i < 32; ++i) {
      const int q = (i*w) >> 6, s = (i*w) & 63;
      const std::uint64_t z = (b[q] >> s) | (s > 0 ? b[q+1] << (64 - s) : 0);
      r[32*g + i] = Zag(static_cast<U>(z & mk));
    }
  }
  if (o != end) return false;
  // the running sums along the axes of mask
  const std::size_t pl = n1*n2;
  for (std::size_t k = 0; k < n3; ++k) {
    U *a = r.data() + k*pl;
    if (h.mask & 1) {
      for (std::size_t j = 0; j < n2; ++j) {
        for (std::size_t i = 1; i < n1; ++i) a[j*n1 + i] += a[j*n1 + i - 1];
      }
    }
    if (h.mask & 2) {
      for (std::size_t i = n1; i < pl; ++i) a[i] += a[i - n1];
    }
    if ((h.mask & 4) && k > 0) {
      for (std::size_t i = 0; i < pl; ++i) a[i] += (a - pl)[i];
    }
  }
  Store(r.data(), n, h.esize, h.shift, dst);
  return true;
}

//! the nb bytes of the block (p, np) into dst; false: damaged
inline bool Decode(const char *p, const std::size_t np, char *dst, const std::size_t nb) {
  BlockHead h;
  const std::size_t hs = sizeof(h);
  if (np < hs) return false;
  std::memcpy(&h, p, hs);
  if (static_cast<std::uint64_t>(h.esize)*h.n1*h.n2*h.n3 != nb ||
      h.sum != Checksum(p + hs, np - hs)) return false;
  if (h.packed == 0) {
    if (np - hs != nb) return false;
    std::memcpy(dst, p + hs, nb);
    return true;
  }
  if (h.esize == 4) return DecodeT<std::uint32_t>(p + hs, np - hs, h, dst);
  if (h.esize == 8 || h.esize == 5)
    return DecodeT<std::uint64_t>(p + hs, np - hs, h, dst);
  return false;
}

}  // namespace slab_codec
#endif  // OUTPUTS_SLAB_CODEC_HPP_
