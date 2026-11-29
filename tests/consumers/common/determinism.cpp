// A line-for-line port of case() and compute() in tests/test_determinism.py.
// The inputs, the queries and their order follow the Python file exactly, and
// every result is hashed as its digest() hashes it: integers as little-endian
// int64, reals as little-endian float64, flags as one byte each.

#include "determinism.h"

#include <meshsearch/MeshGrid.h>

#include <array>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <fstream>
#include <regex>
#include <sstream>
#include <vector>

namespace {

  // ---------------------------------------------------------------- SHA-256

  class Sha256 {
  public:
    void update (const unsigned char* data, std::size_t n)
    {
      for (std::size_t i = 0; i < n; ++i) {
        m_block[m_fill++] = data[i];
        if (m_fill == 64) { compress(); m_fill = 0; }
      }
      m_bits += 8 * static_cast<std::uint64_t>(n);
    }

    std::string hex ()
    {
      const std::uint64_t bits = m_bits;
      const unsigned char pad = 0x80;
      update(&pad, 1);
      const unsigned char zero = 0;
      while (m_fill != 56) update(&zero, 1);
      for (int i = 7; i >= 0; --i) m_block[m_fill++] = static_cast<unsigned char>(bits >> (8 * i));
      compress();
      std::string out;
      char buf[9];
      for (const std::uint32_t h : m_h) {
        std::snprintf(buf, sizeof buf, "%08x", h);
        out += buf;
      }
      return out;
    }

  private:
    static std::uint32_t rotr (std::uint32_t x, int n) { return (x >> n) | (x << (32 - n)); }

    void compress ()
    {
      static const std::uint32_t k[64] = {
        0x428a2f98, 0x71374491, 0xb5c0fbcf, 0xe9b5dba5, 0x3956c25b, 0x59f111f1, 0x923f82a4, 0xab1c5ed5,
        0xd807aa98, 0x12835b01, 0x243185be, 0x550c7dc3, 0x72be5d74, 0x80deb1fe, 0x9bdc06a7, 0xc19bf174,
        0xe49b69c1, 0xefbe4786, 0x0fc19dc6, 0x240ca1cc, 0x2de92c6f, 0x4a7484aa, 0x5cb0a9dc, 0x76f988da,
        0x983e5152, 0xa831c66d, 0xb00327c8, 0xbf597fc7, 0xc6e00bf3, 0xd5a79147, 0x06ca6351, 0x14292967,
        0x27b70a85, 0x2e1b2138, 0x4d2c6dfc, 0x53380d13, 0x650a7354, 0x766a0abb, 0x81c2c92e, 0x92722c85,
        0xa2bfe8a1, 0xa81a664b, 0xc24b8b70, 0xc76c51a3, 0xd192e819, 0xd6990624, 0xf40e3585, 0x106aa070,
        0x19a4c116, 0x1e376c08, 0x2748774c, 0x34b0bcb5, 0x391c0cb3, 0x4ed8aa4a, 0x5b9cca4f, 0x682e6ff3,
        0x748f82ee, 0x78a5636f, 0x84c87814, 0x8cc70208, 0x90befffa, 0xa4506ceb, 0xbef9a3f7, 0xc67178f2};
      std::uint32_t w[64];
      for (int i = 0; i < 16; ++i)
        w[i] = (std::uint32_t(m_block[4 * i]) << 24) | (std::uint32_t(m_block[4 * i + 1]) << 16)
             | (std::uint32_t(m_block[4 * i + 2]) << 8) | std::uint32_t(m_block[4 * i + 3]);
      for (int i = 16; i < 64; ++i) {
        const std::uint32_t s0 = rotr(w[i - 15], 7) ^ rotr(w[i - 15], 18) ^ (w[i - 15] >> 3);
        const std::uint32_t s1 = rotr(w[i - 2], 17) ^ rotr(w[i - 2], 19) ^ (w[i - 2] >> 10);
        w[i] = w[i - 16] + s0 + w[i - 7] + s1;
      }
      std::uint32_t a = m_h[0], b = m_h[1], c = m_h[2], d = m_h[3];
      std::uint32_t e = m_h[4], f = m_h[5], g = m_h[6], h = m_h[7];
      for (int i = 0; i < 64; ++i) {
        const std::uint32_t t1 = h + (rotr(e, 6) ^ rotr(e, 11) ^ rotr(e, 25)) + ((e & f) ^ (~e & g)) + k[i] + w[i];
        const std::uint32_t t2 = (rotr(a, 2) ^ rotr(a, 13) ^ rotr(a, 22)) + ((a & b) ^ (a & c) ^ (b & c));
        h = g; g = f; f = e; e = d + t1; d = c; c = b; b = a; a = t1 + t2;
      }
      m_h[0] += a; m_h[1] += b; m_h[2] += c; m_h[3] += d;
      m_h[4] += e; m_h[5] += f; m_h[6] += g; m_h[7] += h;
    }

    std::array<std::uint32_t, 8> m_h = {0x6a09e667, 0xbb67ae85, 0x3c6ef372, 0xa54ff53a,
                                        0x510e527f, 0x9b05688c, 0x1f83d9ab, 0x5be0cd19};
    unsigned char m_block[64] = {};
    std::size_t m_fill = 0;
    std::uint64_t m_bits = 0;
  };

  // ---------------------------------------------------------------- digest()

  void putLittle (Sha256& sha, std::uint64_t bits)
  {
    unsigned char b[8];
    for (int i = 0; i < 8; ++i) b[i] = static_cast<unsigned char>(bits >> (8 * i));
    sha.update(b, 8);
  }

  template <class Int>
  std::string digestInts (const std::vector<Int>& values)
  {
    Sha256 sha;
    for (const Int v : values) putLittle(sha, static_cast<std::uint64_t>(static_cast<std::int64_t>(v)));
    return sha.hex();
  }

  std::string digestReals (const std::vector<double>& values)
  {
    Sha256 sha;
    for (const double v : values) {
      std::uint64_t bits;
      std::memcpy(&bits, &v, sizeof bits);
      putLittle(sha, bits);
    }
    return sha.hex();
  }

  std::string digestFlags (const std::vector<std::uint8_t>& values)
  {
    Sha256 sha;
    sha.update(values.data(), values.size());
    return sha.hex();
  }

  // ---------------------------------------------------------------- the inputs

  // Knuth's MMIX generator, as class Lcg in the Python file. The volatile
  // keeps lo + u*(hi-lo) two rounded operations whatever the consumer's own
  // contraction setting: an FMA here would change the inputs, not the library.
  struct Lcg {
    std::uint64_t state;

    std::uint64_t next ()
    {
      state = 6364136223846793005ULL * state + 1442695040888963407ULL;
      return state;
    }

    double unit () { return static_cast<double>(next() >> 11) / 9007199254740992.0; }

    double uniform (double lo, double hi)
    {
      volatile double scaled = unit() * (hi - lo);
      return lo + scaled;
    }
  };

  struct Points { std::vector<double> x, y, z; };

  Points uniformPoints (std::size_t n, Lcg& g)
  {
    Points p;
    for (std::size_t i = 0; i < n; ++i) {
      const double x = g.unit();
      const double y = g.unit();
      const double z = g.unit();
      p.x.push_back(x); p.y.push_back(y); p.z.push_back(z);
    }
    return p;
  }

  Points clusteredPoints (std::size_t n, Lcg& g)
  {
    static const double centres[4][3] = {
      {0.25, 0.25, 0.25}, {0.75, 0.25, 0.5}, {0.5, 0.75, 0.75}, {0.25, 0.75, 0.25}};
    Points p;
    for (std::size_t i = 0; i < n; ++i) {
      const double* c = centres[i % 4];
      const double x = c[0] + g.uniform(-0.0625, 0.0625);
      const double y = c[1] + g.uniform(-0.0625, 0.0625);
      const double z = c[2] + g.uniform(-0.0625, 0.0625);
      p.x.push_back(x); p.y.push_back(y); p.z.push_back(z);
    }
    return p;
  }

  Points boxPoints (std::size_t n, Lcg& g, double lo, double hi)
  {
    Points p;
    for (std::size_t i = 0; i < n; ++i) {
      const double x = g.uniform(lo, hi);
      const double y = g.uniform(lo, hi);
      const double z = g.uniform(lo, hi);
      p.x.push_back(x); p.y.push_back(y); p.z.push_back(z);
    }
    return p;
  }

  struct Regime {
    const char* name;
    bool clustered;
    std::size_t n;
    double cellsize, rmax, rmin;
  };

  struct Boundary {
    const char* name;
    std::array<bool, 3> periodic;
  };

  const Regime regimes[] = {
    {"dense", false, 500, 0.25, 0.25, 0.125},
    {"sparse", false, 120, 0.0625, 0.25, 0.125},
    {"clustered", true, 400, 0.125, 0.1875, 0.0625}};

  const Boundary boundaries[] = {
    {"open", {false, false, false}},
    {"periodic", {true, true, true}},
    {"mixed", {true, false, true}}};

  constexpr std::size_t nQuery = 40;
  constexpr std::size_t nIndex = 25;
  constexpr unsigned int nNearest = 7;

  // ---------------------------------------------------------------- case()

  void addCase (std::map<std::string, std::string>& out, const Boundary& boundary,
                const Regime& regime, std::uint64_t seed)
  {
    Lcg g{seed};
    const Points p = regime.clustered ? clusteredPoints(regime.n, g) : uniformPoints(regime.n, g);
    meshsearch::MeshGrid::Options opt;
    opt.periodic = boundary.periodic;
    const bool fitted = std::string(boundary.name) == "open" && std::string(regime.name) == "dense";
    if (!fitted) opt.limits = {{{0., 1.}, {0., 1.}, {0., 1.}}};
    const meshsearch::MeshGrid grid(p.x, p.y, p.z, regime.cellsize, opt);

    const Points q = boxPoints(nQuery, g, 0.125, 0.875);
    const Points wide = boxPoints(nQuery, g, -0.25, 1.25);
    std::vector<std::int64_t> idx;
    for (std::size_t i = 0; i < nIndex; ++i) idx.push_back(static_cast<std::int64_t>(g.next() % (regime.n + 4)));
    std::vector<unsigned int> live;
    for (const std::int64_t i : idx)
      if (i < static_cast<std::int64_t>(regime.n)) live.push_back(static_cast<unsigned int>(i));
    const std::vector<unsigned int> idxAll(idx.begin(), idx.end());
    const double rmax = regime.rmax, rmin = regime.rmin;

    const std::string prefix = std::string(boundary.name) + "." + regime.name + ".";
    auto put = [&](const std::string& field, const std::string& digest) { out[prefix + field] = digest; };

    std::vector<double> lims;
    for (const auto& axis : grid.get_lims()) { lims.push_back(axis[0]); lims.push_back(axis[1]); }
    put("lims", digestReals(lims));
    const auto cells = grid.get_nCells();
    put("n_cells", digestInts(std::vector<unsigned int>(cells.begin(), cells.end())));
    put("cellsize", digestReals({grid.get_cellsize()}));

    std::vector<unsigned int> single, stacked;
    for (std::size_t i = 0; i < nQuery; ++i) single.push_back(grid.nearestObject(q.x[i], q.y[i], q.z[i]));
    put("nearest_object.point.single", digestInts(single));
    put("nearest_object.point.batch", digestInts(grid.nearestObject(q.x, q.y, q.z)));
    for (std::size_t i = 0; i < nQuery; ++i) {
      const auto found = grid.nearestObjects(nNearest, q.x[i], q.y[i], q.z[i]);
      stacked.insert(stacked.end(), found.begin(), found.end());
    }
    put("nearest_objects.point.single", digestInts(stacked));
    put("nearest_objects.point.batch", digestInts(grid.nearestObjects(nNearest, q.x, q.y, q.z)));

    for (const bool withMin : {false, true}) {
      const std::string tag = withMin ? "rmin" : "rmax";
      const double lo = withMin ? rmin : 0.;
      std::vector<unsigned int> close;
      std::vector<std::size_t> sizes, counts;
      for (std::size_t i = 0; i < nQuery; ++i) {
        const auto found = grid.closeObjects(q.x[i], q.y[i], q.z[i], rmax, lo);
        close.insert(close.end(), found.begin(), found.end());
        sizes.push_back(found.size());
        counts.push_back(grid.countObjects(q.x[i], q.y[i], q.z[i], rmax, lo));
      }
      put("close_objects.point." + tag + ".single", digestInts(close));
      put("close_objects.point." + tag + ".single_sizes", digestInts(sizes));
      const auto batch = grid.closeObjects(q.x, q.y, q.z, rmax, lo);
      put("close_objects.point." + tag + ".batch_indices", digestInts(batch.indices));
      put("close_objects.point." + tag + ".batch_offsets", digestInts(batch.offsets));
      put("count_objects.point." + tag + ".single", digestInts(counts));
      put("count_objects.point." + tag + ".batch", digestInts(grid.countObjects(q.x, q.y, q.z, rmax, lo)));
    }

    std::vector<std::uint8_t> flags;
    for (std::size_t i = 0; i < nQuery; ++i) flags.push_back(grid.contains(wide.x[i], wide.y[i], wide.z[i]));
    put("contains.single", digestFlags(flags));
    put("contains.batch", digestFlags(grid.contains(wide.x, wide.y, wide.z)));

    flags.clear();
    for (const unsigned int i : idxAll) flags.push_back(grid.isAlive(i));
    put("is_alive.single", digestFlags(flags));
    put("is_alive.batch", digestFlags(grid.isAlive(idxAll)));

    single.clear();
    stacked.clear();
    for (const unsigned int i : live) single.push_back(grid.nearestObject(i));
    put("nearest_object.index.single", digestInts(single));
    put("nearest_object.index.batch", digestInts(grid.nearestObject(live)));
    for (const unsigned int i : live) {
      const auto found = grid.nearestObjects(nNearest, i);
      stacked.insert(stacked.end(), found.begin(), found.end());
    }
    put("nearest_objects.index.single", digestInts(stacked));
    put("nearest_objects.index.batch", digestInts(grid.nearestObjects(nNearest, live)));

    for (const bool withMin : {false, true}) {
      const std::string tag = withMin ? "rmin" : "rmax";
      const double lo = withMin ? rmin : 0.;
      std::vector<unsigned int> close;
      std::vector<std::size_t> sizes, counts;
      for (const unsigned int i : live) {
        const auto found = grid.closeObjects(i, rmax, lo);
        close.insert(close.end(), found.begin(), found.end());
        sizes.push_back(found.size());
        counts.push_back(grid.countObjects(i, rmax, lo));
      }
      put("close_objects.index." + tag + ".single", digestInts(close));
      put("close_objects.index." + tag + ".single_sizes", digestInts(sizes));
      const auto batch = grid.closeObjects(live, rmax, lo);
      put("close_objects.index." + tag + ".batch_indices", digestInts(batch.indices));
      put("close_objects.index." + tag + ".batch_offsets", digestInts(batch.offsets));
      put("count_objects.index." + tag + ".single", digestInts(counts));
      put("count_objects.index." + tag + ".batch", digestInts(grid.countObjects(live, rmax, lo)));
    }
  }

}

namespace consumer {

  // ---------------------------------------------------------------- compute()

  std::map<std::string, std::string> computeHashes ()
  {
    std::map<std::string, std::string> out;
    std::uint64_t seed = 1;
    for (const Boundary& boundary : boundaries)
      for (const Regime& regime : regimes)
        addCase(out, boundary, regime, seed++);
    return out;
  }

  // ---------------------------------------------------------------- the reference file

  int compareWithReference (const std::string& path)
  {
    std::ifstream in(path);
    if (!in) {
      std::printf("cannot read %s\n", path.c_str());
      return 1;
    }
    std::stringstream text;
    text << in.rdbuf();
    const std::string json = text.str();

    std::map<std::string, std::string> expected;
    const std::regex entry("\"([a-z_.]+)\"\\s*:\\s*\"([0-9a-f]{64})\"");
    for (std::sregex_iterator it(json.begin(), json.end(), entry), end; it != end; ++it)
      expected[(*it)[1]] = (*it)[2];

    const auto got = computeHashes();
    std::size_t equal = 0, differ = 0, missing = 0;
    for (const auto& [key, digest] : expected) {
      const auto found = got.find(key);
      if (found == got.end()) { ++missing; std::printf("not computed: %s\n", key.c_str()); }
      else if (found->second != digest) { ++differ; std::printf("differs: %s\n", key.c_str()); }
      else ++equal;
    }
    std::size_t extra = 0;
    for (const auto& kv : got)
      if (expected.find(kv.first) == expected.end()) { ++extra; std::printf("not in the reference: %s\n", kv.first.c_str()); }

    std::printf("%zu hashes equal, %zu differ, %zu not computed, %zu not in the reference\n",
                equal, differ, missing, extra);
    return (equal > 0 && differ == 0 && missing == 0 && extra == 0) ? 0 : 1;
  }

}
