#include "meshsearch/MeshGrid.h"
#include "MeshGridWalk.h"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <string>

namespace {

  const double padding_factor = 1.e-6;

  const char* const axis_names[3] = {"X", "Y", "Z"};

  const unsigned int max_objects = std::numeric_limits<unsigned int>::max();

  const double periodic_tolerance = 1.e-12;

  const double periodic_slack = 0x1.4p-49;

  const double plain_slack = 0x1.ap-50;

  const unsigned int min_block = 4;

  bool checkedProduct (const std::uint64_t a, const std::uint64_t b, std::uint64_t& out)
  {
    if (a != 0 && b > std::numeric_limits<std::uint64_t>::max()/a) return false;
    out = a*b;
    return true;
  }

  struct PartNode {
    double dist_sq;
    unsigned int index;
    bool operator< (const PartNode& other) const
    {
      return dist_sq < other.dist_sq || (dist_sq == other.dist_sq && index < other.index);
    }
  };

  const unsigned int sorted_limit = 56;

  const double no_threshold = std::numeric_limits<double>::infinity();

  class SortedKeep {
  public:
    double T = no_threshold;
    explicit SortedKeep (const unsigned int N) : m_N(N) { m_a.reserve(N); }
    void offer (const double d, const unsigned int idx)
    {
      const PartNode node = {d, idx};
      size_t pos = m_a.size();
      if (pos < m_N) m_a.push_back(node);
      else {
        if (!(node < m_a[pos-1])) return;
        --pos;
      }
      PartNode* a = m_a.data();
      while (pos > 0 && node < a[pos-1]) { a[pos] = a[pos-1]; --pos; }
      a[pos] = node;
      if (m_a.size() == m_N) T = a[m_N-1].dist_sq;
    }
    void finish (std::vector<unsigned int>& out) const
    {
      out.resize(m_a.size());
      for (size_t i=0; i<m_a.size(); ++i) out[i] = m_a[i].index;
    }
  private:
    std::vector<PartNode> m_a;
    size_t m_N;
  };

  class BufferKeep {
  public:
    double T = no_threshold;
    explicit BufferKeep (const unsigned int N) : m_N(N), m_cap(2*size_t(N)) { m_b.reserve(m_cap); }
    void offer (const double d, const unsigned int idx)
    {
      m_b.push_back({d, idx});
      const size_t n = m_b.size();
      if (n == m_N && T == no_threshold) {
        double mx = m_b[0].dist_sq;
        for (size_t i=1; i<n; ++i) mx = (m_b[i].dist_sq > mx) ? m_b[i].dist_sq : mx;
        T = mx;
      }
      else if (n == m_cap) prune();
    }
    void finish (std::vector<unsigned int>& out)
    {
      if (m_b.size() > m_N) std::nth_element(m_b.begin(), m_b.begin()+(m_N-1), m_b.end());
      const size_t n = std::min(m_b.size(), m_N);
      std::sort(m_b.begin(), m_b.begin()+n);
      out.resize(n);
      for (size_t i=0; i<n; ++i) out[i] = m_b[i].index;
    }
  private:
    void prune ()
    {
      std::nth_element(m_b.begin(), m_b.begin()+(m_N-1), m_b.end());
      m_b.resize(m_N);
      T = m_b[m_N-1].dist_sq;
    }
    std::vector<PartNode> m_b;
    size_t m_N, m_cap;
  };

  bool inBox (const std::array<unsigned int, 3>& nCells, const Lims& lims,
              const double X, const double Y, const double Z)
  {
    return nCells[0] != 0
      && X >= lims[0][0] && X <= lims[0][1]
      && Y >= lims[1][0] && Y <= lims[1][1]
      && Z >= lims[2][0] && Z <= lims[2][1];
  }

}


// ===========================================================================


meshsearch::Error::Error (const std::string& what)
  : std::runtime_error(what) {}


// ===========================================================================


meshsearch::IndexError::IndexError (const std::string& what)
  : Error(what) {}


// ===========================================================================


meshsearch::MeshGrid::MeshGrid (const std::vector<double>& X,
                                const std::vector<double>& Y,
                                const std::vector<double>& Z,
                                const double cellsize,
                                const Options& opt)
{
  if (X.size() != Y.size() || X.size() != Z.size())
    throw Error("the coordinate vectors differ in length");
  build(X.data(), Y.data(), Z.data(), 1, X.size(), cellsize, opt);
}


// ===========================================================================


meshsearch::MeshGrid::MeshGrid (const std::vector<double>& X,
                                const std::vector<double>& Y,
                                const std::vector<double>& Z,
                                const double cellsize)
  : MeshGrid(X, Y, Z, cellsize, Options())
{}


// ===========================================================================


meshsearch::MeshGrid::MeshGrid (const double* const X, const double* const Y, const double* const Z,
                                const std::size_t n, const double cellsize, const Options& opt)
{
  if (n > 0 && (X == nullptr || Y == nullptr || Z == nullptr))
    throw Error("a coordinate array is a null pointer");
  build(X, Y, Z, 1, n, cellsize, opt);
}


// ===========================================================================


meshsearch::MeshGrid::MeshGrid (const double* const X, const double* const Y, const double* const Z,
                                const std::size_t n, const double cellsize)
  : MeshGrid(X, Y, Z, n, cellsize, Options())
{}


// ===========================================================================


meshsearch::MeshGrid::MeshGrid (const double* const XYZ, const std::size_t n, const double cellsize,
                                const Options& opt)
{
  if (n > 0 && XYZ == nullptr)
    throw Error("the coordinate array is a null pointer");
  build(XYZ, n > 0 ? XYZ+1 : XYZ, n > 0 ? XYZ+2 : XYZ, 3, n, cellsize, opt);
}


// ===========================================================================


meshsearch::MeshGrid::MeshGrid (const double* const XYZ, const std::size_t n, const double cellsize)
  : MeshGrid(XYZ, n, cellsize, Options())
{}


// ===========================================================================


void meshsearch::MeshGrid::build (const double* const X, const double* const Y, const double* const Z,
                                  const size_t stride, const size_t n, const double cellsize, const Options& opt)
{
  if (!(std::isfinite(cellsize) && cellsize > 0.))
    throw Error("cellsize must be positive and finite");
  if (!std::isfinite(1./cellsize))
    throw Error("cellsize is too small: its reciprocal overflows a double");
  if (n > max_objects)
    throw Error("too many objects: at most 4294967295 are supported");

  const double* const axes[3] = {X, Y, Z};
  double low[3] = {0., 0., 0.}, high[3] = {0., 0., 0.};
  for (int i=0; i<3 && n > 0; ++i) {
    const double* const p = axes[i];
    double lo_i = p[0], hi_i = p[0];
    for (size_t k=0; k<n; ++k) {
      const double v = p[k*stride];
      if (!std::isfinite(v))
        throw Error(std::string(axis_names[i])+" coordinate "+std::to_string(k)+" is not finite");
      if (v < lo_i) lo_i = v;
      if (!(v < hi_i)) hi_i = v;
    }
    low[i] = lo_i;
    high[i] = hi_i;
  }

  const bool any_periodic = opt.periodic[0] || opt.periodic[1] || opt.periodic[2];

  double lo[3], hi[3];

  if (!opt.limits) {
    if (any_periodic)
      throw Error("periodic axes require explicit limits");
    if (n == 0)
      throw Error("an empty set of coordinates requires explicit limits");

    for (int i=0; i<3; ++i) {
      const double pad = padding_factor*(high[i]-low[i]);
      lo[i] = low[i]-pad;
      hi[i] = high[i]+pad;
    }
  }
  else {
    const auto& limits = *opt.limits;

    for (int i=0; i<3; ++i) {
      if (!std::isfinite(limits[i][0]) || !std::isfinite(limits[i][1]))
        throw Error("the limits must be finite");
      if (limits[i][0] > limits[i][1])
        throw Error(std::string(axis_names[i])+" limits are inverted (lo > hi)");
    }

    if (n > 0) {
      for (int i=0; i<3; ++i)
        if (low[i] < limits[i][0] || high[i] > limits[i][1])
          throw Error(std::string(axis_names[i])+" coordinate outside the limits");
    }

    for (int i=0; i<3; ++i) {
      lo[i] = limits[i][0];
      hi[i] = limits[i][1];
    }
  }

  double period[3] = {0., 0., 0.};
  double ratio[3] = {0., 0., 0.};
  double side = cellsize;
  unsigned int cells_per_period = 0;

  if (any_periodic) {
    double shortest = std::numeric_limits<double>::infinity();
    for (int i=0; i<3; ++i) {
      if (!opt.periodic[i]) continue;
      period[i] = hi[i]-lo[i];
      if (!(period[i] >= tiny_sq))
        throw Error(std::string(axis_names[i])+" is periodic but its period is below 2^-1000");
      if (!(std::fabs(lo[i])+std::fabs(hi[i])+4.*period[i] <= huge_sq))
        throw Error(std::string(axis_names[i])+" is periodic but its limits are too large for the period to be shifted");
      shortest = std::min(shortest, period[i]);
    }

    for (int i=0; i<3; ++i) {
      if (!opt.periodic[i]) continue;
      ratio[i] = std::nearbyint(period[i]/shortest);
      if (!(ratio[i] >= 1.) || !(std::fabs(period[i]-ratio[i]*shortest) <= periodic_tolerance*period[i]))
        throw Error("the periodic sides must be integer multiples of the shortest one");
    }

    double n = std::ceil(shortest/cellsize);
    if (!(n >= 1.)) n = 1.;
    if (!(n <= double(std::numeric_limits<int>::max())))
      throw Error("the grid would need more than 2147483647 cells along a periodic axis");
    side = shortest/n;
    if (side > cellsize) {
      n += 1.;
      if (!(n <= double(std::numeric_limits<int>::max())))
        throw Error("the grid would need more than 2147483647 cells along a periodic axis");
      side = shortest/n;
    }
    if (!std::isfinite(1./side))
      throw Error("the cell side of a periodic grid is too small: its reciprocal overflows a double");
    cells_per_period = static_cast<unsigned int>(n);
  }

  std::array<unsigned int, 3> nCells;
  for (int i=0; i<3; ++i) {
    if (opt.periodic[i]) {
      const double n = ratio[i]*double(cells_per_period);
      if (!(n <= double(std::numeric_limits<int>::max())))
        throw Error("the grid would need more than 2147483647 cells along "+std::string(axis_names[i]));
      nCells[i] = static_cast<unsigned int>(n);
      continue;
    }
    const double n = std::ceil((hi[i]-lo[i])/side);
    if (!(n <= double(std::numeric_limits<int>::max())))
      throw Error("the grid would need more than 2147483647 cells along "+std::string(axis_names[i]));
    nCells[i] = (n >= 1.) ? static_cast<unsigned int>(n) : 1;
  }

  double grownLo[3], grownHi[3];
  for (int i=0; i<3; ++i) {
    if (opt.periodic[i]) {
      grownLo[i] = lo[i];
      grownHi[i] = hi[i];
      continue;
    }

    const double range = hi[i]-lo[i];
    double grid_span = nCells[i]*side;
    double offset = (grid_span-range)/2.;
    grownLo[i] = lo[i]-offset;
    grownHi[i] = hi[i]+offset;

    if (!(grownLo[i] <= lo[i] && grownHi[i] >= hi[i])) {
      if (nCells[i] >= static_cast<unsigned int>(std::numeric_limits<int>::max()))
        throw Error("the grid would need more than 2147483647 cells along "+std::string(axis_names[i]));
      nCells[i]++;
      grid_span = nCells[i]*side;
      offset = (grid_span-range)/2.;
      grownLo[i] = lo[i]-offset;
      grownHi[i] = hi[i]+offset;
    }

    if (!std::isfinite(grownLo[i]) || !std::isfinite(grownHi[i]))
      throw Error("the box is too large to represent");
  }

  const double extent[3] = {grownHi[0]-grownLo[0], grownHi[1]-grownLo[1], grownHi[2]-grownLo[2]};
  const double diagonal_sq = extent[0]*extent[0]+extent[1]*extent[1]+extent[2]*extent[2];
  if (!std::isfinite(diagonal_sq))
    throw Error("the box is too large: its squared diagonal overflows a double");

  const std::uint64_t nx = nCells[0], ny = nCells[1], nz = nCells[2];
  const char* const too_many_cells = "the grid would need more cells than 64-bit sizes can count or address";

  std::uint64_t total = 0, entries = 0;
  if (!checkedProduct(nx, ny, total) || !checkedProduct(total, nz, total) || !checkedProduct(total, 8, entries))
    throw Error(too_many_cells);
  if (total >= std::vector<size_t>().max_size() || total > std::vector<CellBlock>().max_size()
      || entries > std::vector<MirrorEntry>().max_size())
    throw Error(too_many_cells);

  double omega[3] = {0., 0., 0.};
  double slack_axis[3] = {0., 0., 0.};
  double slack = 0.;
  if (any_periodic) {
    double sum = 0.;
    for (int i=0; i<3; ++i) {
      const double span = double(nCells[i])*side;
      double err;
      if (opt.periodic[i]) {
        omega[i] = (std::fabs(period[i]-span)+0x1p-52*span)*pad_factor;
        err = periodic_slack*span+2.*omega[i];
        slack_axis[i] = err;
      }
      else err = plain_slack*span;
      const double cells = err/side;
      sum += cells*cells;
    }
    slack = std::sqrt(sum)*pad_factor;
  }

  m_cellsize = side;
  m_nCells = nCells;
  m_lims = {{{{grownLo[0], grownHi[0]}}, {{grownLo[1], grownHi[1]}}, {{grownLo[2], grownHi[2]}}}};
  m_periodic = opt.periodic;
  m_periodic_any = any_periodic;
  for (int i=0; i<3; ++i) {
    m_period[i] = period[i];
    m_omega[i] = omega[i];
    m_slack_axis[i] = slack_axis[i];
  }
  m_slack = slack;

  const int nC[3] = {static_cast<int>(m_nCells[0]), static_cast<int>(m_nCells[1]), static_cast<int>(m_nCells[2])};
  int first[3], last[3];
  std::uint64_t reach[3];
  for (int i=0; i<3; ++i) {
    first[i] = m_periodic[i] ? -(nC[i]/2) : -nC[i];
    last[i] = m_periodic[i] ? static_cast<int>((std::int64_t(nC[i])+1)/2) : nC[i];
    reach[i] = m_periodic[i] ? std::uint64_t(nC[i]/2) : std::uint64_t(nC[i]);
  }

  const std::uint64_t sum_sq = reach[0]*reach[0]+reach[1]*reach[1]+reach[2]*reach[2];
  const unsigned int dim_mask = static_cast<unsigned int>
    (std::ceil(std::sqrt(3.)+std::sqrt(double(sum_sq))));

  auto table = std::make_shared<MirrorTable>();
  table->negMax = m_periodic[0] ? nC[0]/2 : nC[0]-1;
  table->posMax = m_periodic[0] ? (nC[0]-1)/2 : nC[0]-1;

  std::vector<std::uint64_t> per_shell(dim_mask, 0);
  const int far[3] = {table->negMax, std::max(-first[1], last[1]-1), std::max(-first[2], last[2]-1)};
  for (int a=0; a<=far[0]; ++a) {
    const std::uint64_t dx = (a > 0) ? a-1 : 0;
    for (int b=0; b<=far[1]; ++b) {
      const std::uint64_t wb = (b == 0) ? 1 : std::uint64_t(-b >= first[1])+std::uint64_t(b < last[1]);
      const std::uint64_t dy = (b > 0) ? b-1 : 0;
      const std::uint64_t dxy2 = dx*dx+dy*dy;
      for (int c=0; c<=far[2]; ++c) {
        const std::uint64_t wc = (c == 0) ? wb : wb*(std::uint64_t(-c >= first[2])+std::uint64_t(c < last[2]));
        const std::uint64_t dz = (c > 0) ? c-1 : 0;
        const std::uint64_t sum = dxy2+dz*dz;
        std::uint64_t root = static_cast<std::uint64_t>(std::floor(std::sqrt(double(sum))));
        while (root*root > sum) --root;
        while ((root+1)*(root+1) <= sum) ++root;
        if (root < dim_mask) per_shell[static_cast<size_t>(root)] += wc;
      }
    }
  }

  table->shells.resize(dim_mask);
  table->runs.resize(dim_mask);
  for (size_t s=0; s<dim_mask; ++s) table->shells[s].reserve(static_cast<size_t>(per_shell[s]));

  for (int a=0; a<=table->negMax; ++a) {
    const std::uint64_t dx = (a > 0) ? a-1 : 0;
    const std::uint64_t dx2 = dx*dx;
    for (int j=first[1]; j<last[1]; ++j) {
      const int abs_j = std::abs(j);
      const std::uint64_t dy = (abs_j > 0) ? abs_j-1 : 0;
      const std::uint64_t dy2 = dy*dy;
      for (int k=first[2]; k<last[2]; ++k) {
        const int abs_k = std::abs(k);
        const std::uint64_t dz = (abs_k > 0) ? abs_k-1 : 0;
        const std::uint64_t sum = dx2+dy2+dz*dz;
        std::uint64_t root = static_cast<std::uint64_t>(std::floor(std::sqrt(double(sum))));
        while (root*root > sum) --root;
        while ((root+1)*(root+1) <= sum) ++root;
        if (root < dim_mask) {
          const size_t s = static_cast<size_t>(root);
          auto& shell = table->shells[s];
          auto& starts = table->runs[s];
          if (starts.empty() || starts.back().a != a) starts.push_back({shell.size(), a});
          shell.push_back({j, k});
        }
      }
    }
  }

  for (size_t s=0; s<dim_mask; ++s) {
    table->runs[s].push_back({table->shells[s].size(), 0});
    table->runs[s].shrink_to_fit();
  }

  m_table = table;

  const size_t total_cells = static_cast<size_t>(total);
  m_cells.assign(total_cells, CellBlock{0, 0, 0});

  m_toInternal.resize(n);

  for (size_t i=0; i<n; ++i) {
    const size_t at = i*stride;
    const auto coords = locate(m_lims, m_nCells, m_cellsize, X[at], Y[at], Z[at]);
    const size_t cell = getLinearIndex(coords[0], coords[1], coords[2]);
    m_toInternal[i] = cell;
    m_cells[cell].cap++;
  }

  size_t start = 0;
  for (auto& block : m_cells) {
    block.start = start;
    start += block.cap;
  }

  m_X.resize(n);
  m_Y.resize(n);
  m_Z.resize(n);
  m_toPublic.resize(n);

  for (size_t i=0; i<n; ++i) {
    CellBlock& block = m_cells[m_toInternal[i]];
    const size_t slot = block.start+block.count++;
    const size_t at = i*stride;
    m_X[slot] = X[at];
    m_Y[slot] = Y[at];
    m_Z[slot] = Z[at];
    m_toPublic[slot] = static_cast<unsigned int>(i);
    m_toInternal[i] = slot;
  }

  m_alive.assign(n, 1);
  m_nObjects = static_cast<unsigned int>(n);
  wholeCount();
}


// ===========================================================================


size_t meshsearch::MeshGrid::getLinearIndex (const unsigned int ix, const unsigned int iy, const unsigned int iz) const
{
  return size_t(ix)*size_t(m_nCells[1])*size_t(m_nCells[2])+size_t(iy)*size_t(m_nCells[2])+size_t(iz);
}


// ===========================================================================


unsigned int meshsearch::MeshGrid::get_nObjects () const
{
  return m_nObjects;
}


// ===========================================================================


bool meshsearch::MeshGrid::isAlive (const unsigned int index) const
{
  return index < m_alive.size() && m_alive[index] != 0;
}


// ===========================================================================


bool meshsearch::MeshGrid::contains (const double X, const double Y, const double Z) const
{
  return inBox(m_nCells, m_lims, X, Y, Z);
}


// ===========================================================================


std::vector<std::uint8_t> meshsearch::MeshGrid::contains (const std::vector<double>& X,
                                                          const std::vector<double>& Y,
                                                          const std::vector<double>& Z) const
{
  std::vector<std::uint8_t> out;
  contains(X, Y, Z, out);
  return out;
}


// ===========================================================================


void meshsearch::MeshGrid::contains (const std::vector<double>& X,
                                     const std::vector<double>& Y,
                                     const std::vector<double>& Z,
                                     std::vector<std::uint8_t>& out) const
{
  if (X.size() != Y.size() || X.size() != Z.size())
    throw Error("the coordinate vectors differ in length");
  out.clear();
  out.reserve(X.size());
  for (size_t i=0; i<X.size(); ++i) out.push_back(inBox(m_nCells, m_lims, X[i], Y[i], Z[i]) ? 1 : 0);
}


// ===========================================================================


std::array<std::array<double,2>,3> meshsearch::MeshGrid::get_lims () const
{
  return m_lims;
}


// ===========================================================================


std::array<unsigned int, 3> meshsearch::MeshGrid::get_nCells () const
{
  return m_nCells;
}


// ===========================================================================


double meshsearch::MeshGrid::get_cellsize () const
{
  return m_cellsize;
}


// ===========================================================================


std::array<bool, 3> meshsearch::MeshGrid::get_periodic () const
{
  return m_periodic;
}




// ===========================================================================


unsigned int meshsearch::MeshGrid::nearestObjectPeriodic (double X, double Y, double Z, const unsigned int* index) const
{
  size_t self = no_slot;
  if (index) {
    checkIndex(m_alive, *index);
    if (m_nObjects < 2) throw Error("no other object remains in the grid");
    self = m_toInternal[*index];
    X = m_X[self];
    Y = m_Y[self];
    Z = m_Z[self];
  }
  const auto target = locate(m_lims, m_nCells, m_cellsize, X, Y, Z);
  if (!index && m_nObjects == 0) throw Error("the grid holds no objects");

  double min_dist_sq = std::numeric_limits<double>::max();
  size_t finalSlot = no_slot;

  walkPeriodic(target, X, Y, Z, 0., [&] { return min_dist_sq; },
               [&] (const size_t first, const size_t k, const double dist_sq) {
                 if (first+k == self) return;
                 if (__builtin_expect(finalSlot == no_slot || dist_sq < min_dist_sq, 0)) {
                   min_dist_sq = dist_sq;
                   finalSlot = first+k;
                 }
               });

  if (finalSlot == no_slot)
    throw Error("no object found");

  return m_toPublic[finalSlot];
}


// ===========================================================================


void meshsearch::MeshGrid::nearestObjectsPeriodic (std::vector<unsigned int>& out, const unsigned int N,
                                                    double X, double Y, double Z,
                                                    const unsigned int* index) const
{
  size_t self = no_slot;
  if (index) {
    checkIndex(m_alive, *index);
    if (N >= m_nObjects) throw Error("N is larger than the number of available neighbours");
    if (N == 0) {
      out.clear();
      return;
    }
    self = m_toInternal[*index];
    X = m_X[self];
    Y = m_Y[self];
    Z = m_Z[self];
  }
  const auto target = locate(m_lims, m_nCells, m_cellsize, X, Y, Z);
  if (!index) {
    if (N > m_nObjects) throw Error("N is larger than the number of objects");
  }
  out.clear();
  if (N == 0) return;

  auto walk = [&] (auto& pq)
  {
    walkPeriodic(target, X, Y, Z, 0., [&] { return pq.T; },
                 [&] (const size_t first, const size_t k, const double dist_sq) {
                   if (first+k != self && dist_sq <= pq.T) pq.offer(dist_sq, m_toPublic[first+k]);
                 });
  };

  if (N <= sorted_limit) {
    SortedKeep pq(N);
    walk(pq);
    pq.finish(out);
  }
  else {
    BufferKeep pq(N);
    walk(pq);
    pq.finish(out);
  }
}


// ===========================================================================


void meshsearch::MeshGrid::closeObjectsPeriodic (std::vector<unsigned int>& out,
                                                  double X, double Y, double Z,
                                                  const double Rmax, const double Rmin,
                                                  const unsigned int* index) const
{
  size_t self = no_slot;
  std::array<unsigned int, 3> target;
  if (index) {
    checkIndex(m_alive, *index);
    checkRadii(Rmax, Rmin);
    self = m_toInternal[*index];
    X = m_X[self];
    Y = m_Y[self];
    Z = m_Z[self];
    target = locate(m_lims, m_nCells, m_cellsize, X, Y, Z);
  }
  else {
    target = locate(m_lims, m_nCells, m_cellsize, X, Y, Z);
    checkRadii(Rmax, Rmin);
  }

  const double Rmax_sq = Rmax*Rmax;
  const double Rmin_sq = Rmin*Rmin;

  std::vector<unsigned int> found;
  found.swap(out);
  found.clear();

  walkPeriodic(target, X, Y, Z, Rmin, [&] { return Rmax_sq; },
               CloseVisit<true, close_dense>(found, m_toPublic.data(), self, Rmax_sq, Rmin_sq));

  out.swap(found);
}






// ===========================================================================


unsigned int meshsearch::MeshGrid::nearestObject (const double X, const double Y, const double Z) const
{
  if (m_periodic_any) return nearestObjectPeriodic(X, Y, Z, nullptr);

  const auto target = locate(m_lims, m_nCells, m_cellsize, X, Y, Z);
  if (m_nObjects == 0) throw Error("the grid holds no objects");

  const int targetX = static_cast<int>(target[0]);
  const int targetY = static_cast<int>(target[1]);
  const int targetZ = static_cast<int>(target[2]);

  const CellFaces faces = cellFaces(m_lims, m_nCells, m_cellsize);
  StepWindow window = plainWindow(faces, target, m_nCells, X, Y, Z);

  double min_dist_sq = std::numeric_limits<double>::max();
  size_t finalSlot = no_slot;
  unsigned int maskInd = 0;

  while (maskInd < m_table->shells.size()) {
    if (shellBeyond(maskInd, m_cellsize, min_dist_sq)) break;
    window.update(min_dist_sq, true);

    MirrorSegments<MirrorTable> segments(*m_table, maskInd, window);
    while (segments.next()) {
      const std::int64_t i = segments.i;
      for (const MirrorEntry* entry=segments.begin; entry!=segments.end; ++entry) {
        if (!segments.holds(*entry)) continue;
        const std::int64_t currX = std::int64_t(targetX)+i;
        const std::int64_t currY = std::int64_t(targetY)+entry->j;
        const std::int64_t currZ = std::int64_t(targetZ)+entry->k;
        assert(insideBox(m_nCells, currX, currY, currZ));
        const CellBlock& block = m_cells[getLinearIndex(static_cast<unsigned int>(currX), static_cast<unsigned int>(currY), static_cast<unsigned int>(currZ))];
        if (block.count == 0 || cellBeyond(faces, currX, currY, currZ, X, Y, Z, min_dist_sq)) continue;
        const size_t first = block.start;
        scanBlock(m_X.data()+first, m_Y.data()+first, m_Z.data()+first, block.count, X, Y, Z,
                  [&] (const size_t k, const double dist_sq) {
                    if (__builtin_expect(finalSlot == no_slot || dist_sq < min_dist_sq, 0)) {
                      min_dist_sq = dist_sq;
                      finalSlot = first+k;
                    }
                  });
      }
    }
    maskInd++;
  }

  if (finalSlot == no_slot)
    throw Error("no object found");

  return m_toPublic[finalSlot];
}


// ===========================================================================


unsigned int meshsearch::MeshGrid::nearestObject (const unsigned int index) const
{
  if (m_periodic_any) return nearestObjectPeriodic(0., 0., 0., &index);

  checkIndex(m_alive, index);
  if (m_nObjects < 2) throw Error("no other object remains in the grid");

  const size_t self = m_toInternal[index];
  const double X = m_X[self];
  const double Y = m_Y[self];
  const double Z = m_Z[self];

  const auto target = locate(m_lims, m_nCells, m_cellsize, X, Y, Z);
  const int targetX = static_cast<int>(target[0]);
  const int targetY = static_cast<int>(target[1]);
  const int targetZ = static_cast<int>(target[2]);

  const CellFaces faces = cellFaces(m_lims, m_nCells, m_cellsize);
  StepWindow window = plainWindow(faces, target, m_nCells, X, Y, Z);

  double min_dist_sq = std::numeric_limits<double>::max();
  size_t finalSlot = no_slot;
  unsigned int maskInd = 0;

  while (maskInd < m_table->shells.size()) {
    if (shellBeyond(maskInd, m_cellsize, min_dist_sq)) break;
    window.update(min_dist_sq, true);

    MirrorSegments<MirrorTable> segments(*m_table, maskInd, window);
    while (segments.next()) {
      const std::int64_t i = segments.i;
      for (const MirrorEntry* entry=segments.begin; entry!=segments.end; ++entry) {
        if (!segments.holds(*entry)) continue;
        const std::int64_t currX = std::int64_t(targetX)+i;
        const std::int64_t currY = std::int64_t(targetY)+entry->j;
        const std::int64_t currZ = std::int64_t(targetZ)+entry->k;
        assert(insideBox(m_nCells, currX, currY, currZ));
        const CellBlock& block = m_cells[getLinearIndex(static_cast<unsigned int>(currX), static_cast<unsigned int>(currY), static_cast<unsigned int>(currZ))];
        if (block.count == 0 || cellBeyond(faces, currX, currY, currZ, X, Y, Z, min_dist_sq)) continue;
        const size_t first = block.start;
        scanBlock(m_X.data()+first, m_Y.data()+first, m_Z.data()+first, block.count, X, Y, Z,
                  [&] (const size_t k, const double dist_sq) {
                    if (first+k == self) return;
                    if (__builtin_expect(finalSlot == no_slot || dist_sq < min_dist_sq, 0)) {
                      min_dist_sq = dist_sq;
                      finalSlot = first+k;
                    }
                  });
      }
    }
    maskInd++;
  }

  if (finalSlot == no_slot)
    throw Error("no object found");

  return m_toPublic[finalSlot];
}


// ===========================================================================


std::vector<unsigned int> meshsearch::MeshGrid::nearestObjects (const unsigned int N,
                                                                const double X, const double Y, const double Z) const
{
  std::vector<unsigned int> out;
  nearestObjects(N, X, Y, Z, out);
  return out;
}


// ===========================================================================


std::vector<unsigned int> meshsearch::MeshGrid::nearestObjects (const unsigned int N,
                                                                const unsigned int index) const
{
  std::vector<unsigned int> out;
  nearestObjects(N, index, out);
  return out;
}


// ===========================================================================


void meshsearch::MeshGrid::nearestObjects (const unsigned int N, const double X, const double Y, const double Z,
                                           std::vector<unsigned int>& out) const
{
  if (m_periodic_any) return nearestObjectsPeriodic(out, N, X, Y, Z, nullptr);

  const auto target = locate(m_lims, m_nCells, m_cellsize, X, Y, Z);
  if (N > m_nObjects) throw Error("N is larger than the number of objects");
  out.clear();
  if (N == 0) return;

  const int targetX = static_cast<int>(target[0]);
  const int targetY = static_cast<int>(target[1]);
  const int targetZ = static_cast<int>(target[2]);

  const CellFaces faces = cellFaces(m_lims, m_nCells, m_cellsize);
  StepWindow window = plainWindow(faces, target, m_nCells, X, Y, Z);

  auto walk = [&] (auto& pq)
  {
    unsigned int maskInd = 0;

    while (maskInd < m_table->shells.size()) {
      if (shellBeyond(maskInd, m_cellsize, pq.T)) break;
      window.update(pq.T, true);

      MirrorSegments<MirrorTable> segments(*m_table, maskInd, window);
      while (segments.next()) {
        const std::int64_t i = segments.i;
        for (const MirrorEntry* entry=segments.begin; entry!=segments.end; ++entry) {
          if (!segments.holds(*entry)) continue;
          const std::int64_t currX = std::int64_t(targetX)+i;
          const std::int64_t currY = std::int64_t(targetY)+entry->j;
          const std::int64_t currZ = std::int64_t(targetZ)+entry->k;
          assert(insideBox(m_nCells, currX, currY, currZ));
          const CellBlock& block = m_cells[getLinearIndex(static_cast<unsigned int>(currX), static_cast<unsigned int>(currY), static_cast<unsigned int>(currZ))];
          if (block.count == 0 || cellBeyond(faces, currX, currY, currZ, X, Y, Z, pq.T)) continue;
          const size_t first = block.start;
          const unsigned int* pub = m_toPublic.data()+first;
          scanBlock(m_X.data()+first, m_Y.data()+first, m_Z.data()+first, block.count, X, Y, Z,
                    [&] (const size_t k, const double dist_sq) {
                      if (dist_sq <= pq.T) pq.offer(dist_sq, pub[k]);
                    });
        }
      }
      maskInd++;
    }
  };

  if (N <= sorted_limit) {
    SortedKeep pq(N);
    walk(pq);
    pq.finish(out);
  }
  else {
    BufferKeep pq(N);
    walk(pq);
    pq.finish(out);
  }
}


// ===========================================================================


void meshsearch::MeshGrid::nearestObjects (const unsigned int N, const unsigned int index,
                                           std::vector<unsigned int>& out) const
{
  if (m_periodic_any) return nearestObjectsPeriodic(out, N, 0., 0., 0., &index);

  checkIndex(m_alive, index);
  if (N >= m_nObjects) throw Error("N is larger than the number of available neighbours");
  out.clear();
  if (N == 0) return;

  const size_t self = m_toInternal[index];
  const double X = m_X[self];
  const double Y = m_Y[self];
  const double Z = m_Z[self];

  const auto target = locate(m_lims, m_nCells, m_cellsize, X, Y, Z);
  const int targetX = static_cast<int>(target[0]);
  const int targetY = static_cast<int>(target[1]);
  const int targetZ = static_cast<int>(target[2]);

  const CellFaces faces = cellFaces(m_lims, m_nCells, m_cellsize);
  StepWindow window = plainWindow(faces, target, m_nCells, X, Y, Z);

  auto walk = [&] (auto& pq)
  {
    unsigned int maskInd = 0;

    while (maskInd < m_table->shells.size()) {
      if (shellBeyond(maskInd, m_cellsize, pq.T)) break;
      window.update(pq.T, true);

      MirrorSegments<MirrorTable> segments(*m_table, maskInd, window);
      while (segments.next()) {
        const std::int64_t i = segments.i;
        for (const MirrorEntry* entry=segments.begin; entry!=segments.end; ++entry) {
          if (!segments.holds(*entry)) continue;
          const std::int64_t currX = std::int64_t(targetX)+i;
          const std::int64_t currY = std::int64_t(targetY)+entry->j;
          const std::int64_t currZ = std::int64_t(targetZ)+entry->k;
          assert(insideBox(m_nCells, currX, currY, currZ));
          const CellBlock& block = m_cells[getLinearIndex(static_cast<unsigned int>(currX), static_cast<unsigned int>(currY), static_cast<unsigned int>(currZ))];
          if (block.count == 0 || cellBeyond(faces, currX, currY, currZ, X, Y, Z, pq.T)) continue;
          const size_t first = block.start;
          const unsigned int* pub = m_toPublic.data()+first;
          scanBlock(m_X.data()+first, m_Y.data()+first, m_Z.data()+first, block.count, X, Y, Z,
                    [&] (const size_t k, const double dist_sq) {
                      if (first+k != self && dist_sq <= pq.T) pq.offer(dist_sq, pub[k]);
                    });
        }
      }
      maskInd++;
    }
  };

  if (N <= sorted_limit) {
    SortedKeep pq(N);
    walk(pq);
    pq.finish(out);
  }
  else {
    BufferKeep pq(N);
    walk(pq);
    pq.finish(out);
  }
}


// ===========================================================================


std::vector<unsigned int> meshsearch::MeshGrid::closeObjects (const double X, const double Y, const double Z,
                                                              const double Rmax, const double Rmin) const
{
  std::vector<unsigned int> out;
  closeObjects(X, Y, Z, Rmax, Rmin, out);
  return out;
}


// ===========================================================================


std::vector<unsigned int> meshsearch::MeshGrid::closeObjects (const unsigned int index,
                                                              const double Rmax, const double Rmin) const
{
  std::vector<unsigned int> out;
  closeObjects(index, Rmax, Rmin, out);
  return out;
}


// ===========================================================================


void meshsearch::MeshGrid::closeObjects (const double X, const double Y, const double Z,
                                         const double Rmax, const double Rmin,
                                         std::vector<unsigned int>& out) const
{
  if (Rmax >= m_closeFrom) return closeWhole(X, Y, Z, Rmax, Rmin, out);
  if (m_periodic_any) return closeObjectsPeriodic(out, X, Y, Z, Rmax, Rmin, nullptr);

  const auto target = locate(m_lims, m_nCells, m_cellsize, X, Y, Z);
  checkRadii(Rmax, Rmin);

  const double Rmax_sq = Rmax*Rmax;
  const double Rmin_sq = Rmin*Rmin;

  const int targetX = static_cast<int>(target[0]);
  const int targetY = static_cast<int>(target[1]);
  const int targetZ = static_cast<int>(target[2]);

  const CellFaces faces = cellFaces(m_lims, m_nCells, m_cellsize);
  StepWindow window = plainWindow(faces, target, m_nCells, X, Y, Z);

  const unsigned int nShells = static_cast<unsigned int>(m_table->shells.size());
  const unsigned int min_mask_idx = firstShell(faces, nShells, Rmin, Rmin_sq);

  std::vector<unsigned int> found;
  found.swap(out);
  found.clear();

  for (unsigned int maskInd=min_mask_idx; maskInd<nShells; maskInd++) {
    if (shellBeyond(maskInd, m_cellsize, Rmax_sq)) break;
    window.update(Rmax_sq, true);

    MirrorSegments<MirrorTable> segments(*m_table, maskInd, window);
    while (segments.next()) {
      const std::int64_t i = segments.i;
      for (const MirrorEntry* entry=segments.begin; entry!=segments.end; ++entry) {
        if (!segments.holds(*entry)) continue;
        const std::int64_t currX = std::int64_t(targetX)+i;
        const std::int64_t currY = std::int64_t(targetY)+entry->j;
        const std::int64_t currZ = std::int64_t(targetZ)+entry->k;
        assert(insideBox(m_nCells, currX, currY, currZ));
        const CellBlock& block = m_cells[getLinearIndex(static_cast<unsigned int>(currX), static_cast<unsigned int>(currY), static_cast<unsigned int>(currZ))];
        if (block.count == 0 || cellBeyond(faces, currX, currY, currZ, X, Y, Z, Rmax_sq)) continue;
        const size_t first = block.start;
        const unsigned int* pub = m_toPublic.data()+first;
        if (block.count < close_dense) {
          scanBlock(m_X.data()+first, m_Y.data()+first, m_Z.data()+first, block.count, X, Y, Z,
                    [&] (const size_t k, const double dist_sq) {
                      if (dist_sq <= Rmax_sq && dist_sq >= Rmin_sq) found.push_back(pub[k]);
                    });
          continue;
        }
        const size_t base = found.size();
        found.resize(base+block.count);
        unsigned int* dst = found.data()+base;
        size_t kept = 0;
        scanBlock(m_X.data()+first, m_Y.data()+first, m_Z.data()+first, block.count, X, Y, Z,
                  [&] (const size_t k, const double dist_sq) {
                    dst[kept] = pub[k];
                    kept += (dist_sq <= Rmax_sq) & (dist_sq >= Rmin_sq);
                  });
        found.resize(base+kept);
      }
    }
  }

  out.swap(found);
}


// ===========================================================================


void meshsearch::MeshGrid::closeObjects (const double X, const double Y, const double Z, const double Rmax,
                                         std::vector<unsigned int>& out) const
{
  closeObjects(X, Y, Z, Rmax, 0., out);
}


// ===========================================================================


void meshsearch::MeshGrid::closeObjects (const unsigned int index, const double Rmax, const double Rmin,
                                         std::vector<unsigned int>& out) const
{
  if (Rmax >= m_closeFrom) return closeWhole(index, Rmax, Rmin, out);
  if (m_periodic_any) return closeObjectsPeriodic(out, 0., 0., 0., Rmax, Rmin, &index);

  checkIndex(m_alive, index);
  checkRadii(Rmax, Rmin);

  const size_t self = m_toInternal[index];
  const double X = m_X[self];
  const double Y = m_Y[self];
  const double Z = m_Z[self];

  const double Rmax_sq = Rmax*Rmax;
  const double Rmin_sq = Rmin*Rmin;

  const auto target = locate(m_lims, m_nCells, m_cellsize, X, Y, Z);
  const int targetX = static_cast<int>(target[0]);
  const int targetY = static_cast<int>(target[1]);
  const int targetZ = static_cast<int>(target[2]);

  const CellFaces faces = cellFaces(m_lims, m_nCells, m_cellsize);
  StepWindow window = plainWindow(faces, target, m_nCells, X, Y, Z);

  const unsigned int nShells = static_cast<unsigned int>(m_table->shells.size());
  const unsigned int min_mask_idx = firstShell(faces, nShells, Rmin, Rmin_sq);

  std::vector<unsigned int> found;
  found.swap(out);
  found.clear();

  for (unsigned int maskInd=min_mask_idx; maskInd<nShells; maskInd++) {
    if (shellBeyond(maskInd, m_cellsize, Rmax_sq)) break;
    window.update(Rmax_sq, true);

    MirrorSegments<MirrorTable> segments(*m_table, maskInd, window);
    while (segments.next()) {
      const std::int64_t i = segments.i;
      for (const MirrorEntry* entry=segments.begin; entry!=segments.end; ++entry) {
        if (!segments.holds(*entry)) continue;
        const std::int64_t currX = std::int64_t(targetX)+i;
        const std::int64_t currY = std::int64_t(targetY)+entry->j;
        const std::int64_t currZ = std::int64_t(targetZ)+entry->k;
        assert(insideBox(m_nCells, currX, currY, currZ));
        const CellBlock& block = m_cells[getLinearIndex(static_cast<unsigned int>(currX), static_cast<unsigned int>(currY), static_cast<unsigned int>(currZ))];
        if (block.count == 0 || cellBeyond(faces, currX, currY, currZ, X, Y, Z, Rmax_sq)) continue;
        const size_t first = block.start;
        const unsigned int* pub = m_toPublic.data()+first;
        if (block.count < close_dense) {
          scanBlock(m_X.data()+first, m_Y.data()+first, m_Z.data()+first, block.count, X, Y, Z,
                    [&] (const size_t k, const double dist_sq) {
                      if (first+k != self && dist_sq <= Rmax_sq && dist_sq >= Rmin_sq) found.push_back(pub[k]);
                    });
          continue;
        }
        const size_t base = found.size();
        found.resize(base+block.count);
        unsigned int* dst = found.data()+base;
        size_t kept = 0;
        scanBlock(m_X.data()+first, m_Y.data()+first, m_Z.data()+first, block.count, X, Y, Z,
                  [&] (const size_t k, const double dist_sq) {
                    dst[kept] = pub[k];
                    kept += (first+k != self) & (dist_sq <= Rmax_sq) & (dist_sq >= Rmin_sq);
                  });
        found.resize(base+kept);
      }
    }
  }

  out.swap(found);
}


// ===========================================================================


void meshsearch::MeshGrid::closeObjects (const unsigned int index, const double Rmax,
                                         std::vector<unsigned int>& out) const
{
  closeObjects(index, Rmax, 0., out);
}


// ===========================================================================


std::size_t meshsearch::MeshGrid::countObjects (const double X, const double Y, const double Z,
                                                const double Rmax, const double Rmin) const
{
  if (Rmax >= m_countFrom) return countWhole(X, Y, Z, Rmax, Rmin);

  const auto target = locate(m_lims, m_nCells, m_cellsize, X, Y, Z);
  checkRadii(Rmax, Rmin);

  const double Rmax_sq = Rmax*Rmax;
  std::size_t count = 0;
  walk(target, X, Y, Z, Rmin, [&] { return Rmax_sq; }, CountVisit<false>(count, no_slot, Rmax_sq, Rmin*Rmin));
  return count;
}


// ===========================================================================


std::size_t meshsearch::MeshGrid::countObjects (const unsigned int index,
                                                const double Rmax, const double Rmin) const
{
  if (Rmax >= m_countFrom) return countWhole(index, Rmax, Rmin);

  checkIndex(m_alive, index);
  checkRadii(Rmax, Rmin);

  const size_t self = m_toInternal[index];
  const double X = m_X[self];
  const double Y = m_Y[self];
  const double Z = m_Z[self];

  const auto target = locate(m_lims, m_nCells, m_cellsize, X, Y, Z);

  const double Rmax_sq = Rmax*Rmax;
  std::size_t count = 0;
  walk(target, X, Y, Z, Rmin, [&] { return Rmax_sq; }, CountVisit<true>(count, self, Rmax_sq, Rmin*Rmin));
  return count;
}


// ===========================================================================


size_t meshsearch::MeshGrid::get_cell (const double X, const double Y, const double Z) const
{
  const auto coords = locate(m_lims, m_nCells, m_cellsize, X, Y, Z);
  return getLinearIndex(coords[0], coords[1], coords[2]);
}


// ===========================================================================


std::array<unsigned int, 3> meshsearch::MeshGrid::get_cellCoords (const double X, const double Y, const double Z) const
{
  return locate(m_lims, m_nCells, m_cellsize, X, Y, Z);
}


// ===========================================================================


std::vector<unsigned int> meshsearch::MeshGrid::get_objectsInCell (const double X, const double Y, const double Z) const
{
  const auto coords = locate(m_lims, m_nCells, m_cellsize, X, Y, Z);
  const CellBlock& block = m_cells[getLinearIndex(coords[0], coords[1], coords[2])];
  const auto first = m_toPublic.begin()+static_cast<std::ptrdiff_t>(block.start);
  return std::vector<unsigned int>(first, first+block.count);
}


// ===========================================================================


void meshsearch::MeshGrid::removeObject (const unsigned int index)
{
  checkIndex(m_alive, index);

  const size_t slot = m_toInternal[index];

  const auto coords = locate(m_lims, m_nCells, m_cellsize, m_X[slot], m_Y[slot], m_Z[slot]);
  CellBlock& block = m_cells[getLinearIndex(coords[0], coords[1], coords[2])];

  const size_t end = block.start+block.count;
  for (size_t k=slot+1; k<end; ++k) {
    m_X[k-1] = m_X[k];
    m_Y[k-1] = m_Y[k];
    m_Z[k-1] = m_Z[k];
    m_toPublic[k-1] = m_toPublic[k];
    m_toInternal[m_toPublic[k-1]] = k-1;
  }
  block.count--;

  m_alive[index] = 0;
  m_nObjects--;
  wholeGates(block.count == 0 ? -1 : 0);
}


// ===========================================================================


unsigned int meshsearch::MeshGrid::addObject (const double X, const double Y, const double Z)
{
  const auto coords = locate(m_lims, m_nCells, m_cellsize, X, Y, Z);
  if (m_toInternal.size() >= max_objects)
    throw Error("too many objects: at most 4294967295 indices can be issued");

  const unsigned int index = static_cast<unsigned int>(m_toInternal.size());
  const size_t target = getLinearIndex(coords[0], coords[1], coords[2]);

  if (m_cells[target].count == m_cells[target].cap) {
    CellBlock& block = m_cells[target];
    const unsigned int count = block.count;
    const unsigned int cap = (count >= max_objects/2) ? max_objects : std::max(2*count, min_block);
    const size_t slots = m_X.size();
    const size_t base = (block.start+block.cap == slots) ? block.start : slots;
    const size_t grown = base+cap;

    try {
      m_X.resize(grown);
      m_Y.resize(grown);
      m_Z.resize(grown);
      m_toPublic.resize(grown);
    }
    catch (...) {
      m_X.resize(slots);
      m_Y.resize(slots);
      m_Z.resize(slots);
      m_toPublic.resize(slots);
      throw;
    }

    if (base != block.start) {
      for (size_t k=0; k<count; ++k) {
        m_X[base+k] = m_X[block.start+k];
        m_Y[base+k] = m_Y[block.start+k];
        m_Z[base+k] = m_Z[block.start+k];
        m_toPublic[base+k] = m_toPublic[block.start+k];
        m_toInternal[m_toPublic[base+k]] = base+k;
      }
      block.start = base;
    }
    block.cap = cap;
  }

  CellBlock& block = m_cells[target];
  const size_t slot = block.start+block.count;

  m_toInternal.push_back(slot);
  try {
    m_alive.push_back(1);
  }
  catch (...) {
    m_toInternal.pop_back();
    throw;
  }

  m_X[slot] = X;
  m_Y[slot] = Y;
  m_Z[slot] = Z;
  m_toPublic[slot] = index;
  block.count++;
  m_nObjects++;
  wholeGates(block.count == 1 ? 1 : 0);

  return index;
}
