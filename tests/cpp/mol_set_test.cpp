// MolSet against std::set (issue #133): after each of 200,000 random edits the
// two hold the same molecules, the list has each of them once, and the set
// knows every one it lists.

#include "mol_set.hpp"

#include <algorithm>
#include <cstdio>
#include <random>
#include <set>
#include <utility>
#include <vector>

using rulemonkey::engine_detail::MolSet;

namespace {

bool same(const MolSet& set, const std::set<int>& ref, int largest) {
  std::vector<int> listed(set.begin(), set.end());
  std::sort(listed.begin(), listed.end());
  if (listed != std::vector<int>(ref.begin(), ref.end()) || set.size() != ref.size() ||
      set.empty() != ref.empty())
    return false;
  for (int mid = -1; mid <= largest + 1; ++mid)
    if (set.contains(mid) != (ref.count(mid) != 0))
      return false;
  return true;
}

} // namespace

int main() {
  std::mt19937 rng(20261229); // NOLINT(cert-msc32-c,cert-msc51-cpp): the same run each time
  auto below = [&](int n) { return std::uniform_int_distribution<int>(0, n - 1)(rng); };
  MolSet set;
  MolSet other;
  std::set<int> ref;
  int largest = 8; // grows, as a pool does
  int erased = 0;
  int cleared = 0;
  for (int step = 0; step < 200000; ++step) {
    int const what = below(100);
    if (what < 55) {
      int const mid = below(largest);
      set.insert(mid);
      ref.insert(mid);
    } else if (what < 96) {
      int const mid = below(largest);
      set.erase(mid);
      erased += static_cast<int>(ref.erase(mid));
    } else if (what < 97) {
      set.clear();
      ref.clear();
      ++cleared;
    } else if (what < 98) {
      set.insert(-1); // no molecule: not taken in
    } else if (what < 99) {
      // Into a set that last held something else, and back by a swap.
      other.clear();
      other.insert_all(set);
      std::swap(set, other);
    } else {
      // As fire_rule drops the molecules that are gone: from the end.
      for (std::size_t i = set.size(); i-- > 0;) {
        int const mid = set[i];
        if (mid % 3 == 0) {
          set.erase(mid);
          ref.erase(mid);
        }
      }
    }
    if (step % 5000 == 0 && largest < 64)
      largest += 4;
    if (!same(set, ref, largest)) {
      std::fprintf(stderr, "FAIL: step %d: the set differs from the reference\n", step);
      return 1;
    }
  }
  if (erased < 1000 || cleared < 100) {
    std::fprintf(stderr, "FAIL: only %d erased, %d cleared\n", erased, cleared);
    return 1;
  }
  std::printf("mol_set_test: all checks passed\n");
  return 0;
}
