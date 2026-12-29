// AgentPool against a brute-force model (issue #127).
//
// AgentPool updates its complexes, their cycle counts, its per-type lists
// and the change lists its readers drain edit by edit.  This test makes a
// seeded random sequence of edits to a pool and to a plain copy of the bond
// graph, and after every edit works out from the copy, from scratch, what
// the pool should say:
//
//   * the molecules, bonds and states are the copy's;
//   * the complexes are the connected pieces a fresh search finds, and each
//     one's cycle count is bonds - molecules + 1;
//   * the per-type lists and the live count hold exactly the live molecules;
//   * cx_moves_ names every molecule born, deleted or put in another
//     complex, cxs_died_ every complex id that is gone, cxs_dirty_ every
//     complex that lived through the edit and changed, and no dead one, and
//     cx_edits_ every complex that changed or is new;
//   * a new complex has an id no complex had before;
//   * write_state and read_state give the same pool back.  Every kReloadEvery
//     edits the run goes on from the pool that was read back, since a free
//     list or an id counter restored wrong shows only in later edits.
//
// A second test, on a chain of 5,000 molecules, is that joining or parting two
// pieces costs what the smaller one does (issue #132).
//
// The last check of the first test is on the test itself: the sequence must have closed and
// broken rings, split complexes that hold rings, and deleted molecules
// holding several bonds, each many times.

#include "agent_pool.hpp"

#include <algorithm>
#include <cstddef>
#include <cstdio>
#include <map>
#include <memory>
#include <random>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace {

using rulemonkey::Model;
using rulemonkey::MoleculeType;
using rulemonkey::engine_detail::AgentPool;

constexpr int kOps = 20000;
constexpr int kMinMolecules = 10;
constexpr int kMaxMolecules = 40;
constexpr int kReloadEvery = 1000;

// A(a,b), B(b~u~p,c,c), C(s~0~1~2,d,e,f~x~y): with half the components bound,
// complexes run from single molecules to most of the pool, rings included.
Model make_model() {
  Model model;
  auto add_type = [&](const std::string& name,
                      const std::vector<rulemonkey::MoleculeTypeComponent>& components) {
    MoleculeType mt;
    mt.id = name;
    mt.name = name;
    mt.components = components;
    model.molecule_type_index[name] = static_cast<int>(model.molecule_types.size());
    model.molecule_types.push_back(mt);
  };
  add_type("A", {{"a", {}}, {"b", {}}});
  add_type("B", {{"b", {"u", "p"}}, {"c", {}}, {"c", {}}});
  add_type("C", {{"s", {"0", "1", "2"}}, {"d", {}}, {"e", {}}, {"f", {"x", "y"}}});
  return model;
}

// The bond graph as the test keeps it, under the pool's ids.  A slot the pool
// is not using has type or owner -1.
struct Graph {
  std::vector<int> type;               // by molecule
  std::vector<std::vector<int>> comps; // by molecule
  std::vector<int> owner;              // by component
  std::vector<int> state;              // by component
  std::vector<int> partner;            // by component, -1 = free

  // Returns false if the pool gave the new molecule an id already in use.
  bool add_molecule(int mol, int new_type, const std::vector<int>& comp_ids,
                    const MoleculeType& mt) {
    if (mol >= static_cast<int>(type.size())) {
      type.resize(mol + 1, -1);
      comps.resize(mol + 1);
    }
    if (type[mol] != -1 || comp_ids.size() != mt.components.size())
      return false;
    type[mol] = new_type;
    comps[mol] = comp_ids;
    for (std::size_t i = 0; i < comp_ids.size(); ++i) {
      int const c = comp_ids[i];
      if (c >= static_cast<int>(owner.size())) {
        owner.resize(c + 1, -1);
        state.resize(c + 1, -1);
        partner.resize(c + 1, -1);
      }
      if (owner[c] != -1)
        return false;
      owner[c] = mol;
      state[c] = mt.components[i].allowed_states.empty() ? -1 : 0;
    }
    return true;
  }

  void add_bond(int a, int b) {
    partner[a] = b;
    partner[b] = a;
  }

  void remove_bond(int a) {
    partner[partner[a]] = -1;
    partner[a] = -1;
  }

  void delete_molecule(int mol) {
    for (int const c : comps[mol]) {
      if (partner[c] >= 0)
        remove_bond(c);
      owner[c] = -1;
      state[c] = -1;
    }
    comps[mol].clear();
    type[mol] = -1;
  }

  std::vector<int> live_molecules() const {
    std::vector<int> out;
    for (int m = 0; m < static_cast<int>(type.size()); ++m)
      if (type[m] >= 0)
        out.push_back(m);
    return out;
  }
};

// A connected piece of the graph: its molecules in id order, and its bonds.
struct Piece {
  std::vector<int> mols;
  int bonds = 0;
};

std::vector<Piece> connected_pieces(const Graph& g) {
  std::vector<Piece> out;
  std::vector<char> seen(g.type.size(), 0);
  for (int const start : g.live_molecules()) {
    if (seen[start])
      continue;
    Piece piece;
    int bond_ends = 0;
    piece.mols.push_back(start);
    seen[start] = 1;
    for (std::size_t next = 0; next < piece.mols.size(); ++next) {
      for (int const c : g.comps[piece.mols[next]]) {
        if (g.partner[c] < 0)
          continue;
        ++bond_ends;
        int const neighbor = g.owner[g.partner[c]];
        if (!seen[neighbor]) {
          seen[neighbor] = 1;
          piece.mols.push_back(neighbor);
        }
      }
    }
    piece.bonds = bond_ends / 2;
    std::sort(piece.mols.begin(), piece.mols.end());
    out.push_back(piece);
  }
  return out;
}

std::vector<int> sorted(std::vector<int> v) {
  std::sort(v.begin(), v.end());
  return v;
}

bool contains(const std::vector<int>& v, int x) {
  return std::find(v.begin(), v.end(), x) != v.end();
}

std::string at(const char* what, int id) { return std::string(what) + " " + std::to_string(id); }

// How the pool differs from the graph, or "" if it does not.
std::string pool_mismatch(const AgentPool& pool, const Graph& g, const std::vector<Piece>& pieces,
                          int n_types) {
  if (pool.molecule_count() != static_cast<int>(g.type.size()) ||
      pool.component_slot_count() != static_cast<int>(g.owner.size()))
    return "the number of molecule or component slots is wrong";
  for (int m = 0; m < pool.molecule_count(); ++m) {
    const auto& mol = pool.molecule(m);
    if (mol.active != (g.type[m] >= 0) || (mol.active && mol.type_index != g.type[m]) ||
        mol.comp_ids != g.comps[m])
      return at("molecule", m) + " is not the graph's";
  }
  for (int c = 0; c < pool.component_slot_count(); ++c) {
    const auto& comp = pool.component(c);
    if (pool.mol_of_comp(c) != g.owner[c] || comp.state_index != g.state[c] ||
        comp.bond_partner != g.partner[c])
      return at("component", c) + " has the wrong molecule, state or bond";
  }

  // Each piece is one complex, and there are no others.
  if (pool.complexes().size() != pieces.size())
    return "there are " + std::to_string(pool.complexes().size()) + " complexes for " +
           std::to_string(pieces.size()) + " connected pieces";
  for (const Piece& piece : pieces) {
    int const cx = pool.complex_of(piece.mols.front());
    for (int const m : piece.mols)
      if (pool.complex_of(m) != cx)
        return at("molecule", m) + " is bonded into " + at("complex", cx) + " but not in it";
    if (sorted(pool.molecules_in_complex(cx)) != piece.mols)
      return at("complex", cx) + " lists the wrong members";
    int const cycles = piece.bonds - static_cast<int>(piece.mols.size()) + 1;
    if (pool.cycle_bond_count(cx) != cycles)
      return at("complex", cx) + " has " + std::to_string(cycles) + " cycles but counts " +
             std::to_string(pool.cycle_bond_count(cx));
  }

  std::vector<std::vector<int>> by_type(n_types);
  for (int const m : g.live_molecules())
    by_type[g.type[m]].push_back(m);
  for (int t = 0; t < n_types; ++t)
    if (sorted(pool.molecules_of_type(t)) != by_type[t])
      return at("the list of molecule type", t) + " is wrong";
  if (pool.active_molecule_count() != static_cast<int>(g.live_molecules().size()))
    return "active_molecule_count() is wrong";
  return "";
}

// What the change lists are judged against: each molecule's complex id (-1 if
// it is not live), and by complex id everything the complex holds -- its
// molecules in id order, each with its components' states and bonds.
struct Snapshot {
  std::vector<int> complex_of;
  std::map<int, std::vector<int>> contents;
};

Snapshot take_snapshot(const AgentPool& pool, const Graph& g) {
  Snapshot s;
  s.complex_of.assign(g.type.size(), -1);
  for (int const m : g.live_molecules()) {
    int const cx = pool.complex_of(m);
    s.complex_of[m] = cx;
    auto& held = s.contents[cx];
    held.push_back(m);
    for (int const c : g.comps[m]) {
      held.push_back(g.state[c]);
      held.push_back(g.partner[c]);
    }
  }
  return s;
}

// Drains cx_moves_, cxs_died_ and cx_edits_.  Returns what they, or
// cxs_dirty_, got wrong between the two snapshots, or "" if nothing.  `newest`
// is the highest complex id seen so far.
std::string change_list_mismatch(AgentPool& pool, const Snapshot& before, const Snapshot& after,
                                 int& newest) {
  std::vector<int> moves;
  std::vector<int> died;
  std::vector<int> edited;
  pool.consume_cx_moves(moves);
  pool.consume_dead_cxs(died);
  pool.consume_cx_edits(edited);
  auto const& dirty = pool.cxs_dirty_;

  for (int m = 0; m < static_cast<int>(after.complex_of.size()); ++m) {
    int const was = m < static_cast<int>(before.complex_of.size()) ? before.complex_of[m] : -1;
    if (was != after.complex_of[m] && !contains(moves, m))
      return "cx_moves_ misses " + at("molecule", m);
  }
  for (const auto& [cx, held] : before.contents) {
    auto const now = after.contents.find(cx);
    if (now == after.contents.end()) {
      if (!contains(died, cx))
        return "cxs_died_ misses " + at("complex", cx);
    } else if (now->second != held) {
      if (dirty.count(cx) == 0)
        return "cxs_dirty_ misses " + at("complex", cx);
      if (!contains(edited, cx))
        return "cx_edits_ misses " + at("complex", cx);
    }
  }
  int const newest_before = newest;
  for (const auto& [cx, held] : after.contents) {
    if (before.contents.count(cx) == 0) {
      if (cx <= newest_before)
        return at("complex", cx) + " is new but takes an old id";
      if (!contains(edited, cx))
        return "cx_edits_ misses " + at("complex", cx) + ", which is new";
    }
    newest = std::max(newest, cx);
  }
  for (int const cx : died)
    if (after.contents.count(cx) != 0)
      return "cxs_died_ names " + at("complex", cx) + ", which is live";
  for (int const cx : dirty)
    if (after.contents.count(cx) == 0)
      return "cxs_dirty_ names " + at("complex", cx) + ", which is gone";
  return "";
}

// How often the sequence did each thing it is there to do.
struct Coverage {
  int merges = 0;
  int rings_closed = 0;
  int rings_broken = 0;
  int self_bonds = 0;
  int splits = 0;
  int splits_holding_rings = 0;
  int deletes_of_two_or_more_bonds = 0;
};

int run() {
  Model const model = make_model();
  int const n_types = static_cast<int>(model.molecule_types.size());
  auto new_pool = [&] {
    auto p = std::make_unique<AgentPool>(model);
    p->track_cx_edits_ = true; // off by default; cx_edits_ stays empty then
    return p;
  };
  auto pool = new_pool();
  Graph g;
  Coverage seen;
  std::vector<Piece> pieces;
  Snapshot before = take_snapshot(*pool, g);
  int newest_complex = -1;

  // Drawn with %, not a <random> distribution, whose output differs between
  // standard libraries.
  std::mt19937 rng(127);
  auto below = [&](std::size_t n) { return static_cast<std::size_t>(rng() % n); };
  auto pick = [&](const std::vector<int>& v) { return v[below(v.size())]; };

  int edits = 0;
  while (edits < kOps) {
    std::string what;
    std::string error;
    std::vector<int> const live = g.live_molecules();
    std::size_t const n_pieces = pieces.size();
    std::size_t const roll = below(10);

    if (live.size() < kMinMolecules || (roll == 0 && live.size() < kMaxMolecules)) {
      int const type = static_cast<int>(below(model.molecule_types.size()));
      int const mol = pool->add_molecule(type);
      what = "add_molecule(" + std::to_string(type) + ")";
      if (!g.add_molecule(mol, type, pool->molecule(mol).comp_ids, model.molecule_types[type]))
        error = "the new molecule has the wrong components or takes an id in use";
    } else if (roll == 1) {
      int const mol = pick(live);
      int bonds = 0;
      for (int const c : g.comps[mol])
        bonds += g.partner[c] >= 0 ? 1 : 0;
      seen.deletes_of_two_or_more_bonds += bonds >= 2 ? 1 : 0;
      pool->delete_molecule(mol);
      g.delete_molecule(mol);
      what = "delete_molecule(" + std::to_string(mol) + ")";
    } else if (roll == 2) {
      std::vector<int> stateful;
      for (int c = 0; c < static_cast<int>(g.state.size()); ++c)
        if (g.state[c] >= 0)
          stateful.push_back(c);
      if (stateful.empty())
        continue;
      int const c = pick(stateful);
      int const mol = g.owner[c];
      auto const slot = std::find(g.comps[mol].begin(), g.comps[mol].end(), c);
      const auto& component =
          model.molecule_types[g.type[mol]]
              .components[static_cast<std::size_t>(slot - g.comps[mol].begin())];
      int const state = static_cast<int>(below(component.allowed_states.size()));
      pool->set_state(c, state);
      g.state[c] = state;
      what = "set_state(" + std::to_string(c) + ", " + std::to_string(state) + ")";
    } else {
      // A bound component is unbound and a free one bound to another free
      // one, which holds about half of them bound.
      int const a = pick(g.comps[pick(live)]);
      int const mol_a = g.owner[a];
      if (g.partner[a] >= 0) {
        bool const held_ring = pool->cycle_bond_count(pool->complex_of(mol_a)) > 0;
        pool->remove_bond(a);
        g.remove_bond(a);
        what = "remove_bond(" + std::to_string(a) + ")";
        if (connected_pieces(g).size() == n_pieces) {
          ++seen.rings_broken;
        } else {
          ++seen.splits;
          seen.splits_holding_rings += held_ring ? 1 : 0;
        }
      } else {
        std::vector<int> others;
        for (int c = 0; c < static_cast<int>(g.owner.size()); ++c)
          if (g.owner[c] >= 0 && g.partner[c] < 0 && c != a)
            others.push_back(c);
        if (others.empty())
          continue;
        int const b = pick(others);
        pool->add_bond(a, b);
        g.add_bond(a, b);
        what = "add_bond(" + std::to_string(a) + ", " + std::to_string(b) + ")";
        seen.self_bonds += g.owner[b] == mol_a ? 1 : 0;
        if (connected_pieces(g).size() == n_pieces)
          ++seen.rings_closed;
        else
          ++seen.merges;
      }
    }

    ++edits;
    pieces = connected_pieces(g);
    if (error.empty())
      error = pool_mismatch(*pool, g, pieces, n_types);
    if (error.empty()) {
      Snapshot after = take_snapshot(*pool, g);
      error = change_list_mismatch(*pool, before, after, newest_complex);
      // Cleared every other edit: a mark that is missing shows when the set
      // was empty before the edit, a dead id left behind when it was not.
      if (edits % 2 == 0)
        pool->cxs_dirty_.clear();

      std::stringstream saved;
      pool->write_state(saved);
      auto restored = new_pool();
      restored->read_state(saved);
      if (error.empty() && !saved)
        error = "read_state ran out of input";
      if (error.empty())
        error = pool_mismatch(*restored, g, pieces, n_types);
      if (error.empty() && take_snapshot(*restored, g).complex_of != after.complex_of)
        error = "read_state changed a complex id";
      // A refused read leaves the pool as it was (issue #224): cut the file
      // after a line near its middle and read it into the live pool.
      if (error.empty() && edits % kReloadEvery == 0) {
        const std::string text = saved.str();
        std::istringstream cut(text.substr(0, text.find('\n', text.size() / 2) + 1));
        bool refused = false;
        try {
          pool->read_state(cut);
        } catch (const std::runtime_error&) {
          refused = true;
        }
        std::stringstream again;
        pool->write_state(again);
        if (!refused)
          error = "read_state took a file cut after a line near its middle";
        else if (again.str() != text)
          error = "a refused read_state changed the pool";
      }
      if (edits % kReloadEvery == 0)
        pool = std::move(restored);
      before = std::move(after);
    }
    if (!error.empty()) {
      std::fprintf(stderr, "FAIL: after edit %d, %s: %s\n", edits, what.c_str(), error.c_str());
      return 1;
    }
  }

  int failures = 0;
  auto stressed = [&](const char* name, int count) {
    std::printf("  %-32s %d\n", name, count);
    if (count < 100) {
      std::fprintf(stderr, "FAIL: only %d edits were of kind '%s'\n", count, name);
      ++failures;
    }
  };
  std::printf("%d edits, each checked against the bond graph\n", kOps);
  stressed("merges", seen.merges);
  stressed("rings closed", seen.rings_closed);
  stressed("rings broken", seen.rings_broken);
  stressed("bonds within one molecule", seen.self_bonds);
  stressed("splits", seen.splits);
  stressed("splits of a complex with a ring", seen.splits_holding_rings);
  stressed("deletions with 2 or more bonds", seen.deletes_of_two_or_more_bonds);
  return failures == 0 ? 0 : 1;
}

// Joining or parting two pieces of a long chain has to cost what the smaller
// piece does, whichever end of the bond it is on: only its molecules change
// complex, and the search looks at no more than twice as many components as it
// holds, and two.
int run_chain() {
  constexpr int kLength = 5000;
  constexpr int kComponents = 3; // of a B: b, and the two c's the chain runs through
  Model const model = make_model();
  int const type_b = model.molecule_type_index.at("B");
  AgentPool pool(model);
  std::vector<int> mols;
  mols.reserve(kLength);
  std::vector<int> scratch;
  auto moved = [&] {
    scratch.clear();
    pool.consume_cx_moves(scratch);
    return static_cast<int>(scratch.size());
  };
  auto fail = [](const std::string& what, long long got, long long want) {
    std::fprintf(stderr, "FAIL: chain, %s: %lld, where %lld is the most allowed\n", what.c_str(),
                 got, want);
    return 1;
  };
  auto left = [&](int i) { return pool.molecule(mols[i]).comp_ids[1]; };
  auto right = [&](int i) { return pool.molecule(mols[i]).comp_ids[2]; };

  for (int i = 0; i < kLength; ++i)
    mols.push_back(pool.add_molecule(type_b));
  moved();
  for (int i = 1; i < kLength; ++i) {
    // The new molecule is on either side of add_bond in turn.
    if (i % 2 == 0)
      pool.add_bond(right(i - 1), left(i));
    else
      pool.add_bond(left(i), right(i - 1));
    int const n = moved();
    if (n > 1)
      return fail("molecules moved to join one more", n, 1);
  }

  for (int const small : {1, 2, 7, 100}) {
    for (bool const at_front : {true, false}) {
      for (bool const from_left : {true, false}) {
        std::string const what = std::to_string(small) + " molecules at the " +
                                 (at_front ? "front" : "back") + ", bond named from the " +
                                 (from_left ? "left" : "right");
        int const cut = at_front ? small : kLength - small; // bond (cut - 1, cut)
        int const kept = mols[kLength / 2];
        int const cx = pool.complex_of(kept);
        pool.remove_bond(from_left ? right(cut - 1) : left(cut));
        int const parted = moved();
        if (parted > small)
          return fail("molecules moved to part " + what, parted, small);
        int64_t const most = (2LL * small * kComponents) + 2;
        if (pool.last_search_steps() > most)
          return fail("components searched to part " + what, pool.last_search_steps(), most);
        if (pool.complex_of(kept) != cx || pool.complex_of(mols[at_front ? 0 : kLength - 1]) == cx)
          return fail("complexes after parting " + what, 0, 0);
        pool.add_bond(from_left ? right(cut - 1) : left(cut),
                      from_left ? left(cut) : right(cut - 1));
        int const joined = moved();
        if (joined > small)
          return fail("molecules moved to join " + what, joined, small);
        if (static_cast<int>(pool.molecules_in_complex(cx).size()) != kLength)
          return fail("molecules in the chain joined again", 0, 0);
      }
    }
  }
  std::printf("a chain of %d parted and joined, at the cost of the smaller piece\n", kLength);
  return 0;
}

} // namespace

int main() {
  int const edits = run();
  int const chain = run_chain();
  return edits != 0 || chain != 0 ? 1 : 0;
}
