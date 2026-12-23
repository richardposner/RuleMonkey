// A truncated or corrupt state file fails at load with an error naming the
// file and the fault (issue #224).
//
// load_state read the pool's counts and ids with bare `is >> x` and used
// them unchecked.  A file cut short left a count uninitialized and resized a
// table to it, which hung or failed with `vector`; an id out of range indexed
// a table and segfaulted (a heap-buffer-overflow under ASan).  This test
// saves a session of a small model whose pool has bonds, component states and
// free slots, and loads:
//   * the file as saved: the continuation must match the in-process one
//     exactly, so the round trip still works;
//   * every prefix of the file cut at a line end and at every 7th byte: each
//     must throw, except the whole file and the file without its last
//     newline;
//   * an empty file, garbage text, and one corruption for each check the
//     reader makes (an id out of range, a bond that is not mutual, a complex
//     its bonds do not connect, a free list that misses a slot, ...): each
//     must throw std::runtime_error whose message names the file and the
//     fault.
// After every refused load the simulator must hold no session, so nothing
// half-loaded can be run.
//
// Usage: state_file_validation_test <state_file_model.xml> <scratch dir>

#include "rulemonkey/simulator.hpp"

#include <array>
#include <cstdio>
#include <exception>
#include <filesystem>
#include <fstream>
#include <functional>
#include <locale>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace {

int g_failures = 0;
int g_checks = 0;

void check(bool ok, const std::string& msg) {
  ++g_checks;
  if (!ok) {
    std::fprintf(stderr, "FAIL: %s\n", msg.c_str());
    ++g_failures;
  }
}

std::string read_file(const std::string& path) {
  std::ifstream const in(path, std::ios::binary);
  std::stringstream ss;
  ss << in.rdbuf();
  return ss.str();
}

void write_file(const std::string& path, const std::string& text) {
  std::ofstream out(path, std::ios::binary | std::ios::trunc);
  out << text;
}

std::vector<long long> parse_ints(const std::string& line) {
  std::istringstream in(line);
  std::vector<long long> v;
  long long x = 0;
  while (in >> x)
    v.push_back(x);
  return v;
}

// A state file as Engine::Impl::write_state and AgentPool::write_state lay it
// out, one field per line or one table row per line, so that a test can
// change one value and write the rest back unchanged.
struct StateFile {
  std::string marker, fingerprint, time, events, null_events;
  std::vector<std::vector<long long>> molecules;    // type complex active n ids...
  std::vector<std::array<long long, 2>> components; // state partner
  std::vector<long long> owners;
  std::vector<std::vector<long long>> complexes; // id n members...
  long long next_complex = 0;
  std::vector<long long> free_molecules, free_components;
  std::string rng, end;

  static StateFile parse(const std::string& text) {
    std::vector<std::string> lines;
    std::istringstream in(text);
    std::string line;
    while (std::getline(in, line))
      lines.push_back(line);
    StateFile s;
    std::size_t k = 0;
    auto next = [&]() -> const std::string& {
      if (k >= lines.size())
        throw std::runtime_error("test: saved state file is shorter than its layout");
      return lines[k++];
    };
    s.marker = next();
    s.fingerprint = next();
    s.time = next();
    s.events = next();
    s.null_events = next();
    long long n = std::stoll(next());
    for (long long i = 0; i < n; ++i)
      s.molecules.push_back(parse_ints(next()));
    n = std::stoll(next());
    for (long long i = 0; i < n; ++i) {
      auto v = parse_ints(next());
      s.components.push_back({v.at(0), v.at(1)});
    }
    next(); // owner count: str() writes it from owners.size()
    s.owners = parse_ints(next());
    n = std::stoll(next());
    for (long long i = 0; i < n; ++i)
      s.complexes.push_back(parse_ints(next()));
    s.next_complex = std::stoll(next());
    next(); // free-molecule count
    s.free_molecules = parse_ints(next());
    next(); // free-component count
    s.free_components = parse_ints(next());
    s.rng = next();
    s.end = next();
    return s;
  }

  std::string str() const {
    std::ostringstream os;
    os << marker << "\n"
       << fingerprint << "\n"
       << time << "\n"
       << events << "\n"
       << null_events << "\n";
    auto row = [&](const std::vector<long long>& v) {
      for (std::size_t i = 0; i < v.size(); ++i)
        os << (i ? " " : "") << v[i];
      os << "\n";
    };
    auto list = [&](const std::vector<long long>& v) {
      os << v.size() << "\n";
      for (long long const x : v)
        os << x << " ";
      os << "\n";
    };
    os << molecules.size() << "\n";
    for (const auto& m : molecules)
      row(m);
    os << components.size() << "\n";
    for (const auto& c : components)
      os << c[0] << " " << c[1] << "\n";
    list(owners);
    os << (complex_count >= 0 ? complex_count : static_cast<long long>(complexes.size())) << "\n";
    for (const auto& c : complexes)
      row(c);
    os << next_complex << "\n";
    list(free_molecules);
    list(free_components);
    os << rng << "\n" << end << "\n";
    return os.str();
  }

  // Written in place of complexes.size() when not negative.
  long long complex_count = -1;

  // The model: A(b,s~u~p) is type 0, B(a) type 1.
  static constexpr long long kA = 0;
  static constexpr long long kB = 1;

  bool active(std::size_t i) const { return molecules[i][2] == 1; }
  long long comp(std::size_t i, std::size_t j) const { return molecules[i].at(4 + j); }
  long long partner(long long c) const { return components[static_cast<std::size_t>(c)][1]; }

  // First active molecule of `type` whose component 0 is bound (or free).
  std::size_t find(long long type, bool bound) const {
    for (std::size_t i = 0; i < molecules.size(); ++i)
      if (active(i) && molecules[i][0] == type && (partner(comp(i, 0)) >= 0) == bound)
        return i;
    throw std::runtime_error("test: the saved pool lacks a molecule the test needs");
  }
  std::size_t complex_row(long long id) const {
    for (std::size_t k = 0; k < complexes.size(); ++k)
      if (complexes[k][0] == id)
        return k;
    throw std::runtime_error("test: no complex " + std::to_string(id));
  }
  void add_member(std::size_t row, long long mol) {
    complexes[row].push_back(mol);
    ++complexes[row][1];
  }
};

struct Fixture {
  std::string xml;
  std::string dir;
  std::string good; // the saved file's text
  rulemonkey::RuleMonkeySimulator sim;

  Fixture(std::string xml_path, std::string scratch)
      : xml(std::move(xml_path)), dir(std::move(scratch)), sim(xml) {}

  // Loads `text` from a file; returns "" if it loaded, else the error from
  // just past the file's path, so a fault is never matched in the name.
  std::string load(const std::string& text, const std::string& name) {
    const std::string path = dir + "/" + name + ".st";
    write_file(path, text);
    try {
      sim.load_state(path);
    } catch (const std::runtime_error& e) {
      std::string const what = e.what();
      check(!sim.has_session(), name + ": a refused load left a session behind");
      std::size_t const at = what.find(path);
      check(at != std::string::npos, name + ": the error does not name the file: " + what);
      return at == std::string::npos ? what : what.substr(at + path.size());
    }
    return "";
  }

  void expect_refused(const std::string& text, const std::string& name, const std::string& fault) {
    const std::string what = load(text, name);
    check(!what.empty(), name + ": loaded, but should have been refused");
    if (!what.empty())
      check(what.find(fault) != std::string::npos,
            name + ": the error does not say \"" + fault + "\": " + what);
  }

  void expect_refused(const std::function<void(StateFile&)>& edit, const std::string& name,
                      const std::string& fault) {
    StateFile s = StateFile::parse(good);
    edit(s);
    expect_refused(s.str(), name, fault);
  }
};

void test_round_trip(Fixture& f) {
  const std::uint64_t seed = 3;
  rulemonkey::RuleMonkeySimulator in_process(f.xml);
  in_process.initialize(seed);
  in_process.simulate(0.0, 5.0, 5);
  rulemonkey::Result const tail_a = in_process.simulate(5.0, 10.0, 5);

  const std::string path = f.dir + "/good.st";
  {
    rulemonkey::RuleMonkeySimulator s1(f.xml);
    s1.initialize(seed);
    s1.simulate(0.0, 5.0, 5);
    s1.save_state(path);
  }
  f.good = read_file(path);

  f.sim.load_state(path);
  rulemonkey::Result const tail_b = f.sim.simulate(5.0, 10.0, 5);
  check(tail_a.observable_data == tail_b.observable_data && tail_a.time == tail_b.time,
        "round trip: the loaded continuation differs from the in-process one");
  check(tail_a.event_count == tail_b.event_count, "round trip: event counts differ");

  // The file is written in binary mode: LF line ends on every platform.
  check(f.good.find('\r') == std::string::npos, "the saved file has CR line ends");

  // The editor must write the file back byte for byte, or a corruption
  // below would change more than it means to.
  const StateFile s = StateFile::parse(f.good);
  check(s.str() == f.good, "test: StateFile does not reproduce the saved file");
  // The pool must have what the corruptions below edit.
  check(!s.free_molecules.empty() && !s.free_components.empty(),
        "test: the saved pool has no free slots; the free-list cases test nothing");
  s.find(StateFile::kA, true);
  s.find(StateFile::kA, false);
  s.find(StateFile::kB, false);
}

void test_truncations(Fixture& f) {
  const std::string& good = f.good;
  int refused = 0;
  int tried = 0;
  auto try_prefix = [&](std::size_t len, const char* how) {
    ++tried;
    const bool whole = len + 1 >= good.size(); // missing at most the last newline
    const std::string what = f.load(good.substr(0, len), "prefix");
    if (whole) {
      check(what.empty(), std::string("the file ") + how + " " + std::to_string(len) + " of " +
                              std::to_string(good.size()) + " bytes should load: " + what);
    } else {
      check(!what.empty(), std::string("the file cut ") + how + " " + std::to_string(len) + " of " +
                               std::to_string(good.size()) + " bytes loaded");
      if (!what.empty())
        ++refused;
    }
  };
  for (std::size_t i = 0; i < good.size(); ++i)
    if (good[i] == '\n')
      try_prefix(i + 1, "at the line ending at byte");
  for (std::size_t len = 0; len < good.size(); len += 7)
    try_prefix(len, "at byte");
  try_prefix(good.size() - 1, "to");
  std::printf("  %d prefixes tried, %d refused\n", tried, refused);
}

// Digits grouped by a space and a decimal comma, as a French-style global
// locale has.  Written, the grouping splits a number into two tokens; read,
// it joins two numbers into one.
struct GroupingComma : std::numpunct<char> {
  char do_decimal_point() const override { return ','; }
  char do_thousands_sep() const override { return ' '; }
  std::string do_grouping() const override { return "\3"; }
};

// A host that sets a global C++ locale (issue #122) still writes the same
// file, and reads it back.
void test_global_locale(Fixture& f) {
  const std::string path = f.dir + "/global_locale_saved.st";
  // std::locale owns the facet and deletes it.
  auto* const facet = new GroupingComma; // NOLINT(cppcoreguidelines-owning-memory)
  const std::locale old = std::locale::global(std::locale(std::locale::classic(), facet));
  std::string saved;
  std::string what;
  std::string current_fp;
  std::string mismatch;
  try {
    rulemonkey::RuleMonkeySimulator s1(f.xml);
    s1.initialize(3);
    s1.simulate(0.0, 5.0, 5);
    s1.save_state(path);
    saved = read_file(path);
    what = f.load(saved, "global_locale");
    // The fingerprint is the second line.  Edited as text: the test's own
    // parser reads numbers through the global locale.
    const std::size_t from = saved.find('\n');
    const std::size_t to = from == std::string::npos ? from : saved.find('\n', from + 1);
    if (to != std::string::npos) {
      current_fp = saved.substr(from + 1, to - from - 1);
      mismatch =
          f.load(saved.substr(0, from + 1) + "1" + saved.substr(to), "global_locale_fingerprint");
    }
  } catch (const std::exception& e) {
    what = std::string("threw: ") + e.what();
  }
  std::locale::global(old);
  check(what.empty(), "under a global locale, the saved file does not load: " + what);
  check(saved == f.good, "a global locale changed the saved file");
  check(mismatch.find("saved=1 current=" + current_fp + " ") != std::string::npos,
        "under a global locale, the fingerprint mismatch is not printed in plain hex: " + mismatch);
}

void test_corruptions(Fixture& f) {
  using S = StateFile;
  // Counts of the saved pool: one past its last molecule and component.
  long long n_mol = 0;
  long long n_comp = 0;
  // Members of the first complex written.  The complexes come out of a hash
  // map, so which one is first depends on the standard library.
  long long first_complex_size = 0;
  {
    S const s = S::parse(f.good);
    n_mol = static_cast<long long>(s.molecules.size());
    n_comp = static_cast<long long>(s.components.size());
    first_complex_size = s.complexes.at(0).at(1);
  }

  // Whole-file faults.
  f.expect_refused("", "empty", "ends before the format marker");
  f.expect_refused("hello world\n", "garbage", "Invalid state file header");
  f.expect_refused(std::string("\x01\x02\xff\n", 4), "binary", "Invalid state file header");

  // Header fields.
  f.expect_refused([](S& s) { s.fingerprint = "zz"; }, "fingerprint_text",
                   "the schema fingerprint is 'zz', not a 64-bit hexadecimal number");
  f.expect_refused([](S& s) { s.fingerprint = "1"; }, "fingerprint_other", "fingerprint mismatch");
  f.expect_refused([](S& s) { s.time = "1x"; }, "time_text", "the time is '1x'");
  f.expect_refused([](S& s) { s.time = "nan"; }, "time_nan", "the time is");
  f.expect_refused([](S& s) { s.time = "1e999"; }, "time_overflow", "the time is");
  // Read in binary mode, so Ctrl-Z is a byte of the token, not the end of
  // the file as in a Windows text-mode stream.
  f.expect_refused([](S& s) { s.time = "5\x1a"; }, "time_ctrl_z", "the time is");
  f.expect_refused([](S& s) { s.events = "-5"; }, "events_negative", "the event count is -5");
  f.expect_refused([](S& s) { s.null_events = "2.5"; }, "null_events_fraction",
                   "the null-event count is '2.5'");

  // The issue's file: a valid header and one molecule whose component id
  // the file does not have, then nothing.
  {
    S const s = S::parse(f.good);
    f.expect_refused(s.marker + "\n" + s.fingerprint + "\n1\n0\n0\n1\n0 0 1 2 5 6\n0\n",
                     "issue_oob", "the file ends before the component-owner count");
  }
  // A count with nothing behind it: no hang, no allocation of 2^31 rows.
  {
    S const s = S::parse(f.good);
    f.expect_refused(s.marker + "\n" + s.fingerprint + "\n1\n0\n0\n2147483647\n", "huge_count",
                     "the file ends before molecule 0");
    f.expect_refused(s.marker + "\n" + s.fingerprint + "\n1\n0\n0\n-1\n", "negative_count",
                     "the molecule count is -1");
    f.expect_refused(s.marker + "\n" + s.fingerprint + "\n1\n0\n0\n4294967297\n", "count_over_int",
                     "the molecule count is 4294967297");
    f.expect_refused(s.marker + "\n" + s.fingerprint + "\n1\n0\n0\n99999999999999999999\n",
                     "count_over_int64",
                     "the molecule count is 99999999999999999999, out of range");
  }

  // Molecules.
  f.expect_refused([](S& s) { s.molecules[s.find(S::kA, true)][0] = 2; }, "type_range",
                   "molecule type is 2, outside [-1, 1]");
  f.expect_refused([](S& s) { s.molecules[s.find(S::kA, true)][2] = 2; }, "active_flag",
                   "active flag is 2");
  f.expect_refused([](S& s) { s.molecules[s.find(S::kA, true)][0] = -1; }, "active_untyped",
                   "is active but has no molecule type");
  f.expect_refused(
      [](S& s) {
        auto& m = s.molecules[s.find(S::kA, false)];
        m[3] = 1;
        m.pop_back();
      },
      "comp_count", "lists 1 components, but A declares 2");
  f.expect_refused(
      [](S& s) {
        auto& m = s.molecules[static_cast<std::size_t>(s.free_molecules.at(0))];
        m[3] = 1;
        m.push_back(0);
      },
      "inactive_comps", "is not active but lists 1 components");
  f.expect_refused(
      [](S& s) {
        s.molecules[s.find(S::kA, true)][4] = static_cast<long long>(s.components.size()) + 5;
      },
      "comp_id_range", "but the file has only");
  f.expect_refused([](S& s) { s.molecules[s.find(S::kA, true)][4] = -1; }, "comp_id_negative",
                   "'s component 0 id is -1, outside [0, ");
  f.expect_refused(
      [](S& s) {
        std::size_t const a = s.find(S::kA, false);
        std::size_t const b = s.find(S::kA, true);
        s.molecules[a][5] = s.molecules[b][5]; // two molecules share an s component
      },
      "comp_shared", "is listed by molecule");

  // Components.
  f.expect_refused(
      [](S& s) { s.components[static_cast<std::size_t>(s.comp(s.find(S::kA, true), 1))][0] = 2; },
      "state_range", "has state 2, but s declares 2 states");
  f.expect_refused(
      [](S& s) { s.components[static_cast<std::size_t>(s.comp(s.find(S::kA, true), 1))][0] = -1; },
      "state_missing", "has state -1, but s declares 2 states");
  f.expect_refused(
      [](S& s) { s.components[static_cast<std::size_t>(s.comp(s.find(S::kB, false), 0))][0] = 0; },
      "state_on_stateless", "has state 0, but a declares no states");
  f.expect_refused(
      [](S& s) {
        s.components[static_cast<std::size_t>(s.comp(s.find(S::kA, true), 0))][1] =
            static_cast<long long>(s.components.size());
      },
      "partner_range", "'s bond partner is " + std::to_string(n_comp) + ", outside [-1, ");
  f.expect_refused(
      [](S& s) {
        // A bound A's site now points at a free B's site, which points nowhere.
        s.components[static_cast<std::size_t>(s.comp(s.find(S::kA, true), 0))][1] =
            s.comp(s.find(S::kB, false), 0);
      },
      "bond_not_mutual", "whose bond partner is");
  f.expect_refused(
      [](S& s) {
        long long const c = s.comp(s.find(S::kA, false), 0);
        s.components[static_cast<std::size_t>(c)][1] = c;
      },
      "bond_self", "is bonded to itself");
  f.expect_refused(
      [](S& s) {
        long long const a = s.comp(s.find(S::kA, false), 0);
        long long const b = s.comp(s.find(S::kB, false), 0);
        s.components[static_cast<std::size_t>(a)][1] = b;
        s.components[static_cast<std::size_t>(b)][1] = a;
      },
      "bond_across_complexes", "joins molecule");
  f.expect_refused(
      [](S& s) { s.components[static_cast<std::size_t>(s.free_components.at(0))][0] = 0; },
      "free_comp_state", "belongs to no molecule but has a state or a bond");

  // The owner table.
  f.expect_refused(
      [](S& s) {
        long long const c = s.comp(s.find(S::kA, true), 0);
        s.owners[static_cast<std::size_t>(c)] = static_cast<long long>(s.find(S::kB, false));
      },
      "owner_mismatch", "the owner table gives it to molecule");
  f.expect_refused(
      [](S& s) {
        s.owners[static_cast<std::size_t>(s.free_components.at(0))] =
            static_cast<long long>(s.find(S::kB, false));
      },
      "owner_extra", "which does not list it");
  f.expect_refused([](S& s) { s.owners.pop_back(); }, "owner_count",
                   "the component-owner count is");
  f.expect_refused(
      [n_mol](S& s) { s.owners[static_cast<std::size_t>(s.free_components.at(0))] = n_mol; },
      "owner_range", " is " + std::to_string(n_mol) + ", outside [-1, ");

  // Complexes.
  f.expect_refused(
      [](S& s) {
        // Unbind a bound pair but leave it listed as one complex.
        long long const a = s.comp(s.find(S::kA, true), 0);
        long long const b = s.partner(a);
        s.components[static_cast<std::size_t>(a)][1] = -1;
        s.components[static_cast<std::size_t>(b)][1] = -1;
      },
      "complex_disconnected", "but its bonds connect only 1 of them");
  f.expect_refused([](S& s) { s.complexes[1][0] = s.complexes[0][0]; }, "complex_duplicate",
                   "appears twice");
  f.expect_refused([](S& s) { s.add_member(0, s.free_molecules.at(0)); }, "complex_inactive_member",
                   "which is not active");
  f.expect_refused([](S& s) { s.add_member(0, s.complexes[0][2]); }, "complex_member_twice",
                   " twice");
  f.expect_refused([n_mol](S& s) { s.add_member(0, n_mol); }, "complex_member_range",
                   "member " + std::to_string(first_complex_size) + " is " + std::to_string(n_mol) +
                       ", outside [0, ");
  f.expect_refused(
      [](S& s) {
        s.complexes.push_back({s.next_complex, 0});
        ++s.next_complex;
      },
      "complex_empty", "'s member count is 0, outside [1, ");
  f.expect_refused([n_mol](S& s) { s.complex_count = n_mol + 1; }, "complex_count_range",
                   "the complex count is " + std::to_string(n_mol + 1) + ", outside [0, ");
  f.expect_refused(
      [](S& s) {
        std::size_t const a = s.find(S::kA, false);
        s.molecules[a][1] = s.next_complex + 7; // names a complex that does not exist
      },
      "complex_missing", "names complex");
  f.expect_refused(
      [](S& s) {
        std::size_t const a = s.find(S::kA, false);
        s.complexes.erase(s.complexes.begin() +
                          static_cast<std::ptrdiff_t>(s.complex_row(s.molecules[a][1])));
      },
      "complex_dropped", "which does not list it");
  f.expect_refused(
      [](S& s) {
        long long max_id = 0;
        for (const auto& c : s.complexes)
          max_id = std::max(max_id, c[0]);
        s.next_complex = max_id;
      },
      "next_complex", "is live");

  // Free lists.
  f.expect_refused([](S& s) { s.free_molecules[0] = static_cast<long long>(s.find(S::kB, false)); },
                   "free_mol_active", "which is active");
  f.expect_refused([](S& s) { s.free_molecules.push_back(s.free_molecules[0]); }, "free_mol_twice",
                   " twice");
  f.expect_refused([n_mol](S& s) { s.free_molecules[0] = n_mol; }, "free_mol_range",
                   "free-molecule entry 0 is " + std::to_string(n_mol) + ", outside [0, ");
  f.expect_refused([](S& s) { s.free_molecules.clear(); }, "free_mol_missing",
                   "is not on the free-molecule list");
  f.expect_refused([](S& s) { s.free_components[0] = s.comp(s.find(S::kB, false), 0); },
                   "free_comp_owned", "which belongs to molecule");
  f.expect_refused([](S& s) { s.free_components.push_back(s.free_components[0]); },
                   "free_comp_twice", " twice");
  f.expect_refused([n_comp](S& s) { s.free_components[0] = n_comp; }, "free_comp_range",
                   "free-component entry 0 is " + std::to_string(n_comp) + ", outside [0, ");
  f.expect_refused([](S& s) { s.free_components.clear(); }, "free_comp_missing",
                   "is not on the free-component list");

  // The random-number generator state and the end marker.
  f.expect_refused([](S& s) { s.rng = "1 2 3"; }, "rng_short", "random-number generator");
  f.expect_refused([](S& s) { s.rng = "x" + s.rng; }, "rng_text", "random-number generator");
  f.expect_refused(
      [](S& s) {
        // The state words to 0; libstdc++ writes an index after them, kept.
        std::istringstream words(s.rng);
        std::string rng;
        std::string w;
        for (std::size_t k = 0; words >> w; ++k)
          rng += (k ? " " : "") + (k < 312 ? std::string("0") : w);
        s.rng = rng;
      },
      "rng_zero", "the random-number generator state draws only zeros");
  f.expect_refused(
      [](S& s) {
        // Only the low bits of the first word set, which the recurrence never
        // reads, and libstdc++'s index to 0: that word is drawn once, as it
        // is, and every draw after it is 0.
        std::istringstream words(s.rng);
        std::string rng;
        std::string w;
        for (std::size_t k = 0; words >> w; ++k)
          rng += (k ? " " : "") + std::string(k == 0 ? "1" : "0");
        s.rng = rng;
      },
      "rng_low_bits", "the random-number generator state draws only zeros");
  f.expect_refused([](S& s) { s.end = "FIN"; }, "end_marker", "END marker");
  f.expect_refused([](S& s) { s.rng += " 7"; }, "rng_long", "END marker");

  // A file with CRLF line ends, as Windows wrote before the file was opened
  // in binary mode, still loads.
  {
    std::string crlf;
    for (char const c : f.good) {
      if (c == '\n')
        crlf += '\r';
      crlf += c;
    }
    check(f.load(crlf, "crlf").empty(), "a file with CRLF line ends does not load");
  }

  // A good file still loads after all of the above.
  check(f.load(f.good, "good_again").empty(), "the saved file no longer loads");
  check(f.sim.has_session(), "the saved file loaded but left no session");
}

} // namespace

int main(int argc, char* argv[]) {
  if (argc < 3) {
    std::fprintf(stderr, "usage: %s <state_file_model.xml> <scratch dir>\n", argv[0]);
    return 2;
  }
  try {
    std::filesystem::create_directories(argv[2]);
    Fixture f(argv[1], argv[2]);
    test_round_trip(f);
    test_truncations(f);
    test_corruptions(f);
    test_global_locale(f);
  } catch (const std::exception& e) {
    std::fprintf(stderr, "ERROR: %s\n", e.what());
    return 2;
  }
  if (g_failures > 0) {
    std::fprintf(stderr, "\n%d of %d checks failed\n", g_failures, g_checks);
    return 1;
  }
  std::printf("OK: %d checks; the round trip holds and every bad file is refused\n", g_checks);
  return 0;
}
