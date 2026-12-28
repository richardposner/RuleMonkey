// Regression test: set_param overrides reach the engine for the rate
// laws and initial-species concentrations that read parameter-derived
// fields baked at XML parse time.
//
// Before the apply_overrides re-resolve fix, set_param wrote into the
// override map but the engine read parse-time-baked rate_value /
// mm_kcat / mm_Km / SpeciesInit::concentration directly, so overrides
// were silent no-ops for the most common parameter shapes.
//
// Three models exercised:
//   A_plus_A.xml             — Ele rate (kp), initial conc (A_tot)
//   ft_mm_ratelaw.xml        — MM rate (kcat, Km)
//   derived_param_model.xml  — derived-parameter cascade
//                              (A_tot=A_base*A_factor, kp=kp_base*kp_mult)
//                              and get_parameter() coherence with set_param.
//
// All assertions are deterministic: zero-rate cases produce zero
// reaction events, and integer initial counts are exact.

#include "rulemonkey/simulator.hpp"

#include <cmath>
#include <cstdint>
#include <cstdio>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace {

int g_failures = 0;

void check(bool ok, const std::string& msg) {
  if (!ok) {
    std::fprintf(stderr, "FAIL: %s\n", msg.c_str());
    ++g_failures;
  }
}

int idx_of(const rulemonkey::Result& r, const std::string& name) {
  for (size_t i = 0; i < r.observable_names.size(); ++i)
    if (r.observable_names[i] == name)
      return static_cast<int>(i);
  return -1;
}

double final_value(const rulemonkey::Result& r, const std::string& name) {
  int const i = idx_of(r, name);
  if (i < 0)
    throw std::runtime_error("observable not found: " + name);
  return r.observable_data[i].back();
}

double initial_value(const rulemonkey::Result& r, const std::string& name) {
  int const i = idx_of(r, name);
  if (i < 0)
    throw std::runtime_error("observable not found: " + name);
  return r.observable_data[i].front();
}

rulemonkey::Result run_with(const std::string& xml,
                            const std::vector<std::pair<std::string, double>>& overrides,
                            double t_end, int n_points, std::uint64_t seed) {
  rulemonkey::RuleMonkeySimulator sim(xml);
  sim.set_block_same_complex_binding(true);
  for (auto& [k, v] : overrides)
    sim.set_param(k, v);
  return sim.run({0.0, t_end, n_points}, seed);
}

// A_plus_A defaults: kp=0.001, km=0.5, A_tot=1000.
void test_ele_rate(const std::string& xml) {
  // kp=0 disables the forward reaction; AA_1 must remain at its
  // seed value (0) for the entire trajectory.
  auto r_zero = run_with(xml, {{"kp", 0.0}}, 10.0, 11, /*seed=*/1);
  check(final_value(r_zero, "AA_1") == 0, "Ele rate: set_param(kp, 0) should produce zero dimers");

  // kp = 1 is 1000x the default; with the same seed the trajectory
  // must reach more dimers than the unmodified default run.  If
  // set_param were a no-op the two runs would be bit-identical.
  auto r_high = run_with(xml, {{"kp", 1.0}}, 10.0, 11, /*seed=*/1);
  auto r_default = run_with(xml, {}, 10.0, 11, /*seed=*/1);
  check(final_value(r_high, "AA_1") > final_value(r_default, "AA_1"),
        "Ele rate: set_param(kp, 1.0) trajectory should exceed default kp=0.001");
}

void test_initial_concentration(const std::string& xml) {
  // SpeciesInit::concentration is truncated to int by the engine, so
  // for integer-valued overrides A_1(t=0) must match exactly.
  for (double a_tot : {0.0, 200.0, 5000.0}) {
    auto r = run_with(xml, {{"A_tot", a_tot}}, 10.0, 11, /*seed=*/1);
    check(initial_value(r, "A_1") == a_tot,
          "Init conc: set_param(A_tot, " + std::to_string(static_cast<int>(a_tot)) +
              ") should give A_1(t=0)=" + std::to_string(static_cast<int>(a_tot)));
  }
}

// ft_mm_ratelaw defaults: E0=5, S0=100, kcat=1.0, Km=10.0.
void test_mm_rate(const std::string& xml) {
  // kcat=0 zeros the MM rule's propensity; no product is ever made.
  auto r_zero = run_with(xml, {{"kcat", 0.0}}, 30.0, 31, /*seed=*/1);
  check(final_value(r_zero, "P_n") == 0, "MM rate: set_param(kcat, 0) should produce zero product");

  // Default kcat=1.0 produces substantial conversion by t=30.
  auto r_default = run_with(xml, {}, 30.0, 31, /*seed=*/1);
  check(final_value(r_default, "P_n") > 0,
        "MM rate: default kcat=1.0 should produce nonzero product");
}

void test_clear_param_overrides(const std::string& xml) {
  // Override A_tot, clear, run: should match the no-override default
  // (A_1(t=0) == 1000).
  rulemonkey::RuleMonkeySimulator sim(xml);
  sim.set_block_same_complex_binding(true);
  sim.set_param("A_tot", 0.0);
  sim.clear_param_overrides();
  auto r = sim.run({0.0, 10.0, 11}, /*seed=*/1);
  check(initial_value(r, "A_1") == 1000, "clear_param_overrides should restore A_tot=1000 default");
}

// Verifies that all four configuration mutators reject calls made
// while a session is active.  This locks in the symmetric "no
// mid-session mutation" contract — historically
// set_block_same_complex_binding silently mutated the underlying
// model whereas the others threw.
// Mid-session add_molecules: the BNGsim integration pattern is
// initialize → step_to (equilibrate) → add_molecules → simulate.  This
// test exercises that flow end-to-end and verifies mass conservation
// across the add boundary so a future regression in the targeted-rescan
// optimization (only affected rules rescanned on add) can't silently
// drift propensities.
void test_add_molecules_session(const std::string& xml) {
  rulemonkey::RuleMonkeySimulator sim(xml);
  sim.initialize(/*seed=*/1);

  // Equilibrate at the default A_tot=1000 for a beat.
  auto seg1 = sim.simulate(0.0, 5.0, 6);
  int const a1_idx_seg1 = idx_of(seg1, "A_1");
  int const aa_idx_seg1 = idx_of(seg1, "AA_1");
  double const a1_pre = seg1.observable_data[a1_idx_seg1].back();
  double const aa_pre = seg1.observable_data[aa_idx_seg1].back();
  double const total_pre = a1_pre + (2.0 * aa_pre);
  check(std::abs(total_pre - 1000.0) < 1e-9,
        "pre-add mass conservation: A_1 + 2*AA_1 should equal 1000 (got " +
            std::to_string(total_pre) + ")");

  // Mid-session bolus: add 500 free A monomers.
  sim.add_molecules("A", 500);
  check(sim.get_molecule_count("A") > 0,
        "add_molecules should produce a positive molecule count for A");

  // Continue.  Total mass should jump by exactly 500 and remain conserved.
  auto seg2 = sim.simulate(5.0, 10.0, 6);
  int const a1_idx_seg2 = idx_of(seg2, "A_1");
  int const aa_idx_seg2 = idx_of(seg2, "AA_1");
  double const a1_post0 = seg2.observable_data[a1_idx_seg2].front();
  double const aa_post0 = seg2.observable_data[aa_idx_seg2].front();
  double const total_post0 = a1_post0 + (2.0 * aa_post0);
  check(std::abs(total_post0 - 1500.0) < 1e-9,
        "post-add mass conservation at segment start: should be 1500 (got " +
            std::to_string(total_post0) + ")");

  double const a1_end = seg2.observable_data[a1_idx_seg2].back();
  double const aa_end = seg2.observable_data[aa_idx_seg2].back();
  double const total_end = a1_end + (2.0 * aa_end);
  check(std::abs(total_end - 1500.0) < 1e-9,
        "post-add mass conservation at segment end: should be 1500 (got " +
            std::to_string(total_end) + ")");

  sim.destroy_session();
}

void test_session_active_throws(const std::string& xml) {
  rulemonkey::RuleMonkeySimulator sim(xml);
  sim.initialize(/*seed=*/1);

  auto throws = [](auto&& fn) {
    try {
      fn();
    } catch (const std::runtime_error&) {
      return true;
    } catch (...) { // NOLINT(bugprone-empty-catch)
    }
    return false;
  };

  check(throws([&] { sim.set_param("kp", 0.5); }), "set_param should throw during active session");
  check(throws([&] { sim.clear_param_overrides(); }),
        "clear_param_overrides should throw during active session");
  check(throws([&] { sim.set_molecule_limit(10000); }),
        "set_molecule_limit should throw during active session");
  check(throws([&] { sim.set_block_same_complex_binding(false); }),
        "set_block_same_complex_binding should throw during active session");

  // After destroying the session the mutators must be callable again.
  sim.destroy_session();
  check(!throws([&] { sim.set_param("kp", 0.5); }),
        "set_param should succeed after destroy_session");
  check(!throws([&] { sim.set_block_same_complex_binding(false); }),
        "set_block_same_complex_binding should succeed after destroy_session");
}

void test_setparam_to_default_is_noop(const std::string& xml) {
  // Overriding a parameter to its parsed default value must produce a
  // bit-identical trajectory to the no-override run.  Catches accidental
  // float drift or order-dependent re-resolution in apply_overrides.
  auto r_none = run_with(xml, {}, 10.0, 11, /*seed=*/1);
  auto r_atot = run_with(xml, {{"A_tot", 1000.0}}, 10.0, 11, /*seed=*/1);
  check(r_none.event_count == r_atot.event_count,
        "set_param to default should be bit-identical (event_count differs: " +
            std::to_string(r_none.event_count) + " vs " + std::to_string(r_atot.event_count) + ")");
  check(final_value(r_none, "AA_1") == final_value(r_atot, "AA_1"),
        "set_param to default should be bit-identical (AA_1 differs)");
}

// get_parameter must reflect set_param overrides immediately, BETWEEN the
// set_param call and the next run/initialize.  Pre-fix the simulator only
// synced model.parameters at apply_overrides time (driven by run/init/
// load_state) so get_parameter returned the parsed-at-load value.
void test_get_parameter_reflects_overrides(const std::string& xml) {
  rulemonkey::RuleMonkeySimulator sim(xml);
  // Default parsed value first.
  check(sim.get_parameter("kp") == 0.001,
        "get_parameter should report parsed default before any override");

  sim.set_param("kp", 0.7);
  check(sim.get_parameter("kp") == 0.7,
        "get_parameter should reflect the most recent set_param override");

  sim.set_param("kp", 0.123);
  check(sim.get_parameter("kp") == 0.123,
        "get_parameter should reflect the latest of multiple set_param calls");

  sim.clear_param_overrides();
  check(sim.get_parameter("kp") == 0.001,
        "get_parameter should snap back to the parsed default after clear_param_overrides");
}

// set_param must reject names not declared in the loaded XML.  Pre-fix the
// override silently leaked into model.parameters as a brand-new entry; nothing
// referenced it, so a typo'd name was a silent no-op.
void test_setparam_rejects_unknown_name(const std::string& xml) {
  rulemonkey::RuleMonkeySimulator sim(xml);
  bool threw = false;
  try {
    sim.set_param("kp_typo_no_such_param", 0.5);
  } catch (const std::runtime_error&) {
    threw = true;
  }
  check(threw, "set_param on an unknown parameter name should throw");

  // After the rejected call the override map must be unchanged: a subsequent
  // run with no overrides must produce the default trajectory.
  auto r_default = run_with(xml, {}, 10.0, 11, /*seed=*/1);
  auto r_after_failed_set = sim.run({0.0, 10.0, 11}, /*seed=*/1);
  check(r_default.event_count == r_after_failed_set.event_count,
        "rejected set_param should not perturb the run that follows");
}

// Derived parameters declared in BNGL as expressions (B = 2*A, etc.) must
// re-resolve when their inputs are overridden.  Pre-fix the parameter map
// was rebuilt as base + override splat with no expression cascade, so a
// derived parameter kept its parsed-at-load numeric value regardless of
// what its inputs were set to.  Two layers exercised:
//   - A_tot = A_base * A_factor (derived, drives initial species count)
//   - kp    = kp_base * kp_mult  (derived, drives forward propensity)
void test_derived_parameter_cascade(const std::string& xml) {
  // Sanity: the parsed defaults match the fixture's hand-written values.
  rulemonkey::RuleMonkeySimulator const probe(xml);
  check(probe.get_parameter("A_tot") == 500.0,
        "fixture sanity: parsed A_tot should be A_base*A_factor = 500");
  check(probe.get_parameter("kp") == 0.001,
        "fixture sanity: parsed kp should be kp_base*kp_mult = 0.001");

  // Overriding a base parameter must recompute the derived parameter that
  // references it AND propagate to the engine on the next run.
  rulemonkey::RuleMonkeySimulator sim(xml);
  sim.set_block_same_complex_binding(true);
  sim.set_param("A_base", 200.0); // A_tot should become 200*5 = 1000
  check(sim.get_parameter("A_tot") == 1000.0,
        "set_param(A_base, 200) should cascade to A_tot=1000 in get_parameter");

  auto r = sim.run({0.0, 10.0, 11}, /*seed=*/1);
  check(initial_value(r, "A_1") == 1000.0,
        "set_param(A_base, 200) should cascade through A_tot to A_1(t=0)=1000 in the engine");

  // Zeroing one factor must zero the derived product even when the other
  // factor is non-zero — verifies the override wins over the parsed value
  // and the cascade doesn't re-evaluate the base parameter from its expr
  // before applying the override.
  rulemonkey::RuleMonkeySimulator sim2(xml);
  sim2.set_param("A_factor", 0.0);
  check(sim2.get_parameter("A_tot") == 0.0, "set_param(A_factor, 0) should cascade to A_tot=0");
  auto r0 = sim2.run({0.0, 10.0, 11}, /*seed=*/1);
  check(initial_value(r0, "A_1") == 0.0,
        "set_param(A_factor, 0) should leave A_1(t=0)=0 (no monomers seeded)");

  // Cascade through the rate-constant chain: set_param(kp_base, 0) zeros
  // the forward propensity and the dimer count must remain 0 forever.
  rulemonkey::RuleMonkeySimulator sim3(xml);
  sim3.set_block_same_complex_binding(true);
  sim3.set_param("kp_base", 0.0);
  check(sim3.get_parameter("kp") == 0.0, "set_param(kp_base, 0) should cascade to kp=0");
  auto r_zero_kp = sim3.run({0.0, 10.0, 11}, /*seed=*/1);
  check(final_value(r_zero_kp, "AA_1") == 0,
        "set_param(kp_base, 0) should produce zero dimers (cascaded to zero kp)");

  // Overriding a derived parameter directly wins over the cascade — and
  // base parameters keep their parsed defaults.
  rulemonkey::RuleMonkeySimulator sim4(xml);
  sim4.set_param("A_tot", 42.0); // direct override of the derived param
  check(sim4.get_parameter("A_tot") == 42.0,
        "direct override of a derived parameter should win over its expression");
  check(sim4.get_parameter("A_base") == 100.0,
        "direct override of a derived parameter should not touch its inputs");
  auto r4 = sim4.run({0.0, 10.0, 11}, /*seed=*/1);
  check(initial_value(r4, "A_1") == 42.0,
        "direct override of A_tot should reach the engine via initial concentration");
}

// simulate(t_start, t_end, n) must throw if t_start disagrees with the
// session's current_time.  Pre-fix the user-supplied t_start was passed
// straight through, producing degenerate trajectories: t_start <
// current_time recorded all early sample slots at the post-advance
// state; t_start > current_time silently discarded the burn-in window.
void test_simulate_t_start_validation(const std::string& xml) {
  rulemonkey::RuleMonkeySimulator sim(xml);
  sim.initialize(/*seed=*/1);

  // Initial: current_time = 0.  simulate(0, 1, 2) must succeed.
  auto r = sim.simulate(0.0, 1.0, 2);
  check(r.n_times() == 3, "simulate(0, 1, 2) at fresh session should produce 3 samples");

  double const now = sim.current_time();
  check(now >= 1.0, "current_time should advance to at least t_end after simulate");

  // Backwards is rejected.
  bool threw = false;
  try {
    sim.simulate(now - 0.5, now + 1.0, 2);
  } catch (const std::runtime_error&) {
    threw = true;
  }
  check(threw, "simulate with t_start < current_time should throw");

  // Forward gap is rejected.
  threw = false;
  try {
    sim.simulate(now + 0.5, now + 1.5, 2);
  } catch (const std::runtime_error&) {
    threw = true;
  }
  check(threw, "simulate with t_start > current_time should throw");

  // Matching t_start succeeds.
  auto r2 = sim.simulate(now, now + 1.0, 2);
  check(r2.n_times() == 3, "simulate(current_time, current_time+1, 2) should produce 3 samples");

  sim.destroy_session();
}

// Parameters declared in REVERSE dependency order (`C = 2*B; B = 2*A; A = 1`)
// must still cascade after a set_param on the deepest base.  load_model
// already iterates resolution to fixed point at parse time; sync_parameters
// must do the same so a single declaration-order pass doesn't leave the
// chain stale (single-pass: refresh C from old B, then refresh B —
// fixed-point: iterate until stable).
void test_out_of_order_cascade(const std::string& xml) {
  rulemonkey::RuleMonkeySimulator sim(xml);
  // Parsed defaults: A=1, B=2, C=4.
  check(sim.get_parameter("A") == 1.0, "out-of-order: parsed A should be 1");
  check(sim.get_parameter("B") == 2.0, "out-of-order: parsed B should be 2*A = 2");
  check(sim.get_parameter("C") == 4.0, "out-of-order: parsed C should be 2*B = 4");

  // Override the deepest base; both downstream derivations must update.
  sim.set_param("A", 10.0);
  check(sim.get_parameter("A") == 10.0, "out-of-order: A should reflect set_param");
  check(sim.get_parameter("B") == 20.0,
        "out-of-order: B should re-resolve to 2*A=20 after sync_parameters fixed point");
  check(sim.get_parameter("C") == 40.0,
        "out-of-order: C should re-resolve to 2*B=40 after sync_parameters fixed point");
}

// eBNGL Arrhenius energy rules bake their rate constants at load time, but
// from a SYMBOLIC expression of the energy parameters (rate_expr), so
// set_param on an energy parameter must re-resolve those baked rates in
// apply_overrides.  Were it a silent no-op, the three runs below would be
// bit-identical.  Model: A(b)+B(a)<->A(b!1).B(a!1) Arrhenius(phi,Ea0) with
// energy pattern A(b!1).B(a!1)=Gf; the equilibrium constant is exp(-Gf),
// so more-negative Gf binds more, more-positive Gf binds less.
void test_energy_setparam(const std::string& xml) {
  auto ab = [](const rulemonkey::Result& r) { return final_value(r, "AB"); };

  auto r_default = run_with(xml, {}, 40.0, 41, /*seed=*/1);             // Gf=2 → ~76/100
  auto r_strong = run_with(xml, {{"Gf", -12.0}}, 40.0, 41, /*seed=*/1); // near-fully bound
  auto r_weak = run_with(xml, {{"Gf", 12.0}}, 40.0, 41, /*seed=*/1);    // near-fully unbound

  check(ab(r_strong) > ab(r_default) + 5.0,
        "energy set_param: Gf=-12 should bind far more than default Gf=2 (got " +
            std::to_string(ab(r_strong)) + " vs " + std::to_string(ab(r_default)) + ")");
  check(ab(r_weak) < ab(r_default) - 5.0,
        "energy set_param: Gf=+12 should bind far less than default (got " +
            std::to_string(ab(r_weak)) + " vs " + std::to_string(ab(r_default)) + ")");

  // Overriding Ea0 must re-resolve the exp(...) rate expression without error.
  auto r_ea = run_with(xml, {{"Ea0", 3.0}}, 40.0, 41, /*seed=*/1);
  check(r_ea.n_times() > 0 && ab(r_ea) >= 0.0,
        "energy set_param: Ea0 override should re-resolve the rate expression and run cleanly");
}

// BNG2's writeXML emits BOTH `<Parameter value=>` — already collapsed to a
// number — and `<Parameter expr=>`, the symbolic derivation.  RuleMonkey
// resolves `value` at load time, deliberately, because that is what NFsim
// reads and BNG2 sometimes writes fewer digits there than `expr` carries.
// The trap (issue #23) was that the set_param cascade ALSO re-resolved
// `value`: a collapsed number re-resolves to itself, so an override could
// never reach a derived parameter.  A dose-response scan driven by
// set_param silently reran the XML's default dose at every point, with no
// error — the divergence only showed up against NFsim, whose bngsim
// binding re-bakes the XML per point.
//
// The cascade now re-derives from `expr`, gated on the value actually
// moving under the override, so anything the override does not reach keeps
// its loaded `value` digit for digit.  Both halves are asserted below;
// derived_param_model.xml cannot cover this because it is hand-authored
// with the expression in `value=` and no `expr=` at all, which is exactly
// how the bug hid from the existing tests.
//
// Fixture is real BNG2 output:
//   AT_nM  value="1"           expr="1"                        (the dose knob)
//   LT     value="1806.6422"   expr="((AT_nM*1e-9)*NA)*V_sim"  (derived)
//   NA     value="6.0221408e+23" expr="6.02214076e23"          (round-tripped short)
//   <Species concentration="LT" name="L(r1,r2)">
void test_bng2_expr_derived_seed(const std::string& xml) {
  const rulemonkey::RuleMonkeySimulator probe(xml);
  check(probe.get_parameter("AT_nM") == 1.0, "fixture sanity: parsed AT_nM should be 1");
  check(probe.get_parameter("LT") == 1806.6422,
        "fixture sanity: parsed LT should be the XML's value= literal, not its expr=");

  rulemonkey::RuleMonkeySimulator sim(xml);
  sim.set_param("AT_nM", 68.0);

  // The derivation re-runs against the full value of NA, 6.02214076e23, as
  // BNG2.pl's setParameter does, and not the 6.0221408e+23 in `value=`
  // (issue #267): BNG2 2.9.7 gives 122851.671504 as well.
  const double expected_lt = ((68.0 * 1e-9) * 6.02214076e23) * probe.get_parameter("V_sim");
  check(sim.get_parameter("LT") == expected_lt,
        "BNG2 expr cascade: set_param(AT_nM, 68) should re-derive LT to " +
            std::to_string(expected_lt) + " (got " + std::to_string(sim.get_parameter("LT")) + ")");
  check(sim.get_parameter("LT") > 68.0 * 1806.0,
        "BNG2 expr cascade: a 68x dose must not leave LT at its XML-time value");

  // …and the seed population follows it.  Obs_L_tot counts L molecules, so
  // at t=0 it is exactly the truncated LT (NFsim-parity truncation).
  sim.initialize(/*seed=*/1);
  const double l_at_zero = sim.get_observable_values()[0];
  check(l_at_zero == std::trunc(expected_lt),
        "BNG2 expr cascade: seeded L count should be trunc(LT)=" +
            std::to_string(std::trunc(expected_lt)) + " (got " + std::to_string(l_at_zero) + ")");
  sim.destroy_session();

  // The gate: an override must not perturb anything outside its dependency
  // cone.  Every other parameter keeps the loaded `value` BIT-identically —
  // re-deriving them all from `expr` would silently re-round the model.
  for (const auto& name : probe.parameter_names()) {
    if (name == "AT_nM" || name == "LT")
      continue;
    check(sim.get_parameter(name) == probe.get_parameter(name),
          "BNG2 expr cascade: unrelated parameter '" + name +
              "' must keep its loaded value= bit-identically under an override");
  }
  // Sharpest instance of the above.  BNG2 wrote NA as value="6.0221408e+23"
  // expr="6.02214076e23" — the two differ in the 9th digit, far beyond any
  // rounding noise — so a gate-less cascade would visibly move NA (and with
  // it every rate constant derived from NA) the moment ANY set_param call
  // was made, anywhere in the model.  The loaded value must survive.
  const double na_loaded = probe.get_parameter("NA");
  const double na_from_expr = 6.02214076e23;
  check(std::abs(na_loaded - na_from_expr) / na_loaded > 1e-10,
        "fixture sanity: NA's value= and expr= should be distinguishably different doubles");
  check(sim.get_parameter("NA") == na_loaded,
        "BNG2 expr cascade: NA must stay on its loaded value=, not be re-rounded to its expr=");
}

// clear_param_overrides must restore the fields apply_overrides BAKED into
// the parsed model, not just the parameter map.  The pre-existing
// test_clear_param_overrides never ran between the set and the clear, so
// nothing had been baked yet and the gap stayed hidden: apply_overrides
// early-returned on an empty override map and left the previous run's
// overridden seed concentration in place.  get_parameter() reported the
// restored value while the engine kept simulating the cleared override.
void test_clear_override_restores_after_run(const std::string& xml) {
  rulemonkey::RuleMonkeySimulator sim(xml);
  sim.set_block_same_complex_binding(true);

  auto r_default = sim.run({0.0, 1.0, 2}, /*seed=*/1);
  check(initial_value(r_default, "A_1") == 500.0, "fixture sanity: default A_tot seeds 500");

  sim.set_param("A_base", 20.0); // A_tot = 20*5 = 100
  auto r_over = sim.run({0.0, 1.0, 2}, /*seed=*/1);
  check(initial_value(r_over, "A_1") == 100.0, "override run should seed 100");

  sim.clear_param_overrides();
  check(sim.get_parameter("A_tot") == 500.0, "clear should restore A_tot in get_parameter");
  auto r_restored = sim.run({0.0, 1.0, 2}, /*seed=*/1);
  check(initial_value(r_restored, "A_1") == 500.0,
        "clear_param_overrides after a run should restore the seeded count to 500, not leave "
        "the baked override at 100");

  // Same contract for the rate constants baked into RateLaw::rate_value.
  // kp_base=0 cascades to kp=0, so no dimer can form; after the clear the
  // forward reaction must come back to life.
  rulemonkey::RuleMonkeySimulator rate_sim(xml);
  rate_sim.set_block_same_complex_binding(true);
  rate_sim.set_param("kp_base", 0.0);
  auto r_dead = rate_sim.run({0.0, 20.0, 21}, /*seed=*/1);
  check(final_value(r_dead, "AA_1") == 0.0, "kp_base=0 run should produce no dimers");

  rate_sim.clear_param_overrides();
  auto r_alive = rate_sim.run({0.0, 20.0, 21}, /*seed=*/1);
  check(final_value(r_alive, "AA_1") > 0.0,
        "clear_param_overrides after a run should un-bake the zeroed rate constant, not leave "
        "the forward reaction dead");
}

} // namespace

int main(int argc, char* argv[]) {
  if (argc < 7) {
    std::fprintf(stderr,
                 "usage: %s <A_plus_A.xml> <ft_mm_ratelaw.xml> <derived_param_model.xml> "
                 "<out_of_order_param_model.xml> <ft_energy_arrhenius.xml> "
                 "<bench_blbr_cooperativity_posner2004.xml>\n",
                 argv[0]);
    return 2;
  }
  const std::string a_plus_a = argv[1];
  const std::string mm_model = argv[2];
  const std::string derived = argv[3];
  const std::string out_of_order = argv[4];
  const std::string energy_model = argv[5];
  const std::string bng2_expr_model = argv[6];

  try {
    test_ele_rate(a_plus_a);
    test_initial_concentration(a_plus_a);
    test_mm_rate(mm_model);
    test_clear_param_overrides(a_plus_a);
    test_add_molecules_session(a_plus_a);
    test_session_active_throws(a_plus_a);
    test_setparam_to_default_is_noop(a_plus_a);
    test_get_parameter_reflects_overrides(a_plus_a);
    test_setparam_rejects_unknown_name(a_plus_a);
    test_derived_parameter_cascade(derived);
    test_out_of_order_cascade(out_of_order);
    test_simulate_t_start_validation(a_plus_a);
    test_energy_setparam(energy_model);
    test_bng2_expr_derived_seed(bng2_expr_model);
    test_clear_override_restores_after_run(derived);
  } catch (const std::exception& e) {
    std::fprintf(stderr, "ERROR: %s\n", e.what());
    return 2;
  }

  if (g_failures > 0) {
    std::fprintf(stderr, "\n%d assertion(s) failed\n", g_failures);
    return 1;
  }
  std::fprintf(stderr, "OK: set_param reaches Ele/MM/initial-conc/eBNGL-energy rates, "
                       "get_parameter is coherent, unknown names throw, derived parameters "
                       "cascade in declaration and reverse-dependency order, BNG2 expr= "
                       "derivations re-derive seed amounts without disturbing untouched "
                       "parameters, and clearing an override un-bakes a prior run\n");
  return 0;
}
