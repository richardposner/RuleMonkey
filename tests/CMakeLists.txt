# Smoke test: parses an XML model and runs a short simulation.
set(_rulemonkey_test_dir "${PROJECT_SOURCE_DIR}/tests")
set(_rulemonkey_private_include_dir "${PROJECT_SOURCE_DIR}/cpp/rulemonkey")

add_executable(smoke_test cpp/smoke_test.cpp)
target_link_libraries(smoke_test PRIVATE rulemonkey)

add_test(
    NAME smoke_test
    COMMAND smoke_test ${_rulemonkey_test_dir}/reference/nfsim/xml/A_plus_A.xml
)

# set_param regression: verifies overrides reach the engine for Ele
# rate constants, MM rate constants, and initial species
# concentrations.  Without the apply_overrides re-resolve fix these
# paths silently ignored set_param.
add_executable(set_param_test cpp/set_param_test.cpp)
target_link_libraries(set_param_test PRIVATE rulemonkey)

add_test(
    NAME set_param_test
    COMMAND set_param_test
        ${_rulemonkey_test_dir}/reference/nfsim/xml/A_plus_A.xml
        ${_rulemonkey_test_dir}/models/feature_coverage/xml/ft_mm_ratelaw.xml
        ${_rulemonkey_test_dir}/cpp/derived_param_model.xml
        ${_rulemonkey_test_dir}/cpp/out_of_order_param_model.xml
        ${_rulemonkey_test_dir}/models/feature_coverage/xml/ft_energy_arrhenius.xml
        ${_rulemonkey_test_dir}/reference/nfsim/xml/bench_blbr_cooperativity_posner2004.xml
)

# Corpus-wide guard (issue #23): a no-op set_param switches the parameter
# cascade onto the `<Parameter expr=>` source, and no model's parameters
# may drift off their loaded `<Parameter value=>` when it does.  Load-only,
# so the whole 180+ model tree sweeps in about a second.
add_executable(param_expr_gate_test cpp/param_expr_gate_test.cpp)
target_link_libraries(param_expr_gate_test PRIVATE rulemonkey)

add_test(
    NAME param_expr_gate_test
    COMMAND param_expr_gate_test ${_rulemonkey_test_dir}
)

# A derived parameter written with an operator only BNG2 has (`**`, `!`, `~`,
# `~=`) follows set_param, set_params and parameter_scan into the rates and
# seed amounts behind it, and an override that reaches an expression with no
# value is refused.  Both used to leave the loaded value without a word.
add_executable(param_operators_test cpp/param_operators_test.cpp)
target_link_libraries(param_operators_test PRIVATE rulemonkey)

add_test(
    NAME param_operators_test
    COMMAND param_operators_test
        ${_rulemonkey_test_dir}/cpp/param_operators_model.xml
        ${CMAKE_CURRENT_BINARY_DIR}/param_operators_scratch.xml
)

# An override that reaches a parameter whose `expr=` did not give its own
# `value=` at load is refused (issue #258).  It used to keep the loaded value
# without a word.  A condition on a zero that BNG2.pl counts as true, which
# ExprTk does not, is read as BNG2.pl reads it (issue #270).  Any other is
# worked out from the full values of what it reads, as BNG2.pl does, and not
# from the eight digits of them in the XML (issue #267).
add_executable(param_disagreement_test cpp/param_disagreement_test.cpp)
target_link_libraries(param_disagreement_test PRIVATE rulemonkey)

add_test(
    NAME param_disagreement_test
    COMMAND param_disagreement_test
        ${_rulemonkey_test_dir}/cpp/param_disagreement_model.xml
        ${CMAKE_CURRENT_BINARY_DIR}/param_disagreement_scratch.xml
)

# Functions, energy patterns and Arrhenius rates read the full values of the
# parameters, and not the eight digits of them in the XML (issue #269).
add_executable(function_parameters_test cpp/function_parameters_test.cpp)
target_link_libraries(function_parameters_test PRIVATE rulemonkey)

add_test(
    NAME function_parameters_test
    COMMAND function_parameters_test
        ${_rulemonkey_test_dir}/cpp/function_parameters_model.xml
        ${CMAKE_CURRENT_BINARY_DIR}/function_parameters_scratch.xml
)

# A number such as `1D3`, which BNG2.pl takes and ExprTk reads as 1*D3, is
# refused by name wherever RuleMonkey reads an expression.
add_executable(bng2_number_test cpp/bng2_number_test.cpp)
target_link_libraries(bng2_number_test PRIVATE rulemonkey)

add_test(
    NAME bng2_number_test
    COMMAND bng2_number_test
        ${_rulemonkey_test_dir}/cpp/bng2_number_model.xml
        ${CMAKE_CURRENT_BINARY_DIR}/bng2_number_scratch.xml
)

# A negative number raised to a power in a function or an energy, in XML from
# BNG2.pl 2.9.3, which writes (-2)^k as `-2^k` (issue #261).  It used to be
# read as -(2^k).
add_executable(negative_base_test cpp/negative_base_test.cpp)
target_link_libraries(negative_base_test PRIVATE rulemonkey)

add_test(
    NAME negative_base_test
    COMMAND negative_base_test
        ${_rulemonkey_test_dir}/cpp/negative_base_model.xml
        ${CMAKE_CURRENT_BINARY_DIR}/negative_base_scratch.xml
)

# Seed-species amount API (issue #23): introspection plus pin/release of
# the initial population, so a driver can walk a dose-response curve on
# one loaded model instead of re-baking an XML per point.  Covers the two
# shapes set_param cannot reach — a literal <Species concentration=> with
# no parameter behind it, and a Fixed="1" clamp target.
add_executable(initial_amount_test cpp/initial_amount_test.cpp)
target_link_libraries(initial_amount_test PRIVATE rulemonkey)

add_test(
    NAME initial_amount_test
    COMMAND initial_amount_test
        ${_rulemonkey_test_dir}/reference/nfsim/xml/A_plus_A.xml
        ${_rulemonkey_test_dir}/models/feature_coverage/xml/ft_clamped_species.xml
)

# Pool bookkeeping under churn (issue #62): the type index, the live-molecule
# tally, and the Species complex walk each trade an O(population) scan for an
# O(1) side table, so each can now be silently wrong rather than merely slow.
# The model conserves Xn+Yn and Zmol by construction and changes its total
# molecule count only through a zero-order synthesis, which makes every
# assertion — including the population a molecule limit stops at — an exact
# integer.
add_executable(pool_churn_test cpp/pool_churn_test.cpp)
target_link_libraries(pool_churn_test PRIVATE rulemonkey)

add_test(
    NAME pool_churn_test
    COMMAND pool_churn_test ${_rulemonkey_test_dir}/cpp/pool_churn_model.xml
)

# Seed-species build (issue #67): `init_species` resolves each seed species
# once and stamps out its copies, instead of redoing the component mapping,
# the state lookups and the bond endpoints per copy.  The model's seed species
# list their components out of the molecule type's declaration order — which
# BNG2's writeXML never emits, hence the hand-edited XML — so the mapping the
# walk resolves is not the identity, and every count the test makes is a
# hand-derived integer.  The last arm runs past the seed, where the Debug/ASan
# canonical-label self-check covers a newborn complex no longer marking itself
# dirty.
add_executable(seed_build_test cpp/seed_build_test.cpp)
target_link_libraries(seed_build_test PRIVATE rulemonkey)

add_test(
    NAME seed_build_test
    COMMAND seed_build_test ${_rulemonkey_test_dir}/cpp/seed_build_model.xml
)

# The molecule pool itself (issue #127), driven directly rather than through a
# simulation: 20,000 random edits, and after each one the complexes, cycle
# counts, type lists, change lists and a save/load round trip are checked
# against a plain copy of the bond graph.  Needs PRIVATE access to
# cpp/rulemonkey/agent_pool.hpp, whose inline functions read gates the
# library's compile definitions set, so the test takes the same definitions:
# two versions of one inline function must not meet in one program, and the
# Debug and ASan builds then run the pool's index self-check here too.
add_executable(agent_pool_test cpp/agent_pool_test.cpp)
target_link_libraries(agent_pool_test PRIVATE rulemonkey)
target_include_directories(agent_pool_test PRIVATE ${_rulemonkey_private_include_dir})
target_compile_definitions(agent_pool_test PRIVATE
    $<TARGET_PROPERTY:rulemonkey,COMPILE_DEFINITIONS>)

add_test(NAME agent_pool_test COMMAND agent_pool_test)

# The set of molecules an event carries from step to step (issue #133), against
# std::set.  Needs PRIVATE access to cpp/rulemonkey/mol_set.hpp.
add_executable(mol_set_test cpp/mol_set_test.cpp)
target_link_libraries(mol_set_test PRIVATE rulemonkey)
target_include_directories(mol_set_test PRIVATE ${_rulemonkey_private_include_dir})
add_test(NAME mol_set_test COMMAND mol_set_test)

# Per-molecule rule tables split by rule shape (issue #71): a rule now carries
# a narrow row every shape reads and, only where its shape reads one, a second
# wide row that must stay exactly as long as the first.  The model runs one
# rule of each wide-row group plus one of the no-wide-row shape over molecules
# made by maker rules, so every arm is priced on table rows created after the
# session build sized them.  Structural assertions are exact; the four arm
# means are 4-sigma bands against analytic references, and price each arm
# rather than merely observing that it fired.
add_executable(rule_table_shape_test cpp/rule_table_shape_test.cpp)
target_link_libraries(rule_table_shape_test PRIVATE rulemonkey)

add_test(
    NAME rule_table_shape_test
    COMMAND rule_table_shape_test ${_rulemonkey_test_dir}/cpp/rule_table_shape_model.xml
)

# The per-rule side-table accounting the `[RM tables]` stderr block reports
# (issue #71), which is what `harness/rule_table_footprint.py` sweeps the
# corpora with to price the arena-sized sizing of those tables.  Three
# fixtures already in the tree, between them covering every bucket: the
# narrow and wide per-molecule rows and a seedless rule that holds no table
# (pool_churn), an n-ary rule's per-slot count tables and its Fenwick
# samplers over a seed type above threshold (trimolecular), and one rule per
# wide-half group (rule_table_shape).  The row widths are pinned exactly: a
# byte added to either per-molecule struct is a byte per molecule per rule of
# resident memory for the whole run, which is the change #71 says has to be
# made deliberately.
add_executable(rule_table_footprint_test cpp/rule_table_footprint_test.cpp)
target_link_libraries(rule_table_footprint_test PRIVATE rulemonkey)

add_test(
    NAME rule_table_footprint_test
    COMMAND rule_table_footprint_test
        ${_rulemonkey_test_dir}/cpp/pool_churn_model.xml
        ${_rulemonkey_test_dir}/cpp/trimolecular_model.xml
        ${_rulemonkey_test_dir}/cpp/rule_table_shape_model.xml
        ${CMAKE_CURRENT_BINARY_DIR}/rule_table_footprint_stderr.txt
)

# Observable values at session build (issue #65): the tracked observables are
# settled out of the incremental tracker's tables instead of being full-walked
# a second time, so what a run starts from is now derived rather than measured.
# The model's seed species make every t=0 count hand-computable, and the second
# check compares the seeded reading against a from-scratch walk of the same
# initial pool across two sessions.
add_executable(init_obs_seed_test cpp/init_obs_seed_test.cpp)
target_link_libraries(init_obs_seed_test PRIVATE rulemonkey)

add_test(
    NAME init_obs_seed_test
    COMMAND init_obs_seed_test ${_rulemonkey_test_dir}/cpp/init_obs_seed_model.xml
)

# Homodimer rate parity: small-N steady state of A+A<->AA must match the
# chemical-master-equation analytic mean.  Pins down the same_components
# branch in compute_propensity (`(a·b − Σ count_a·count_b)·sf`) plus the
# retry-until-distinct sampler against the CME — a regression in either
# would shift the equilibrium population by O(1/N).  The same against the
# CME for same-site rules whose two patterns differ (issue #215), where
# BNG2's symmetry factor 1 makes every ordered pair a reaction, and for a
# molecule holding a site for each pattern, which must not pair with itself.
# Two arms run whole complexes to an analytic mean: one whose two reactants
# are both counted on the first molecule of each complex, though they bind
# on different ones, and one whose bond is made inside a reactant with a
# same-type pure-context partner, which the loader keeps off the same-site
# path.
add_executable(homodimer_rate_test cpp/homodimer_rate_test.cpp)
target_link_libraries(homodimer_rate_test PRIVATE rulemonkey)

add_test(
    NAME homodimer_rate_test
    COMMAND homodimer_rate_test
        ${_rulemonkey_test_dir}/reference/nfsim/xml/A_plus_A.xml
        ${_rulemonkey_test_dir}/cpp/same_site_asym_model.xml
)

# DOR1 rate parity (issue #34): a bimolecular rule with ONE tagged reactant
# and a local-function rate.  No branch of the propensity code covered that
# shape, so the rule fired once and then read a never-populated accumulator
# as its propensity — silently inert.  Four arms (tag on either reactant,
# molecule vs complex observable scope, single- vs multi-molecule tagged
# pattern) are checked against an exact binomial death-process oracle.
add_executable(local_fcn_bimol_test cpp/local_fcn_bimol_test.cpp)
target_link_libraries(local_fcn_bimol_test PRIVATE rulemonkey)

add_test(
    NAME local_fcn_bimol_test
    COMMAND local_fcn_bimol_test
        ${_rulemonkey_test_dir}/models/feature_coverage/xml/ft_local_fcn_bimol.xml
)

# symmetry_factor on an MM(kcat,Km) rate law (issue #37): every rate law but
# the Michaelis-Menten branch applied BNG2's factor, and no corpus model
# paired one with MM.  The factor scales the substrate COUNT inside the law,
# not the finished propensity — MM is nonlinear in that count, so the two
# differ everywhere except below saturation.  Three arms (symmetric dimer
# saturated, symmetric dimer linear, asymmetric control) against a mean-field
# firing-count oracle; no single regime separates all three candidates.
add_executable(mm_symmetry_test cpp/mm_symmetry_test.cpp)
target_link_libraries(mm_symmetry_test PRIVATE rulemonkey)

add_test(
    NAME mm_symmetry_test
    COMMAND mm_symmetry_test
        ${_rulemonkey_test_dir}/cpp/mm_symmetry_model.xml
)

# The Km <= 0 boundary of MM(kcat,Km) (issue #46).  The division guard
# answered 0 at Km == 0, where the limit is kcat*min(S,E), so the rule went
# silently inert (and a model starting at S > E froze the moment its
# substrate decayed to S == E); the naive sFree cancelled catastrophically on
# the approach (17% fast at Km=1e-14, dead below ~1e-15); and a negative Km
# passed its NaN through as the propensity, which the sampler then drew
# events against.  Closed-form oracles, no external simulator.
add_executable(mm_km_domain_test cpp/mm_km_domain_test.cpp)
target_link_libraries(mm_km_domain_test PRIVATE rulemonkey)

add_test(
    NAME mm_km_domain_test
    COMMAND mm_km_domain_test
        ${_rulemonkey_test_dir}/models/feature_coverage/xml/ft_mm_ratelaw.xml
)

# Load-time diagnostics for the two MM(kcat,Km) constructs RM reads one way
# and cannot verify (issue #45): a substrate pattern matching more than one
# species, where BNG2's network expansion gives each matching species its own
# copy of the enzyme pool, and a symmetry_factor on a rule that transforms
# both reactant patterns, where the scalar cannot be attributed to a slot.
# Both are Warn severity; mm_symmetry_model is the negative control.
add_executable(mm_diagnostics_test cpp/mm_diagnostics_test.cpp)
target_link_libraries(mm_diagnostics_test PRIVATE rulemonkey)

add_test(
    NAME mm_diagnostics_test
    COMMAND mm_diagnostics_test
        ${_rulemonkey_test_dir}/cpp/mm_diagnostics_model.xml
        ${_rulemonkey_test_dir}/cpp/mm_symmetry_model.xml
)

# Observable scope inside a local function (issue #38): an observable applied
# to the function's tag is local, a bare one is global, and BNG2's XML marks
# both identically — the split only survives in the <Expression>.  RM
# localized every one of them, so a bare observable read 0 and its rule went
# silently inert.  Covers the unimolecular and bimolecular propensity paths,
# one observable used at both scopes across two functions (which the union of
# per-function local sets cannot express), a bare observable whose value moves
# mid-run, and the warning for both scopes inside a single function.
add_executable(local_fcn_global_obs_test cpp/local_fcn_global_obs_test.cpp)
target_link_libraries(local_fcn_global_obs_test PRIVATE rulemonkey)

add_test(
    NAME local_fcn_global_obs_test
    COMMAND local_fcn_global_obs_test
        ${_rulemonkey_test_dir}/models/feature_coverage/xml/ft_local_fcn_global_obs.xml
        ${_rulemonkey_test_dir}/models/feature_coverage/xml/ft_local_fcn_mixed_scope.xml
        ${_rulemonkey_test_dir}/cpp/local_fcn_mixed_ref_model.xml
)

# `reactant_N()` in a rate law (issue #59): the empty-bodied placeholder a
# BNGL model declares when it wants the match count of a rule's Nth reactant
# pattern inside that rule's own rate law.  RM read it as the constant zero,
# so any rate law built on one evaluated to zero and the rule never fired —
# no exception, no warning, just a run with no events.  Pins the reported
# rate value, the propensity behind it (measured as the firing fraction at
# the mean waiting time), the coverage model's placeholder arms against
# their observable-only controls, and the two shapes RM refuses at load.
add_executable(reactant_count_rate_test cpp/reactant_count_rate_test.cpp)
target_link_libraries(reactant_count_rate_test PRIVATE rulemonkey)

add_test(
    NAME reactant_count_rate_test
    COMMAND reactant_count_rate_test
        ${_rulemonkey_test_dir}/cpp/reactant_count_nucleation_model.xml
        ${_rulemonkey_test_dir}/models/feature_coverage/xml/ft_reactant_count_rate.xml
        ${_rulemonkey_test_dir}/cpp/reactant_count_arity_model.xml
        ${_rulemonkey_test_dir}/cpp/reactant_count_local_fcn_model.xml
        ${_rulemonkey_test_dir}/cpp/reactant_count_total_rate_model.xml
)

# The same placeholder reached through a helper function (issue #59): RM
# bound the rule's counts for the rate law's own evaluation only, so a rate
# law reading `reactant_1()` through `g()` read g's settled slot, zero, and
# the rule never fired.  Pins each helper shape against its closed form (a
# chain in BNG2's order and hand-reordered, a helper two rules read, a TFUN
# counter, and the placeholder as the whole rate law), the function values
# each sample reports, and the load-time refusal of a local rate law that
# reaches the placeholder through a helper.
add_executable(reactant_count_helper_test cpp/reactant_count_helper_test.cpp)
target_link_libraries(reactant_count_helper_test PRIVATE rulemonkey)

add_test(
    NAME reactant_count_helper_test
    COMMAND reactant_count_helper_test
        ${_rulemonkey_test_dir}/cpp/reactant_count_helper_model.xml
        ${_rulemonkey_test_dir}/cpp/reactant_count_shared_helper_model.xml
        ${_rulemonkey_test_dir}/cpp/reactant_count_bare_model.xml
        ${_rulemonkey_test_dir}/cpp/reactant_count_tfun_counter_model.xml
        ${_rulemonkey_test_dir}/cpp/reactant_count_local_helper_model.xml
)

# Cost of that rescan (issue #40): #38 made a local rate reading ANY global
# rescan every instance after every event, when what gates an O(N) rescan is
# whether the global actually moved — and a bare observable is usually a
# volume, a total or a clock that never does.  Runs a 22000-instance model
# whose bare observable is constant against a twin with that observable
# folded into a parameter, and requires the two to agree on the trajectory
# (the skip is exact) AND on the wall time (the skip is free).  The twin also
# covers the other direction: add_molecules moves the observable from outside
# the event loop, and the rates have to follow.
add_executable(local_fcn_rescan_gate_test cpp/local_fcn_rescan_gate_test.cpp)
target_link_libraries(local_fcn_rescan_gate_test PRIVATE rulemonkey)

add_test(
    NAME local_fcn_rescan_gate_test
    COMMAND local_fcn_rescan_gate_test
        ${_rulemonkey_test_dir}/models/feature_coverage/xml/ss_local_fcn_const_global.xml
        ${_rulemonkey_test_dir}/cpp/local_fcn_const_global_folded_model.xml
)

# What a local rate reads as the clock.  The loader matched names, so a tag
# named `t`, an observable named `time` and a parameter named `t` each put
# their rule on the clock-driven path or the global-rescan path, and the rule
# repriced every instance at every event and every integration node: 565,082
# local-rate evaluations by t = 1 where its twin makes 200.  Each fixture
# runs against a twin that only renames the symbol, and must match it
# exactly in trajectory and in the per-rule count of local-rate evaluations
# (the RM_PRINT_TIMING report).  A rate that does read the clock through the
# bare alias `t`, or a bare `time` no symbol takes, must still run exactly
# as `time()`, and the count must cover both factors of a FunctionProduct
# rate law.
add_executable(local_fcn_clock_names_test cpp/local_fcn_clock_names_test.cpp)
target_link_libraries(local_fcn_clock_names_test PRIVATE rulemonkey)

add_test(
    NAME local_fcn_clock_names_test
    COMMAND local_fcn_clock_names_test
        ${_rulemonkey_test_dir}/cpp/local_fcn_clock_names_model.xml
        ${_rulemonkey_test_dir}/cpp/local_fcn_clock_names_twin_model.xml
        ${_rulemonkey_test_dir}/cpp/local_fcn_param_t_model.xml
        ${_rulemonkey_test_dir}/cpp/local_time_rate_model.xml
        ${_rulemonkey_test_dir}/cpp/local_time_rate_bare_t_model.xml
        ${_rulemonkey_test_dir}/cpp/local_time_rate_bare_time_model.xml
        ${_rulemonkey_test_dir}/models/feature_coverage/xml/nf_function_product.xml
        ${CMAKE_CURRENT_BINARY_DIR}/local_fcn_clock_names_stderr.txt
)

# The non-local counterpart (issue #79): a rate law reading a *Species*
# observable was excluded from the incremental tracker and full-walked the
# pool after every event, so a one-rule model went quadratic in its seed
# population (511 us/event at 100k R against a flat ~3 us).  Arm 1 runs the
# defect shape against a twin that differs only in the observable's type —
# Molecules, already maintained per-event — and requires the two to agree on
# the trajectory (the rate law reads a settled value) AND on the wall time
# (the settling is O(dirty complexes), not O(pool)).  Arm 2 declares one
# Species pattern twice, read and unread, over a polymerising pool: only the
# read one takes the per-event flush, and the dead-complex side channel they
# share is drained rather than copied, so the two must still agree.
add_executable(dynamic_rate_species_obs_test cpp/dynamic_rate_species_obs_test.cpp)
target_link_libraries(dynamic_rate_species_obs_test PRIVATE rulemonkey)

add_test(
    NAME dynamic_rate_species_obs_test
    COMMAND dynamic_rate_species_obs_test
        ${_rulemonkey_test_dir}/cpp/dynamic_rate_species_obs_model.xml
        ${_rulemonkey_test_dir}/cpp/dynamic_rate_molecules_obs_model.xml
        ${_rulemonkey_test_dir}/cpp/dynamic_rate_species_cx_model.xml
)

# Species observables whose quantity relation a count of zero satisfies
# (issue #218): `R()<1`, `R()<=1`, `R()==0`.  BNG2 counts every species the
# relation passes on, including those with no match at all.  Exact counts on
# the issue's static model, at session build and after each session-API change
# to the pool, and exact equalities along trajectories of the two BNG2-oracle
# models between observables counted by the sample-time walk, by the tracker
# at sample time and by the tracker after every event.  Also the rate the
# tracker seeds at session build, read by the only rule that can fire at
# t=0, and the load-time refusal of a relation BNGL cannot write.
add_executable(species_zero_count_test cpp/species_zero_count_test.cpp)
target_link_libraries(species_zero_count_test PRIVATE rulemonkey)

add_test(
    NAME species_zero_count_test
    COMMAND species_zero_count_test
        ${_rulemonkey_test_dir}/cpp/species_zero_static_model.xml
        ${_rulemonkey_test_dir}/cpp/species_zero_seed_model.xml
        ${_rulemonkey_test_dir}/bng_oracle/xml/species_zero_bind.xml
        ${_rulemonkey_test_dir}/bng_oracle/xml/species_zero_count.xml
        ${CMAKE_CURRENT_BINARY_DIR}/species_zero_count_state.txt
)

# An observable whose pattern joins molecules by `.` (issue #237): the count
# the event loop keeps must equal a full recount of the same pool, while
# events three bonds from the counted molecule change what it matches.  Runs
# the bng_oracle model observable_dot_joined, whose means that suite scores.
add_executable(observable_dot_test cpp/observable_dot_test.cpp)
target_link_libraries(observable_dot_test PRIVATE rulemonkey)

add_test(
    NAME observable_dot_test
    COMMAND observable_dot_test
        ${_rulemonkey_test_dir}/bng_oracle/xml/observable_dot_joined.xml
)

# The same comparison on observables whose patterns are all one molecule,
# which after an event are recounted only where it changed a component they
# read (issue #172).  Chains that break and rejoin, molecules made and
# deleted, and one that takes the slot of a deleted one of another type.
add_test(
    NAME observable_index_test
    COMMAND observable_dot_test ${_rulemonkey_test_dir}/cpp/observable_index_model.xml
)

# And on observables of molecules joined by bonds (issue #173): chains, rings,
# two sites of one name, a state that changes two bonds from the molecule it is
# counted at, and a bond broken or a molecule deleted in the middle of a match.
# Audited every tenth event: a row left stale stays so, and every event would
# take two minutes under ASan.
add_test(
    NAME observable_index_bonded_test
    COMMAND observable_dot_test
        ${_rulemonkey_test_dir}/cpp/observable_index_bonded_model.xml
)
set_tests_properties(
    observable_index_bonded_test PROPERTIES ENVIRONMENT "RM_RECOUNT_AUDIT_EVERY=10"
)

# And on Species observables of chains that break and rejoin, where a
# complex's count moves with its members and no molecule's own count does.
add_test(
    NAME observable_rejoin_test
    COMMAND observable_dot_test ${_rulemonkey_test_dir}/cpp/observable_rejoin_model.xml
)

# The site index on rules whose reactants are molecules joined by bonds
# (issue #135): chains, rings, repeated component names, a molecule deleted
# from the middle of a chain, two bonds broken at once, and a molecule type
# with more than 64 components.  slot_product is the same for reactants of two
# pieces no bond joins, counted as a product (issue #174), and local_counts
# for rules with a local rate, whose counts the index looks after and whose
# rates it does not (issue #175).  What checks the rules is the recount audit,
# after every event, and for the product the walk it replaced, so this has
# teeth in the Debug and ASan builds; a Release build has neither and compares
# the observables only.
foreach(_model site_index site_index_wide slot_product local_counts)
    add_test(
        NAME ${_model}_test
        COMMAND observable_dot_test ${_rulemonkey_test_dir}/cpp/${_model}_model.xml
    )
    set_tests_properties(${_model}_test PROPERTIES ENVIRONMENT "RM_RECOUNT_AUDIT_EVERY=1")
endforeach()

# The multi-pattern half of the same defect (issue #81).  #80 admitted a
# Species observable to the tracker only when it declared exactly one
# pattern, so a multi-pattern one kept the per-event O(pool) walk.  Lifting
# the restriction is a semantics change as much as a gate change: the full
# walk counts a complex once per pattern that passes and applies each
# pattern's quantity relation to that pattern's own complex-wide count, so
# the per-complex tally had to go per pattern.  Arm 1 is the cost shape,
# against a Molecules twin that is exact on trajectory and cost.  Arm 2
# pins the semantics on a seed whose answer is computable by hand — every
# seeded trimer satisfies both patterns of two different observables, so a
# merged tally would report half — and then re-checks every observable
# against a from-scratch walk after a polymerising run.  Arm 3 covers the
# one pattern shape that has no `molecules[0]` to key the tracker's tables
# off — an empty `<ListOfMolecules>`, reachable only from hand-written XML
# — which segfaulted the seeding walk before the first sample.
add_executable(multi_pattern_species_obs_test cpp/multi_pattern_species_obs_test.cpp)
target_link_libraries(multi_pattern_species_obs_test PRIVATE rulemonkey)

add_test(
    NAME multi_pattern_species_obs_test
    COMMAND multi_pattern_species_obs_test
        ${_rulemonkey_test_dir}/cpp/multi_pattern_species_obs_model.xml
        ${_rulemonkey_test_dir}/cpp/multi_pattern_molecules_obs_model.xml
        ${_rulemonkey_test_dir}/cpp/multi_pattern_species_cx_model.xml
        ${_rulemonkey_test_dir}/cpp/empty_pattern_obs_model.xml
)

# save_state / load_state regression: round-trip a mid-run snapshot
# back into a fresh simulator and verify (a) the continuation matches
# the same session continued in process, sample for sample (not an
# uninterrupted run: the draw that overshoots the save point is spent,
# issue #89), (b) loading state from a structurally different XML is
# refused via the schema fingerprint, and (c) the pre-V2 marker is
# refused outright.
add_executable(save_load_test cpp/save_load_test.cpp)
target_link_libraries(save_load_test PRIVATE rulemonkey)

add_test(
    NAME save_load_test
    COMMAND save_load_test
        ${_rulemonkey_test_dir}/reference/nfsim/xml/A_plus_A.xml
        ${_rulemonkey_test_dir}/models/feature_coverage/xml/ft_mm_ratelaw.xml
)

# A truncated or corrupt state file fails at load with an error naming the
# file and the fault (issue #224).  load_state used the counts and ids it
# read unchecked: a file cut short hung or failed with `vector`, and an id
# out of range segfaulted.  The test loads every prefix of a saved file and
# one corruption per check the reader makes (ids out of range, a bond that is
# not mutual, a complex its bonds do not connect, free lists that miss a
# slot, ...), and checks the round trip still matches the in-process run.
# The model has bonds, component states and free slots.  Run under the asan
# preset too, where an unchecked index is a heap-buffer-overflow.
add_executable(state_file_validation_test cpp/state_file_validation_test.cpp)
target_link_libraries(state_file_validation_test PRIVATE rulemonkey)

add_test(
    NAME state_file_validation_test
    COMMAND state_file_validation_test
        ${_rulemonkey_test_dir}/cpp/state_file_model.xml
        ${CMAKE_CURRENT_BINARY_DIR}/state_file_validation
)
# On main a cut file can hang the load; fail in minutes, not at the
# default ctest timeout.
set_tests_properties(state_file_validation_test PROPERTIES TIMEOUT 300)

# Public-API coverage: surface-area regressions on getters and behavioral
# methods that aren't otherwise exercised by the parity tests.  Pins down
# step_to / has_session / get_observable_values / parameter_names /
# observable_names / xml_path / method / unsupported_features and the
# behavioral effect of set_block_same_complex_binding / set_molecule_limit.
add_executable(api_coverage_test cpp/api_coverage_test.cpp)
target_link_libraries(api_coverage_test PRIVATE rulemonkey)

add_test(
    NAME api_coverage_test
    COMMAND api_coverage_test
        ${_rulemonkey_test_dir}/reference/nfsim/xml/A_plus_A.xml
)

# Direct unit tests for RuleMonkey's expression layer (issue #6): the
# expr::collect_variables dependency scanner and the ExprTk semantics RM
# depends on (unary-minus precedence, ^ associativity, bit-exact == / !=,
# lazy if).  A regression surfaces here as a one-line miscompare instead
# of a trajectory drift on some incidental BNGL parity model.  Needs
# PRIVATE access to cpp/rulemonkey/expr_eval.hpp (not part of the public
# API) and to the vendored bngsim/expression.hpp evaluator header.
add_executable(expr_eval_test cpp/expr_eval_test.cpp)
target_link_libraries(expr_eval_test PRIVATE rulemonkey)
target_include_directories(expr_eval_test PRIVATE
    ${_rulemonkey_private_include_dir}
    ${PROJECT_SOURCE_DIR}/third_party/bngsim_expr/include)

add_test(NAME expr_eval_test COMMAND expr_eval_test)

# A table function whose expression does not compile, two tfun() calls in one
# expression included, is refused (issue #263).  It used to run as the bare
# table value, without the rest of the expression.
add_executable(tfun_expression_test cpp/tfun_expression_test.cpp)
target_link_libraries(tfun_expression_test PRIVATE rulemonkey)

add_test(
    NAME tfun_expression_test
    COMMAND tfun_expression_test
        ${_rulemonkey_test_dir}/cpp/tfun_expression_model.xml
        ${CMAKE_CURRENT_BINARY_DIR}/tfun_expression_scratch.xml
)

# Direct unit tests for TableFunction (TFUN) interpolation.  Pin down
# review #7 (step is right-continuous, matches BNG Network3) along with
# linear interp + boundary clamp + ctor validation.  Same private-header
# access pattern as expr_eval_test.
add_executable(table_function_test cpp/table_function_test.cpp)
target_link_libraries(table_function_test PRIVATE rulemonkey)
target_include_directories(table_function_test PRIVATE ${_rulemonkey_private_include_dir})

add_test(NAME table_function_test COMMAND table_function_test)

# Direct unit tests for the canonical complex labeler (issue #9 §2;
# dev/canonical_labeling_plan_2026_05_16.md steps 1-2).  Hand-built
# ComplexGraph shapes pinned to exact canonical strings, plus a
# property-based test that applies random graph isomorphisms (molecule
# + interchangeable-component permutations) and asserts the canonical
# label is invariant — the test that catches refinement / render /
# bond-labeling bugs.  Also that a complex of equal arms, or a ring, takes one
# search leaf and not one per symmetry (issue #219).  Needs PRIVATE access to cpp/rulemonkey/canonical.hpp
# (the labeler is engine-internal, not part of the public API).
add_executable(canonical_test cpp/canonical_test.cpp)
target_link_libraries(canonical_test PRIVATE rulemonkey)
target_include_directories(canonical_test PRIVATE ${_rulemonkey_private_include_dir})

add_test(NAME canonical_test COMMAND canonical_test)

# eBNGL energy-rule expansion: pins the Sekar port (energy_expand.{hpp,cpp})
# to the reference NFsim's pre-computed rate constants for the v40 test-suite
# model, plus the cooperative-scaffold always/conditional classification.
add_executable(energy_expand_test cpp/energy_expand_test.cpp)
target_link_libraries(energy_expand_test PRIVATE rulemonkey)
target_include_directories(energy_expand_test PRIVATE ${_rulemonkey_private_include_dir})

add_test(NAME energy_expand_test COMMAND energy_expand_test)

# Exact Arrhenius free-energy changes (issue #109): the energy-pattern matcher
# on hand-built graphs, scored against the dG BioNetGen's species weights
# give each reaction, and the automorphism counts, cuts and bounds the exact
# path is built from.
add_executable(energy_match_test cpp/energy_match_test.cpp)
target_link_libraries(energy_match_test PRIVATE rulemonkey)
target_include_directories(energy_match_test PRIVATE ${_rulemonkey_private_include_dir})

add_test(NAME energy_match_test COMMAND energy_match_test)

# Runtime pattern-parser unit test (issue #9 §1 step 2).  Pure unit
# test: parse_species_pattern is string + Model -> Pattern with no
# engine state, so a hand-built Model drives the accepted grammar,
# model resolution (types / components / states / symmetric components
# / bonds) and the exact-species error surface.  Needs PRIVATE access
# to cpp/rulemonkey/pattern_parser.hpp (the parser is engine-internal,
# not part of the public API).
add_executable(pattern_parser_test cpp/pattern_parser_test.cpp)
target_link_libraries(pattern_parser_test PRIVATE rulemonkey)
target_include_directories(pattern_parser_test PRIVATE ${_rulemonkey_private_include_dir})

add_test(NAME pattern_parser_test COMMAND pattern_parser_test)

# Pattern-keyed species-method integration test (issue #9 §1 step 3):
# drives get_species_count / add_species / remove_species /
# set_species_count through the public API — counts agree with
# enumerate_species(), single- and multi-molecule add/remove round-trip,
# the SSA loop still runs after a structural mutation, and the error
# surface (no session, malformed pattern, bad counts) throws.
add_executable(species_methods_test cpp/species_methods_test.cpp)
target_link_libraries(species_methods_test PRIVATE rulemonkey)

add_test(
    NAME species_methods_test
    COMMAND species_methods_test
        ${_rulemonkey_test_dir}/reference/nfsim/xml/A_plus_A.xml
        ${_rulemonkey_test_dir}/cpp/species_order_model.xml
)

# Species enumeration + `.species` output (issue #9 §2): exercises the
# batch pipeline end to end — pool walk, extract_complex, canonical
# labeling, isomorphism dedup, sorted SpeciesRow rows, and the
# BNG-format `.species` file writer — through the public simulator API.
# Also drives the cached-incremental label layer (plan §6 step 5): in
# Debug/ASan builds enumerate_species cross-checks every cached label
# against a from-scratch recompute, so the merge/split/ring models swept
# repeatedly here abort on a missed cache-invalidation hook.
add_executable(species_enumeration_test cpp/species_enumeration_test.cpp)
target_link_libraries(species_enumeration_test PRIVATE rulemonkey)

add_test(
    NAME species_enumeration_test
    COMMAND species_enumeration_test
        ${_rulemonkey_test_dir}/reference/nfsim/xml/A_plus_A.xml
        ${_rulemonkey_test_dir}/models/feature_coverage/xml/ss_symmetric_homopoly.xml
        ${_rulemonkey_test_dir}/models/feature_coverage/xml/ft_ring_closure.xml
)

# Error-path regression: pins down that the documented public-API
# error surfaces (missing file, malformed XML, unknown set_param,
# mutators called while a session is active) throw std::runtime_error
# rather than silently failing or crashing.  Uses a tmp file path
# under the build dir for the malformed-XML case.
add_executable(error_paths_test cpp/error_paths_test.cpp)
target_link_libraries(error_paths_test PRIVATE rulemonkey)

add_test(
    NAME error_paths_test
    COMMAND error_paths_test
        ${_rulemonkey_test_dir}/reference/nfsim/xml/A_plus_A.xml
        ${CMAKE_CURRENT_BINARY_DIR}/error_paths_malformed.xml
)

# A rule operation that names nothing its rule holds (a site, molecule or
# state of no pattern of the rule, a product molecule the rule does not add,
# or no operation at all) is refused at load as malformed XML, as is the
# state "?" BNG2 writes for a product `~?` (RuleWorld/bionetgen#368).  The
# loader used to drop it, in whole or in part, and run the rule doing other
# than the XML said, or index component -1, or end the run with "vector".
# Pins that BNG2's own XML loads and runs, that each kind of edit is refused
# with a message naming the rule, the operation and the id, and that PLUS,
# MINUS and ChangeCompartment still load.
add_executable(malformed_operations_test cpp/malformed_operations_test.cpp)
target_link_libraries(malformed_operations_test PRIVATE rulemonkey)

add_test(
    NAME malformed_operations_test
    COMMAND malformed_operations_test ${_rulemonkey_test_dir}/cpp/malformed_operations_model.xml
            ${_rulemonkey_test_dir}/cpp/malformed_operations_label_model.xml
)

# A <Bond> of a pattern or seed species whose site names no component of
# its own pattern or species, or that bonds a component to itself, is
# refused at load as malformed XML (issue #169).  The loader used to drop
# such a pattern bond with a warning, so the pattern matched without it,
# drop such a seed bond silently, and take a molecule's id as component -1.
# Pins that BNG2's own XML loads and runs, and that an edit of the bond in
# each place BNG2 writes one is refused with a message naming the element
# and the bond.
add_executable(malformed_bonds_test cpp/malformed_bonds_test.cpp)
target_link_libraries(malformed_bonds_test PRIVATE rulemonkey)

add_test(
    NAME malformed_bonds_test
    COMMAND malformed_bonds_test ${_rulemonkey_test_dir}/cpp/malformed_bonds_model.xml
)

# A molecule of a type the model does not declare is refused at load, with a
# message naming the seed species or pattern that holds it.  For a seed
# species (issue #205), the loader used to keep the failed type lookup, -1,
# and seeding read molecule type -1: a segmentation fault, std::bad_alloc or
# vector error that varied from seed to seed.  A pattern was already
# refused, but without saying where.  Reuses malformed_bonds_model.xml, with
# one molecule renamed per case.
add_executable(undeclared_molecule_type_test cpp/undeclared_molecule_type_test.cpp)
target_link_libraries(undeclared_molecule_type_test PRIVATE rulemonkey)

add_test(
    NAME undeclared_molecule_type_test
    COMMAND undeclared_molecule_type_test ${_rulemonkey_test_dir}/cpp/malformed_bonds_model.xml
)

# A seed species whose molecule names a component its type does not declare,
# or gives a component a state the type does not declare for it, is refused
# at load (issue #209).  Seeding used to drop the component or state without
# a word, so the molecule started in the component's first state.  Reuses
# malformed_bonds_model.xml, with one seed component edited per case.
add_executable(undeclared_seed_component_test cpp/undeclared_seed_component_test.cpp)
target_link_libraries(undeclared_seed_component_test PRIVATE rulemonkey)

add_test(
    NAME undeclared_seed_component_test
    COMMAND undeclared_seed_component_test ${_rulemonkey_test_dir}/cpp/malformed_bonds_model.xml
)

# A component with more than one bond, A(b!1!2), which BNG2 writes as two
# <Bond> on one site, is refused (issue #171): at load in a seed species or
# pattern, and at the firing where a rule whose reactant does not write the
# component free, A(b!?), would bond a bound one.  The loader used to let
# the second bond overwrite the first.
add_executable(multi_bond_test cpp/multi_bond_test.cpp)
target_link_libraries(multi_bond_test PRIVATE rulemonkey)

add_test(
    NAME multi_bond_test
    COMMAND multi_bond_test ${_rulemonkey_test_dir}/cpp/multi_bond_model.xml
        ${_rulemonkey_test_dir}/cpp/second_bond_model.xml
)

# A rate law that evaluates negative, NaN or infinite is refused (issue
# #147), as BioNetGen's stochastic simulators refuse a negative rate; it used
# to be clamped to 0 with one warning.  Pins the refusal from run(),
# run_ensemble() and a session (which then ends), for a function rate, a rate
# constant, a local rate law and a FunctionProduct factor, and that rounding
# in a local-rate running sum (isingspin_localfcn) is not refused.
add_executable(negative_rate_test cpp/negative_rate_test.cpp)
target_link_libraries(negative_rate_test PRIVATE rulemonkey)

add_test(
    NAME negative_rate_test
    COMMAND negative_rate_test
        ${_rulemonkey_test_dir}/cpp/negative_rate_model.xml
        ${_rulemonkey_test_dir}/reference/nfsim/xml/isingspin_localfcn.xml
        ${_rulemonkey_test_dir}/models/feature_coverage/xml/nf_function_product.xml
        ${CMAKE_CURRENT_BINARY_DIR}/negative_rate_scratch.xml
        ${CMAKE_CURRENT_BINARY_DIR}/negative_rate_stderr.txt
)

# Rate laws that read the clock (issue #86): between events the pool is
# fixed but such a rate still moves, so holding it at the last event's value
# lost a rate that starts at 0 (`k*time()` never fired) and any rate that is
# small when held.  Each fixture is one zero-order rule, so the count is
# Poisson with a closed-form mean at every sample: a ramp from 0, a small
# start, a mid-run zero, a step, a TFUN over time (hand-edited XML), a
# local rate, and the TFUN again indexed through functions declared after
# it and read by the rate law through another function (issue #111).  Also
# pins that a function of time, or of such a table, reads the sample's time,
# that a table whose counter reads the table back is refused, and that
# in-process and save/load continuations of such a model agree.
add_executable(time_dependent_rate_test cpp/time_dependent_rate_test.cpp)
target_link_libraries(time_dependent_rate_test PRIVATE rulemonkey)

add_test(
    NAME time_dependent_rate_test
    COMMAND time_dependent_rate_test
        ${_rulemonkey_test_dir}/cpp/time_dependent_rate_model.xml
        ${_rulemonkey_test_dir}/cpp/tfun_time_rate_model.xml
        ${_rulemonkey_test_dir}/cpp/local_time_rate_model.xml
        ${_rulemonkey_test_dir}/cpp/tfun_clock_rate_model.xml
)

# The steps in which a rate that reads time() is integrated (issue #222).  Each
# call took a thousand, so a session cut into many calls paid that many times
# over.  A rate that moves along a line has no such limit now, and
# set_max_clock_step sets it for the others.  Checks the cost of 1,000 calls
# against that of one step each, the means in one call and in many against
# closed forms, that a rate which would be negative only after its last reactant
# is gone is not refused, and that a pulse is found or missed as the step set
# has it.  The jump to a rate of 1e12 used to hang, hence the timeout.
add_executable(clock_step_test cpp/clock_step_test.cpp)
target_link_libraries(clock_step_test PRIVATE rulemonkey)

add_test(
    NAME clock_step_test
    COMMAND clock_step_test ${_rulemonkey_test_dir}/cpp/clock_step_affine_model.xml
            ${_rulemonkey_test_dir}/cpp/clock_step_pulse_model.xml
)
set_tests_properties(clock_step_test PROPERTIES TIMEOUT 300)

# The loader reads numbers the way BNG2 writes them under a decimal-comma
# locale, set by setlocale or as the C++ global locale (issue #122), and
# refuses a value that is only partly a number.  Exits 77, reported as
# skipped, where no decimal-comma locale is installed.
add_executable(locale_number_test cpp/locale_number_test.cpp)
target_link_libraries(locale_number_test PRIVATE rulemonkey)

add_test(
    NAME locale_number_test
    COMMAND locale_number_test
        ${_rulemonkey_test_dir}/cpp/locale_sym_model.xml
        ${_rulemonkey_test_dir}/cpp/tfun_time_rate_model.xml
        ${_rulemonkey_test_dir}/models/feature_coverage/xml/ft_tfun.xml
)
set_tests_properties(locale_number_test PROPERTIES SKIP_RETURN_CODE 77)

# Function settle order (issue #111): RM settled its function table in
# declaration order, and BNG2 (2.9.3 and 2.9.5 alike) writes a chain declared
# top down out of dependency order, so a function read another's stale value:
# a plain chain never fired, and a local chain started about 50 times too fast.
# Each fixture is BNG2's own XML with a closed-form trajectory; also pins
# that a cycle, including a function reading itself, is refused.
add_executable(function_settle_order_test cpp/function_settle_order_test.cpp)
target_link_libraries(function_settle_order_test PRIVATE rulemonkey)

add_test(
    NAME function_settle_order_test
    COMMAND function_settle_order_test
        ${_rulemonkey_test_dir}/cpp/settle_chain_model.xml
        ${_rulemonkey_test_dir}/cpp/settle_local_chain_model.xml
)

# A model symbol named `time` or `t` is that symbol, not the clock (issue
# #87).  BNG2 accepts an observable named `time`, and RM bound the bare word
# to the clock instead, silently; a parameter named `t` lost to RM's `t`
# alias the same way.  Pins each function column against its closed form at
# every sample and the mean count each rate law produces, with the call form
# `time()` still the clock beside the observable -- also written `time( )`,
# which the argument stripper took for a call of the observable.
add_executable(time_symbol_test cpp/time_symbol_test.cpp)
target_link_libraries(time_symbol_test PRIVATE rulemonkey)

add_test(
    NAME time_symbol_test
    COMMAND time_symbol_test ${_rulemonkey_test_dir}/cpp/time_symbol_model.xml
        ${_rulemonkey_test_dir}/cpp/time_symbol_spaced_model.xml
)

# A session advanced in calls short against its waiting times (issue #89):
# the draw that overshoots a call's end was rolled back and spent again by
# the next call, so such a session all but stopped firing.  One zero-order
# rule per fixture, at a constant rate and at 100*time(), so the count is
# Poisson with a known mean however the run is cut: checks the mean through
# simulate() and step_to() calls of several lengths, the fraction of calls
# that fire nothing, that Result::event_count counts the whole session, and
# that an in-process continuation and a save/load chain stay in agreement.
add_executable(split_run_test cpp/split_run_test.cpp)
target_link_libraries(split_run_test PRIVATE rulemonkey)

add_test(
    NAME split_run_test
    COMMAND split_run_test
        ${_rulemonkey_test_dir}/cpp/zero_order_birth_model.xml
        ${_rulemonkey_test_dir}/cpp/time_dependent_rate_model.xml
)

# The seed state sits at t_start (issue #98).  run() with t_start > 0 used to
# simulate [0, t_start] first, and a session always started its clock at 0,
# so a rate reading time() could not be run from the seed state on absolute
# model time.  One zero-order rule, flat and 100*time(), over [5, 7]: checks
# each mean against its closed form, that the first row is the seed state,
# that initialize(seed, t_start) matches the one-shot run draw for draw, and
# that parameter_scan's fresh points and carry-over chain start there too.
add_executable(clock_origin_test cpp/clock_origin_test.cpp)
target_link_libraries(clock_origin_test PRIVATE rulemonkey)

add_test(
    NAME clock_origin_test
    COMMAND clock_origin_test ${_rulemonkey_test_dir}/cpp/time_dependent_rate_model.xml
)

# A value the loader fixes at load that reads time() is refused (issue #204):
# a parameter's value or expr, a seed amount, an energy pattern's energy, and
# an Ele, MM or Arrhenius rate constant.  The loader resolved each with
# time() at 0 and the run kept that number, without a word.  Edits one value
# per case in models BNG2 wrote, and checks that a Function rate law reading
# time() still loads.
add_executable(load_time_clock_test cpp/load_time_clock_test.cpp)
target_link_libraries(load_time_clock_test PRIVATE rulemonkey)

add_test(
    NAME load_time_clock_test
    COMMAND load_time_clock_test ${_rulemonkey_test_dir}/cpp
)

# A late t_start (issue #110): every waiting time used to be added to the
# model's clock in doubles, which from t_start = 1e12 rounded it away or up
# to a whole spacing, and a sample at t_start + 2 from 1e13 recorded the seed
# state.  Events now go on the time elapsed since the call started.  Covers
# that a run, a session and a parameter_scan from a late start are the run
# from 0 seed for seed, on the plain path and on the clocked one with a flat
# rate; that a ramp, a step and a pulse reading time() - T0 from 1e13 match
# their closed forms; that each call of a session starts its elapsed clock
# again, and a TFUN time counter still reads the model's clock; that a
# session's clock reaches t_end once nothing can fire, in a carry-over scan
# too; that a late session saved and loaded continues as in process; and
# that a non-finite t_end, or a simulate(TimeSpec) t_end before the
# session's time, is refused.
# The timeout is for a clock regression, under which the late ramp spins.
add_executable(late_start_test cpp/late_start_test.cpp)
target_link_libraries(late_start_test PRIVATE rulemonkey)

add_test(
    NAME late_start_test
    COMMAND late_start_test
        ${_rulemonkey_test_dir}/cpp/late_start_model.xml
        ${_rulemonkey_test_dir}/cpp/late_start_clock_model.xml
        ${_rulemonkey_test_dir}/cpp/tfun_time_rate_model.xml
)
set_tests_properties(late_start_test PROPERTIES TIMEOUT 300)

# The running total after a fast channel empties (issue #150): every draw is
# taken against total_propensity, which each propensity write updates by its
# change and the main loop used to re-sum only every 4,096 events or at 0 or
# less.  A + B -> C at kf (1000 of each) beside 0 -> D at 1e-6, run to 2e7:
# the fast channel's rounding at 1e10 became the whole total once it emptied,
# so D fired 1.9x fast at kf = 1e4 and never at kf = 123456.7.  Checks D's
# mean against the closed form ks*t at both samples, for those two kf and
# for the two that were already right.
add_executable(propensity_drift_test cpp/propensity_drift_test.cpp)
target_link_libraries(propensity_drift_test PRIVATE rulemonkey)

add_test(
    NAME propensity_drift_test
    COMMAND propensity_drift_test ${_rulemonkey_test_dir}/cpp/propensity_drift_model.xml
)

# The same rounding inside one rule (issue #226): a local-rate rule's sum of
# per-molecule terms lost the small ones beside a large one, and never got
# them back.  Four pools, one for each way the sum is kept, against their
# closed forms.
add_executable(local_rate_drift_test cpp/local_rate_drift_test.cpp)
target_link_libraries(local_rate_drift_test PRIVATE rulemonkey)

add_test(
    NAME local_rate_drift_test
    COMMAND local_rate_drift_test ${_rulemonkey_test_dir}/cpp/local_rate_drift_model.xml
)

# A run of 1e-15 time units or less records its course, not the seed state at
# every sample (issue #225): the counts at k = 2^60 are those at k = 1.
add_executable(short_span_test cpp/short_span_test.cpp)
target_link_libraries(short_span_test PRIVATE rulemonkey)

add_test(
    NAME short_span_test
    COMMAND short_span_test ${_rulemonkey_test_dir}/cpp/short_span_model.xml
)

# A rule's sampling tree that grows in an event that also deletes a molecule
# keeps every count (issue #244).  The recount audit is what checks it, so
# this tests nothing in a release build beyond that the model runs.
add_executable(sampler_growth_test cpp/sampler_growth_test.cpp)
target_link_libraries(sampler_growth_test PRIVATE rulemonkey)

add_test(
    NAME sampler_growth_test
    COMMAND sampler_growth_test ${_rulemonkey_test_dir}/cpp/sampler_growth_model.xml
)
set_tests_properties(
    sampler_growth_test PROPERTIES ENVIRONMENT "RM_RECOUNT_AUDIT_EVERY=1"
)

# NaN inputs are refused (issues #146, #147).  A table function at a NaN
# index ran at the table's last value (step) or read one past the end
# (linear); a NaN parameter was reported as a dependency cycle; BNG2's
# value="NaN" loaded as 0; a NaN seed amount was cast to int.  Pins that a
# NaN table index is refused as a NaN rate; that a NaN parameter is refused
# at load and from set_param, which leaves the overrides as they were; that
# Inf literals load as infinity; and that a NaN, negative or oversized seed
# amount is refused.  The unit-level NaN and infinite-index checks are in
# table_function_test.
add_executable(nan_refusal_test cpp/nan_refusal_test.cpp)
target_link_libraries(nan_refusal_test PRIVATE rulemonkey)
# seed_copies is checked directly at 2^31, which a run cannot reach safely.
target_include_directories(nan_refusal_test PRIVATE ${_rulemonkey_private_include_dir})

add_test(
    NAME nan_refusal_test
    COMMAND nan_refusal_test
        ${_rulemonkey_test_dir}/cpp/tfun_nan_index_model.xml
        ${CMAKE_CURRENT_BINARY_DIR}/nan_refusal_scratch.xml
        ${CMAKE_CURRENT_BINARY_DIR}/nan_refusal_stderr.txt
)

# A <Parameter value=> that cannot be resolved is refused at load: a
# distrib_* draw, an undefined symbol, a syntax error, and a dependency
# cycle among the values.  Each used to be warned about (a cycle only when
# it did not settle) and loaded as 0.  Pins the messages, and that forward
# references and BNG2's Inf literal still load.
add_executable(param_resolution_test cpp/param_resolution_test.cpp)
target_link_libraries(param_resolution_test PRIVATE rulemonkey)

add_test(
    NAME param_resolution_test
    COMMAND param_resolution_test
        ${_rulemonkey_test_dir}/cpp/unresolved_param_model.xml
        ${CMAKE_CURRENT_BINARY_DIR}/param_resolution_scratch.xml
        ${CMAKE_CURRENT_BINARY_DIR}/param_resolution_stderr.txt
)

# A local-rate rule over molecules another rule deletes.  The per-molecule
# pass that takes a deleted molecule's counts out of a rule's totals walks,
# for a local-rate rule, the event's molecules widened to whole complexes,
# and that set dropped the deleted ones: their local propensity stayed in the
# rule's total, and A(s~1) read 58 for the closed form's 32.  Binomial means
# against their closed forms, within four standard errors.
add_executable(deleted_local_rate_test cpp/deleted_local_rate_test.cpp)
target_link_libraries(deleted_local_rate_test PRIVATE rulemonkey)

add_test(
    NAME deleted_local_rate_test
    COMMAND deleted_local_rate_test ${_rulemonkey_test_dir}/cpp/deleted_local_rate_model.xml
)

# Local rates after a paused session's add_molecules, add_species and
# remove_species (issues #238, #239).  The calls priced a molecule in a reused
# slot from the deleted molecule's observable entry, add_molecules skipped a
# local rate that reads a global observable, and an event that brought that
# observable back to its value before the call left the rates stale.  Means
# against closed forms, and checks that hold at every seed.
add_executable(session_local_rate_test cpp/session_local_rate_test.cpp)
target_link_libraries(session_local_rate_test PRIVATE rulemonkey)

add_test(
    NAME session_local_rate_test
    COMMAND session_local_rate_test
        ${_rulemonkey_test_dir}/cpp/deleted_local_rate_model.xml
        ${_rulemonkey_test_dir}/cpp/session_global_rate_model.xml
)

# An edit of a paused session that makes a rate negative left the molecules
# changed, some rules at their old rates and the session open (issue #256):
# a caller who caught the error and mended the rate ran on at the wrong
# rates.  Each of the four edit calls now ends the session there, as a run
# does, and one refused for its arguments still changes nothing.
add_executable(refused_edit_test cpp/refused_edit_test.cpp)
target_link_libraries(refused_edit_test PRIVATE rulemonkey)

add_test(
    NAME refused_edit_test
    COMMAND refused_edit_test
        ${_rulemonkey_test_dir}/cpp/refused_edit_model.xml
        ${CMAKE_CURRENT_BINARY_DIR}/refused_edit_scratch.state
)

# A Fixed-species clamp that deletes its surplus erased the deleted molecules
# from the event's set of touched molecules, so their observable
# contributions and rule counts were never taken out: A(s~0), held at 100,
# read off the clamp at every sample after t = 0.  Checks the clamp exactly
# at every sample and A() and P() against their closed forms within four
# standard errors.
add_executable(deleted_fixed_species_test cpp/deleted_fixed_species_test.cpp)
target_link_libraries(deleted_fixed_species_test PRIVATE rulemonkey)

add_test(
    NAME deleted_fixed_species_test
    COMMAND deleted_fixed_species_test ${_rulemonkey_test_dir}/cpp/deleted_fixed_species_model.xml
)

# The Fixed-species clamp decided which molecules were copies of a `$`
# species by comparing states in the order the seed writes them, and by
# the molecule being alone in its complex (issue #191).  It missed copies
# holding equivalent components' states in another order, so $C(s~0,s~1)
# rose past its count, and counted a molecule with a bond between two of
# its own components, so $A(a,b) fell below it.  And a molecule type BNG2.pl
# infers can list equivalent components' states apart, which RuleMonkey
# read two ways.  Checks each clamp exactly at every sample, and the species
# they feed against closed forms and a linear ODE within four standard
# errors.
add_executable(fixed_species_identity_test cpp/fixed_species_identity_test.cpp)
target_link_libraries(fixed_species_identity_test PRIVATE rulemonkey)

add_test(
    NAME fixed_species_identity_test
    COMMAND fixed_species_identity_test
            ${_rulemonkey_test_dir}/cpp/fixed_species_identity_model.xml
            ${_rulemonkey_test_dir}/cpp/fixed_species_inferred_types_model.xml
)

# The clamp counted a Fixed species by scanning its molecule type after every
# event, so $L(r) at 100,000 made a run some 50 times slower (issue #217).
# Requires the same run to cost the same at 1,000 and 100,000 copies, and the
# count to hold after every change a session can make to the pool.  Builds with
# the self-check of the clamp's list scan the pool again, so they skip the
# timing.
add_executable(fixed_species_cost_test cpp/fixed_species_cost_test.cpp)
target_link_libraries(fixed_species_cost_test PRIVATE rulemonkey)

set(_fixed_species_cost_args ${_rulemonkey_test_dir}/cpp/fixed_species_cost_model.xml
                             ${CMAKE_CURRENT_BINARY_DIR}/fixed_species_cost_scratch.state)
if(RULEMONKEY_ENABLE_ASAN OR RULEMONKEY_ENABLE_TSAN OR CMAKE_BUILD_TYPE STREQUAL "Debug")
    list(APPEND _fixed_species_cost_args --no-timing)
endif()
add_test(NAME fixed_species_cost_test COMMAND fixed_species_cost_test ${_fixed_species_cost_args})

# An event that deletes a molecule of one type and gives its slot to one of
# another left the rules over the deleted type counting it, since the event's
# update picked its rules by the type of the molecule now in the slot.  The
# Fixed-species clamp does this, after a rule that deletes or on its own, and
# so does a rule whose XML lists its Delete before its Add.  Checks each
# against closed forms within four standard errors.
add_executable(slot_reuse_test cpp/slot_reuse_test.cpp)
target_link_libraries(slot_reuse_test PRIVATE rulemonkey)

add_test(
    NAME slot_reuse_test
    COMMAND slot_reuse_test ${_rulemonkey_test_dir}/cpp/slot_reuse_model.xml
            ${_rulemonkey_test_dir}/cpp/fixed_species_identity_model.xml
            ${_rulemonkey_test_dir}/cpp/slot_reuse_delete_first_model.xml
)

# A pattern component's name resolves to a component of its molecule type
# at load, stripping trailing digits only when the type has no component of
# the exact name; the rule and observable matcher then stripped them again
# unconditionally, so a pattern's `s1` also matched the type's `s` (issue
# #193).  Checks issue #193's model and a binding subsystem on L(r,r,r1):
# exact invariants at every sample, and means against binomial closed
# forms and a birth-death chain's master equation within four standard
# errors.
add_executable(component_name_digits_test cpp/component_name_digits_test.cpp)
target_link_libraries(component_name_digits_test PRIVATE rulemonkey)

add_test(
    NAME component_name_digits_test
    COMMAND component_name_digits_test ${_rulemonkey_test_dir}/cpp/component_name_digits_model.xml
)

# The single-molecule matcher works on 64-bit masks of a type's components,
# compiled at load, and falls back to the older matcher above 64 (issue
# #130).  Writes a model with types of 1, 2, 63, 64 and 65 components, named
# apart and all alike, and checks counts whose value is known on both sides
# of that line; then flips every site, so the sampler has to reach each one.
add_executable(compiled_match_test cpp/compiled_match_test.cpp)
target_link_libraries(compiled_match_test PRIVATE rulemonkey)

add_test(
    NAME compiled_match_test
    COMMAND compiled_match_test ${CMAKE_CURRENT_BINARY_DIR}/compiled_match_model.xml
)

# A rule that makes a molecule whose type declares a component more than
# once put every state and bond the product lists for those components on
# the first of them (issue #223): `0 -> A(x~1,x~1)` made A(x~0,x~1), and a
# product bonding both sites of P(x,x) ended the run.  Runs one rule per
# shape and checks every complex against BNG2's network species; edited
# copies take numbered component names and refuse a component listed more
# times than its type declares it.
add_executable(add_repeated_components_test cpp/add_repeated_components_test.cpp)
target_link_libraries(add_repeated_components_test PRIVATE rulemonkey)

add_test(
    NAME add_repeated_components_test
    COMMAND add_repeated_components_test
            ${_rulemonkey_test_dir}/cpp/add_repeated_components_model.xml
)

# N-ary reactant rules (issues #24, #26): a rule such as `A + A + A -> P` used
# to collapse its 2nd and 3rd patterns into the engine's single slot-B tail,
# score zero embeddings, and never fire — with mass still conserved and
# nothing reported, so the trajectory looked valid.  Covers that the
# reproducer now fires and balances mass, that the realized rate matches the
# closed-form k·sf·N(N-1)(N-2) on a constant-population fixture (the check a
# wrong symmetry factor fails), that a `.`-joined reactant complex is
# accepted and its overlapping matches neither double-consume a molecule nor
# skew the rate (#26), and that shapes outside the implemented path are still
# refused rather than going quietly inert again.
add_executable(trimolecular_test cpp/trimolecular_test.cpp)
target_link_libraries(trimolecular_test PRIVATE rulemonkey)

add_test(
    NAME trimolecular_test
    COMMAND trimolecular_test
        ${_rulemonkey_test_dir}/cpp/trimolecular_model.xml
        ${_rulemonkey_test_dir}/cpp/trimolecular_rate_model.xml
        ${_rulemonkey_test_dir}/cpp/trimolecular_multimol_model.xml
        ${_rulemonkey_test_dir}/cpp/trimolecular_overlap_model.xml
        ${_rulemonkey_test_dir}/cpp/trimolecular_deadend_model.xml
        ${_rulemonkey_test_dir}/cpp/trimolecular_overlap_delete_model.xml
        ${_rulemonkey_test_dir}/cpp/trimolecular_disjoint_model.xml
        ${_rulemonkey_test_dir}/cpp/trimolecular_toomany_model.xml
        ${_rulemonkey_test_dir}/cpp/trimolecular_ratelaw_model.xml
)

# Bimolecular multi-molecule reactant rate parity: the sampler weights the
# seed molecule by the number of seed embeddings that extend to a whole match
# (count_multi_mol_fast's c) but used to choose among all S >= c of them,
# turning the dead ends into null events and firing the rule at c/S of its
# rate.  The fixture makes c/S = 1/2 — an A(d,d) bonded to a D and an E, with
# the pattern A(d!1).D(d!1) — and holds every population constant so the
# closed-form propensity applies for the whole run.  The second fixture
# covers the other multi-molecule hazard in the same sampler: a molecule
# reached through the pattern's bonds also matching the other slot, which
# under DeleteMolecules deleted it twice and broke mass balance.
add_executable(multimol_rate_test cpp/multimol_rate_test.cpp)
target_link_libraries(multimol_rate_test PRIVATE rulemonkey)

add_test(
    NAME multimol_rate_test
    COMMAND multimol_rate_test
        ${_rulemonkey_test_dir}/cpp/multimol_deadend_model.xml
        ${_rulemonkey_test_dir}/cpp/multimol_overlap_model.xml
)

# A context reactant pattern joined by `.` (issue #216): `E(s~1).E(s~0) +
# S(x~p) -> E(s~1).E(s~0) + S(x~u)` was priced per matching complex but drawn
# by walking pattern bonds out of the seed, which never reaches the second E,
# so every draw was a null event and the rule never fired.  Runs the
# bng_oracle models context_dot_joined and context_dot_joined_b, whose rates
# that suite scores against BNG2, and requires that none of their rules makes
# a null event -- which a count left stale by an event elsewhere in the
# complex also makes; then the issue's own model, and a pair in one complex
# under -no-bscb, against their closed forms.  The bng_oracle model
# context_site_choice (issue #236) is held to the same: context patterns
# bonded together through a molecule with a choice of sites, whose rules
# never fired when the match was not through the first.
add_executable(dot_context_test cpp/dot_context_test.cpp)
target_link_libraries(dot_context_test PRIVATE rulemonkey)

add_test(
    NAME dot_context_test
    COMMAND dot_context_test
        ${_rulemonkey_test_dir}/bng_oracle/xml/context_dot_joined.xml
        ${_rulemonkey_test_dir}/bng_oracle/xml/context_dot_joined_b.xml
        ${_rulemonkey_test_dir}/cpp/dot_context_issue_model.xml
        ${_rulemonkey_test_dir}/cpp/dot_context_samecx_model.xml
        ${_rulemonkey_test_dir}/bng_oracle/xml/context_site_choice.xml
        ${CMAKE_CURRENT_BINARY_DIR}/dot_context_stderr.txt
)

# Reaction-center counting (issue #88): a rule fires once per distinct image
# of its reaction center, wherever its pattern lists the transformed
# molecule.  One independent pool per way the old per-seed count went wrong
# — context listed first (unimolecular, bimolecular, n-ary), a center on two
# molecules, a dead-end representative, a `.`-joined context molecule, a
# symmetric deleted molecule, a tag on context — each with an exact binomial
# expectation, plus the draw between two centers reached unequally often.
add_executable(reaction_center_test cpp/reaction_center_test.cpp)
target_link_libraries(reaction_center_test PRIVATE rulemonkey)

add_test(
    NAME reaction_center_test
    COMMAND reaction_center_test
        ${_rulemonkey_test_dir}/cpp/reaction_center_model.xml
)

# Whole-species delete on a complex the API adds: `A() -> 0` counts once
# per matching complex (BNG2 makes the species the reaction center), and a
# type that is a monomer at load starts on the cheaper per-molecule count,
# so add_species has to move the rule onto the per-complex one when it puts
# that type into a complex.  The full set of deletion shapes is pinned
# against BNG2 in tests/bng_oracle/models/species_delete.bngl.
add_executable(species_delete_api_test cpp/species_delete_api_test.cpp)
target_link_libraries(species_delete_api_test PRIVATE rulemonkey)

add_test(
    NAME species_delete_api_test
    COMMAND species_delete_api_test
        ${_rulemonkey_test_dir}/cpp/species_delete_api_model.xml
)

# A rule whose products can never be what it writes (issue #105, and its
# mirror image): reported as a Warn rather than refused, never fired, and the
# mirror case left to the `+` setting, block_same_complex_binding.  The counts
# are pinned against BNG2 by the same model in the BNG2-oracle suite.
add_executable(products_never_form_test cpp/products_never_form_test.cpp)
target_link_libraries(products_never_form_test PRIVATE rulemonkey)

add_test(
    NAME products_never_form_test
    COMMAND products_never_form_test
        ${_rulemonkey_test_dir}/bng_oracle/xml/products_never_form.xml
)

# MatchOnce on a reactant the rule transforms (issue #153): refused at load
# wherever one complex can hold two placements of its reaction center (or of
# a molecule its rate law tags), read where NFsim reads it, and guarded at
# run time against a species or state that would let a complex hold two.
# The shapes RM runs are pinned against BNG2 by the match_once model in the
# BNG2-oracle suite.
add_executable(match_once_test cpp/match_once_test.cpp)
target_link_libraries(match_once_test PRIVATE rulemonkey)

add_test(
    NAME match_once_test
    COMMAND match_once_test
        ${_rulemonkey_test_dir}/cpp/match_once_model.xml
        ${_rulemonkey_test_dir}/cpp/match_once_guard_model.xml
        ${_rulemonkey_test_dir}/cpp/match_once_guard_bonded_model.xml
)

# A local rate law that reads two tags (issue #183): the shapes RM cannot
# take apart into one factor per reactant pattern are refused at load, and
# the oracle model, whose every rate law RM takes apart, loads clean; a
# factor that goes negative, or a law whose signs do not cancel, stops the
# run (a scratch copy of the oracle XML is edited for the second).  The
# rates of the shapes RM runs are pinned against BNG2 by the local_two_tags
# model in the BNG2-oracle suite, and those no BNG2 tool simulates, a
# FunctionProduct with a factor that reads no tag, against closed forms by
# the no-read fixture, a scratch copy of which also checks that a function
# that calls itself is refused.  The timeout catches a load that reads such
# a function again and again.
add_executable(local_two_tags_test cpp/local_two_tags_test.cpp)
target_link_libraries(local_two_tags_test PRIVATE rulemonkey)

add_test(
    NAME local_two_tags_test
    COMMAND local_two_tags_test
        ${_rulemonkey_test_dir}/cpp/local_two_tags_model.xml
        ${_rulemonkey_test_dir}/bng_oracle/xml/local_two_tags.xml
        ${_rulemonkey_test_dir}/cpp/local_two_tags_noread_model.xml
        ${CMAKE_CURRENT_BINARY_DIR}/local_two_tags_scratch.xml
)
set_tests_properties(local_two_tags_test PROPERTIES TIMEOUT 300)

# block_same_complex_binding = false (CLI -no-bscb) is deprecated and goes in
# 4.0 (issue #139).  Until then this pins the mode on one dimer whose free
# sites can join only inside the complex: BNG2's network never closes that
# ring, and the loose mode closes it at kf and opens it at kr, as NFsim does
# with neither -cb nor -bscb.  Also pins the deprecation warning, printed
# once per process, so the test captures its own stderr.
add_executable(no_bscb_deprecation_test cpp/no_bscb_deprecation_test.cpp)
target_link_libraries(no_bscb_deprecation_test PRIVATE rulemonkey)

add_test(
    NAME no_bscb_deprecation_test
    COMMAND no_bscb_deprecation_test
        ${_rulemonkey_test_dir}/cpp/no_bscb_ring_dimer_model.xml
        ${CMAKE_CURRENT_BINARY_DIR}/no_bscb_deprecation_stderr.txt
)

# Which Arrhenius rules run and which are refused (issue #109): an energy
# pattern joined only by `.`, and shapes neither the load-time expansion nor
# the exact path runs, each refused with an Error that names the rule and
# why; and models on either path, which must load with no Arrhenius
# diagnostic.  The exact path's rates are pinned against BNG2 in the
# BNG2-oracle suite (arrhenius_context, arrhenius_context_bind).
add_executable(arrhenius_context_test cpp/arrhenius_context_test.cpp)
target_link_libraries(arrhenius_context_test PRIVATE rulemonkey)

add_test(
    NAME arrhenius_context_test
    COMMAND arrhenius_context_test
        ${_rulemonkey_test_dir}/cpp/arrhenius_context
        ${_rulemonkey_test_dir}/models/feature_coverage/xml/ft_energy_arrhenius.xml
        ${_rulemonkey_test_dir}/models/feature_coverage/xml/ft_energy_arrhenius_coop.xml
        ${_rulemonkey_test_dir}/bng_oracle/xml/arrhenius_formula.xml
        ${_rulemonkey_test_dir}/bng_oracle/xml/arrhenius_rt.xml
        ${_rulemonkey_test_dir}/bng_oracle/xml/product_split.xml
        ${_rulemonkey_test_dir}/bng_oracle/xml/arrhenius_context.xml
        ${_rulemonkey_test_dir}/bng_oracle/xml/arrhenius_context_bind.xml
)

# Arrhenius rates under a parameter override (issues #107, #109): once a
# parameter is overridden, each expanded rule's rate is re-resolved from its
# expression rather than the number computed at load, and an exact-path
# rule's phi, Ea0 and energies are re-resolved too.  The BNG2-oracle suite
# overrides nothing, so this runs its Arrhenius models with a no-op override,
# and one with its context energy switched off, against the BNG2 references.
add_executable(arrhenius_set_param_test cpp/arrhenius_set_param_test.cpp)
target_link_libraries(arrhenius_set_param_test PRIVATE rulemonkey)

add_test(
    NAME arrhenius_set_param_test
    COMMAND arrhenius_set_param_test ${_rulemonkey_test_dir}/bng_oracle
)

# Global-function exposure regression (issue #7): pins down that
# Result::function_names / function_data, RuleMonkeySimulator::function_names()
# and get_function_values() expose BNGL global-function values, that the
# per-sample columns stay algebraically consistent with the observables
# they derive from (including nested function-of-function settle order),
# and that a model with no functions presents an empty — not absent —
# function surface.
add_executable(function_values_test cpp/function_values_test.cpp)
target_link_libraries(function_values_test PRIVATE rulemonkey)

add_test(
    NAME function_values_test
    COMMAND function_values_test
        ${_rulemonkey_test_dir}/models/feature_coverage/xml/ft_nested_functions.xml
        ${_rulemonkey_test_dir}/reference/nfsim/xml/A_plus_A.xml
)

# evaluate_expression session API (issue #9 §1): pins down that an
# arbitrary BNGL expression evaluated against a live session resolves
# parameters, observables, global functions, and the time() / t clock
# to the same values the dedicated accessors report, that the `extra`
# map shadows model symbols without mutating session state, and that a
# compile failure or a no-session call throws.
add_executable(evaluate_expression_test cpp/evaluate_expression_test.cpp)
target_link_libraries(evaluate_expression_test PRIVATE rulemonkey)

add_test(
    NAME evaluate_expression_test
    COMMAND evaluate_expression_test
        ${_rulemonkey_test_dir}/models/feature_coverage/xml/ft_nested_functions.xml
)

# rm_driver `.gdat` function-column opt-in (issue #7): the global-function
# columns must appear ONLY with --print-functions, matching BNGL's
# `print_functions=>1`.  Two CTest fixtures on the same function-bearing
# model assert the header content directly via PASS/FAIL regexes — no C++
# harness needed.  Guarded on the rm_driver target so a tests-only build
# (RULEMONKEY_BUILD_CLI=OFF) still configures.
if(TARGET rm_driver)
    add_test(
        NAME rm_driver_functions_default_off
        COMMAND rm_driver
            ${_rulemonkey_test_dir}/models/feature_coverage/xml/ft_nested_functions.xml
            10 5 7
    )
    # Default run: observables present, function columns absent.
    set_tests_properties(rm_driver_functions_default_off PROPERTIES
        PASS_REGULAR_EXPRESSION "S_total"
        FAIL_REGULAR_EXPRESSION "frac_P")

    add_test(
        NAME rm_driver_functions_print_flag
        COMMAND rm_driver
            ${_rulemonkey_test_dir}/models/feature_coverage/xml/ft_nested_functions.xml
            10 5 7 --print-functions
    )
    # With --print-functions: all three global functions appear in the header.
    set_tests_properties(rm_driver_functions_print_flag PROPERTIES
        PASS_REGULAR_EXPRESSION "frac_P.*modulator.*phos_rate")

    # rm_driver --reps (issue #113): the ensemble mean keeps the ordinary
    # .gdat header, and --reps refuses the single-trajectory state flags.
    # The numbers themselves are pinned by ensemble_test.
    add_test(
        NAME rm_driver_reps_mean
        COMMAND rm_driver
            ${_rulemonkey_test_dir}/models/feature_coverage/xml/ft_nested_functions.xml
            10 5 7 --reps 3 --threads 2 --print-functions
    )
    set_tests_properties(rm_driver_reps_mean PROPERTIES
        PASS_REGULAR_EXPRESSION "# time\tS_U\tS_P\tS_total\tfrac_P\tmodulator\tphos_rate")

    add_test(
        NAME rm_driver_reps_refuses_species
        COMMAND rm_driver
            ${_rulemonkey_test_dir}/models/feature_coverage/xml/ft_nested_functions.xml
            10 5 7 --reps 3 --species unused.species
    )
    set_tests_properties(rm_driver_reps_refuses_species PROPERTIES
        PASS_REGULAR_EXPRESSION "--reps cannot be combined with")

    # An unwritable --sd-out is refused before any replicate runs.
    add_test(
        NAME rm_driver_reps_sd_out_unwritable
        COMMAND rm_driver
            ${_rulemonkey_test_dir}/models/feature_coverage/xml/ft_nested_functions.xml
            10 5 7 --reps 3 --sd-out ${CMAKE_CURRENT_BINARY_DIR}/no_such_dir/sd.tsv
    )
    set_tests_properties(rm_driver_reps_sd_out_unwritable PROPERTIES
        PASS_REGULAR_EXPRESSION "cannot open --sd-out path")

    # -no-bscb still runs, deprecated (issue #139): the library prints the
    # warning, so the flag must reach it, and the run must still write its
    # output.  A PASS regex overrides the exit code, so it needs both, in
    # either order (stderr and stdout are separate streams).  -bscb, the
    # default, stays accepted and prints no warning.
    add_test(
        NAME rm_driver_no_bscb_deprecated
        COMMAND rm_driver ${_rulemonkey_test_dir}/cpp/no_bscb_ring_dimer_model.xml 10 5 7 -no-bscb
    )
    set_tests_properties(rm_driver_no_bscb_deprecated PROPERTIES
        PASS_REGULAR_EXPRESSION
            "removed in RuleMonkey 4\\.0.*# time\tClosed|# time\tClosed.*removed in RuleMonkey 4\\.0")

    add_test(
        NAME rm_driver_bscb_silent
        COMMAND rm_driver ${_rulemonkey_test_dir}/cpp/no_bscb_ring_dimer_model.xml 10 5 7 -bscb
    )
    set_tests_properties(rm_driver_bscb_silent PROPERTIES
        PASS_REGULAR_EXPRESSION "# time\tClosed"
        FAIL_REGULAR_EXPRESSION "deprecated")

    # A parameter whose value cannot be resolved stops rm_driver with a
    # non-zero exit and the loader's message (it used to warn and run with
    # the parameter at 0).  A PASS regex ignores the exit code, so the exit
    # code has a test of its own.
    add_test(
        NAME rm_driver_refuses_unresolved_parameter
        COMMAND rm_driver ${_rulemonkey_test_dir}/cpp/unresolved_param_model.xml 10 5 1
    )
    set_tests_properties(rm_driver_refuses_unresolved_parameter PROPERTIES
        PASS_REGULAR_EXPRESSION
            "ERROR: parameter 'kt' \\(1e-6\\*distrib_uniform\\(0\\.5,1\\.5\\)\\) cannot be evaluated")

    add_test(
        NAME rm_driver_unresolved_parameter_exit
        COMMAND rm_driver ${_rulemonkey_test_dir}/cpp/unresolved_param_model.xml 10 5 1
    )
    set_tests_properties(rm_driver_unresolved_parameter_exit PROPERTIES WILL_FAIL TRUE)

    # A TotalRate rule whose reactant pattern can match one molecule more than
    # once is refused: NFsim expands it into one reaction class per symmetry
    # permutation and gives each the whole total rate (2x this rate law on
    # this model), RM takes the rate law as the whole propensity, and
    # BioNetGen — which never implemented TotalRate for network simulations —
    # cannot settle it.
    add_test(
        NAME rm_driver_refuses_symmetric_total_rate
        COMMAND rm_driver
            ${_rulemonkey_test_dir}/cpp/total_rate_symmetric_model.xml
            10 4 7
    )
    set_tests_properties(rm_driver_refuses_symmetric_total_rate PROPERTIES WILL_FAIL TRUE)

    # …and --ignore-unsupported runs it, on RM's reading.
    add_test(
        NAME rm_driver_symmetric_total_rate_ignore_unsupported
        COMMAND rm_driver
            ${_rulemonkey_test_dir}/cpp/total_rate_symmetric_model.xml
            10 4 7 --ignore-unsupported
    )
    set_tests_properties(rm_driver_symmetric_total_rate_ignore_unsupported PROPERTIES
        PASS_REGULAR_EXPRESSION "Dfree")

    # MatchOnce on a transformed reactant one complex can hold twice (issue
    # #153) stops rm_driver, which names the attribute…
    add_test(
        NAME rm_driver_refuses_match_once
        COMMAND rm_driver
            ${_rulemonkey_test_dir}/cpp/match_once_model.xml
            1 1 7
    )
    set_tests_properties(rm_driver_refuses_match_once PROPERTIES WILL_FAIL TRUE)
    add_test(
        NAME rm_driver_names_match_once
        COMMAND rm_driver
            ${_rulemonkey_test_dir}/cpp/match_once_model.xml
            1 1 7
    )
    set_tests_properties(rm_driver_names_match_once PROPERTIES
        PASS_REGULAR_EXPRESSION "\\(dimer_flip\\) marks its reactant A\\(s~0\\) MatchOnce.*ReactantPattern@matchOnce")

    # …and --ignore-unsupported runs it, counting each placement.
    add_test(
        NAME rm_driver_match_once_ignore_unsupported
        COMMAND rm_driver
            ${_rulemonkey_test_dir}/cpp/match_once_model.xml
            1 1 7 --ignore-unsupported
    )
    set_tests_properties(rm_driver_match_once_ignore_unsupported PROPERTIES
        PASS_REGULAR_EXPRESSION "\n1\t[0-9]+\t[0-9]+\t[0-9]+")
    # A model that declares compartments is refused: RM does not implement
    # them.  BNG2 writes <compartment>, lowercase, which RM used to miss, so
    # it ran such a model with no error and dropped its transport.
    add_test(
        NAME rm_driver_refuses_compartments
        COMMAND rm_driver ${_rulemonkey_test_dir}/cpp/compartment_model.xml 1 2 1
    )
    # The message alone would pass a run that only warned, so the run's
    # table must not appear either.
    set_tests_properties(rm_driver_refuses_compartments PROPERTIES
        PASS_REGULAR_EXPRESSION "Compartments declared"
        FAIL_REGULAR_EXPRESSION "Tcp")

    # …and --ignore-unsupported runs it, well mixed.
    add_test(
        NAME rm_driver_compartments_ignore_unsupported
        COMMAND rm_driver ${_rulemonkey_test_dir}/cpp/compartment_model.xml 1 2 1
            --ignore-unsupported
    )
    set_tests_properties(rm_driver_compartments_ignore_unsupported PROPERTIES
        PASS_REGULAR_EXPRESSION "Tcp")

    # An ordinary TotalRate rule is NOT refused — RM and NFsim agree on it, and
    # refusing would take out NFsim's own validation models (v21-v26) and
    # oscSystem, which are exactly this shape.  It warns and runs.
    add_test(
        NAME rm_driver_runs_plain_total_rate
        COMMAND rm_driver
            ${_rulemonkey_test_dir}/models/feature_coverage/xml/ft_total_rate.xml
            200 10 7
    )
    set_tests_properties(rm_driver_runs_plain_total_rate PROPERTIES
        PASS_REGULAR_EXPRESSION "Aoff.*Bfree.*Hoff")
endif()

# Cooperative-cancellation regression: pins down the CancelCallback
# contract on run() / simulate() / step_to() — pre-cancelled callback
# throws immediately, Cancelled inherits std::runtime_error, mid-session
# cancellation leaves the session at a partial time and is recoverable,
# and an always-true callback produces a bit-identical trajectory.
# Embedders (notably BNGsim's `timeout` kwarg path) rely on all four.
add_executable(cancellation_test cpp/cancellation_test.cpp)
target_link_libraries(cancellation_test PRIVATE rulemonkey)

add_test(
    NAME cancellation_test
    COMMAND cancellation_test
        ${_rulemonkey_test_dir}/reference/nfsim/xml/A_plus_A.xml
)

# parameter_scan / bifurcate regression (issue #8): pins down value
# generation (explicit list, linear + geometric ranges, degenerate
# single-point / zero-width cases), endpoint shape, fixed-seed
# determinism, the monotone AA response of A+A<->AA to the forward
# rate, global-function columns, the ascending-axis alignment of
# bifurcate's forward/backward branches, ScanSpec validation, that
# a sweep restores the swept parameter's override state, and that a
# carry-over chain keeps its state in memory rather than in a temp file
# another process can share (issue #92).
add_executable(parameter_scan_test cpp/parameter_scan_test.cpp)
target_link_libraries(parameter_scan_test PRIVATE rulemonkey)

add_test(
    NAME parameter_scan_test
    COMMAND parameter_scan_test
        ${_rulemonkey_test_dir}/reference/nfsim/xml/A_plus_A.xml
        ${_rulemonkey_test_dir}/models/feature_coverage/xml/ft_nested_functions.xml
)

# Replicate-ensemble regression (issue #113): pins down that replicate i of
# run_ensemble is bit-identical to run(ts, base_seed + i) with overrides in
# force, that the statistics are bit-identical for every thread count and
# agree with a two-pass mean / sample SD, the n_reps == 1 and validation
# edges, and that cancellation and a replicate's own exception both leave
# the simulator usable.
add_executable(ensemble_test cpp/ensemble_test.cpp)
target_link_libraries(ensemble_test PRIVATE rulemonkey)

add_test(
    NAME ensemble_test
    COMMAND ensemble_test
        ${_rulemonkey_test_dir}/reference/nfsim/xml/A_plus_A.xml
        ${_rulemonkey_test_dir}/models/feature_coverage/xml/ft_nested_functions.xml
)

# Replicate-scheduler regression (issue #113): drives detail::run_replicates
# with stand-in replicates to pin fold order, lowest-failure-wins under any
# timing, and failure-vs-cancel precedence.  Needs PRIVATE access to
# cpp/rulemonkey/ensemble.hpp (the scheduler is internal).
add_executable(ensemble_scheduler_test cpp/ensemble_scheduler_test.cpp)
target_link_libraries(ensemble_scheduler_test PRIVATE rulemonkey Threads::Threads)
target_include_directories(ensemble_scheduler_test PRIVATE ${_rulemonkey_private_include_dir})

add_test(NAME ensemble_scheduler_test COMMAND ensemble_scheduler_test)

# Explicit output-time (sample_times) regression (issue #16): pins down
# that TimeSpec::sample_times overrides the uniform n_points grid — an
# explicit subset of the uniform grid is bit-identical to the full run at
# the shared instants (sampling is non-invasive and event_count is
# unchanged), arbitrary non-uniform instants are echoed verbatim with one
# row each, and an out-of-order list throws.  Uses A+A<->AA so the
# observable values are exact integer counts and the bit-identical check is
# a true equality test.
add_executable(sample_times_test cpp/sample_times_test.cpp)
target_link_libraries(sample_times_test PRIVATE rulemonkey)

add_test(
    NAME sample_times_test
    COMMAND sample_times_test
        ${_rulemonkey_test_dir}/reference/nfsim/xml/A_plus_A.xml
)

# Session counterpart of sample_times_test: the stateful simulate(const
# TimeSpec&) overload honors TimeSpec::sample_times bit-identically to a
# uniform session run at the shared instants, works mid-protocol (continuing
# the trajectory after a prior segment), and validates that the segment start
# matches the current session time.
add_executable(session_sample_times_test cpp/session_sample_times_test.cpp)
target_link_libraries(session_sample_times_test PRIVATE rulemonkey)

add_test(
    NAME session_sample_times_test
    COMMAND session_sample_times_test
        ${_rulemonkey_test_dir}/reference/nfsim/xml/A_plus_A.xml
)

# rm_scan CLI smoke + `.scan` header regressions (issue #8).  Like the
# rm_driver function-column tests, these assert output shape directly
# via PASS/FAIL regexes.  Guarded on the rm_scan target so a tests-only
# build (RULEMONKEY_BUILD_CLI=OFF) still configures.
if(TARGET rm_scan)
    # parameter_scan: header is `# <param>` + observable names; no
    # function columns without --print-functions.
    add_test(
        NAME rm_scan_parameter_scan
        COMMAND rm_scan
            ${_rulemonkey_test_dir}/models/feature_coverage/xml/ft_nested_functions.xml
            --param k0 --min 0.01 --max 0.2 --n-points 4 --t-end 20
    )
    set_tests_properties(rm_scan_parameter_scan PROPERTIES
        PASS_REGULAR_EXPRESSION "# k0\t.*S_total"
        FAIL_REGULAR_EXPRESSION "phos_rate")

    # --print-functions appends the global-function columns.
    add_test(
        NAME rm_scan_print_functions
        COMMAND rm_scan
            ${_rulemonkey_test_dir}/models/feature_coverage/xml/ft_nested_functions.xml
            --param k0 --min 0.01 --max 0.2 --n-points 4 --t-end 20 --print-functions
    )
    set_tests_properties(rm_scan_print_functions PROPERTIES
        PASS_REGULAR_EXPRESSION "frac_P.*modulator.*phos_rate")

    # --bifurcate: every observable gets paired `_fwd` / `_bwd` columns.
    add_test(
        NAME rm_scan_bifurcate
        COMMAND rm_scan
            ${_rulemonkey_test_dir}/reference/nfsim/xml/A_plus_A.xml
            --param kp --min 0.001 --max 0.006 --n-points 5 --t-end 20 --bifurcate
    )
    set_tests_properties(rm_scan_bifurcate PROPERTIES
        PASS_REGULAR_EXPRESSION "A_1_fwd\tA_1_bwd")

    # -no-bscb is deprecated (issue #139): the library's warning must show,
    # and the scan must still write its output (see rm_driver_no_bscb_deprecated).
    add_test(
        NAME rm_scan_no_bscb_deprecated
        COMMAND rm_scan ${_rulemonkey_test_dir}/cpp/no_bscb_ring_dimer_model.xml
            --param kf --values 1,3 --t-end 10 -no-bscb
    )
    set_tests_properties(rm_scan_no_bscb_deprecated PROPERTIES
        PASS_REGULAR_EXPRESSION
            "removed in RuleMonkey 4\\.0.*# kf\tClosed|# kf\tClosed.*removed in RuleMonkey 4\\.0")

    # An invalid spec (n_points == 1 with distinct bounds) exits non-zero.
    add_test(
        NAME rm_scan_rejects_bad_spec
        COMMAND rm_scan
            ${_rulemonkey_test_dir}/reference/nfsim/xml/A_plus_A.xml
            --param kp --min 0.001 --max 0.006 --n-points 1 --t-end 20
    )
    set_tests_properties(rm_scan_rejects_bad_spec PROPERTIES WILL_FAIL TRUE)
endif()

# Strict numeric arguments for both drivers (issue #220): a value with
# trailing text (`--reps 1e3x`, `n_steps 4x`), a fraction for an integer,
# a negative seed, `inf` / `nan`, or an out-of-range value must stop the run
# with a message naming the argument; an integer written as an exact float
# (`--reps 1e3`) must be that integer.  One CMake script runs every case and
# checks the exit code, the message and that nothing ran.
if(TARGET rm_driver AND TARGET rm_scan)
    add_test(
        NAME cli_strict_numeric_args
        COMMAND ${CMAKE_COMMAND}
            -DRM_DRIVER=$<TARGET_FILE:rm_driver>
            -DRM_SCAN=$<TARGET_FILE:rm_scan>
            -DMODEL=${_rulemonkey_test_dir}/reference/nfsim/xml/A_plus_A.xml
            -DWORK_DIR=${CMAKE_CURRENT_BINARY_DIR}/cli_strict_numeric_args
            -P ${_rulemonkey_test_dir}/cli/strict_numeric_args.cmake
    )
    set_tests_properties(cli_strict_numeric_args PROPERTIES TIMEOUT 600)
endif()

# BNG2-oracle suite (tests/bng_oracle): models whose reference is BioNetGen's
# own network expansion rather than an NFsim ensemble, because they pin
# behaviour NFsim does not have.  Scored by z against the committed BNG2 mean;
# see tests/bng_oracle/README.md for why the suite is separate and how the two
# reference kinds (ode / ssa) are chosen.
#
# Needs rm_driver and a python3; skipped when either is absent so a
# library-only or CLI-disabled configure still passes.
if(TARGET rm_driver)
    find_package(Python3 COMPONENTS Interpreter QUIET)
    if(Python3_Interpreter_FOUND)
        add_test(
            NAME bng_oracle
            COMMAND ${Python3_EXECUTABLE} ${_rulemonkey_test_dir}/bng_oracle/check.py
                --driver $<TARGET_FILE:rm_driver>
        )
        # The 400-seed sampler model dominates; comfortably inside this on a
        # laptop, headroom for a loaded CI runner.
        #
        # A sanitizer build runs every one of the suite's rm_driver calls
        # instrumented, and there 600 s left no headroom.  The ubuntu asan
        # job took 435 s (PR #121) and 362 s (PR #136) on ordinary runners,
        # and on a runner 1.6x slower across the whole suite (PR #138) it
        # was killed at 600 s with 10 of its 13 models passed and none
        # failed.
        #
        # An unoptimized Debug build (the `debug` preset) is slow the same
        # way: the suite took 648 s on an Apple-silicon laptop that runs it
        # in 80 s from a Release build, so `ctest --preset debug` always
        # failed here on time alone.
        #
        # The suite has since grown to 27 models, and 1800 s ran out too: the
        # ubuntu asan job took 1110 to 1769 s in 13 runs, and on a slower
        # runner (PR #242) it was killed with 26 models passed and none failed.
        #
        # The longer limit applies to sanitizer and Debug builds only, so a
        # release build that slows down still fails here.
        set(_bng_oracle_timeout 600)
        if(RULEMONKEY_ENABLE_ASAN OR RULEMONKEY_ENABLE_TSAN OR CMAKE_BUILD_TYPE STREQUAL "Debug")
            set(_bng_oracle_timeout 3600)
        endif()
        set_tests_properties(bng_oracle PROPERTIES TIMEOUT ${_bng_oracle_timeout})
    endif()
endif()

# Reference-manifest gate (tests/harness): the MANIFEST.tsv at each
# reference root must cover exactly the vendored files, so the parity
# harnesses (feature_coverage, corpus, basicmodels) start from a clean
# clone.  A manifest that also hashed the gitignored `replicates/`
# scratch made the basicmodels suite unrunnable for anyone who had not
# generated the references themselves (issue #63), and nothing in the
# build noticed.  Pure stdlib Python and no rm_driver, so it runs on
# every ctest leg including the Windows build-clean gate — which is
# also where a backslash-separated manifest path would show up.
find_package(Python3 COMPONENTS Interpreter QUIET)
if(Python3_Interpreter_FOUND)
    add_test(
        NAME ref_manifest_test
        COMMAND ${Python3_EXECUTABLE} ${_rulemonkey_test_dir}/harness/test_ref_manifest.py
    )
    set_tests_properties(ref_manifest_test PROPERTIES TIMEOUT 300)

    # The event-trace analysis (issue #177) on a hand-made trace whose
    # rounds, steps and depths were worked out by hand.  Pure stdlib.
    add_test(
        NAME event_trace_width_selftest
        COMMAND ${Python3_EXECUTABLE} ${PROJECT_SOURCE_DIR}/harness/event_trace_width.py --self-test
    )
    set_tests_properties(event_trace_width_selftest PROPERTIES TIMEOUT 60)

    # A crashing rm_driver fails the parity harnesses (issue #221): the
    # feature_coverage CI gate used to drop a rep that segfaulted, exited
    # nonzero or timed out and pass the model on the reps left, or call a
    # model with none left "other" and exit 0; benchmark_full, basicmodels
    # and benchmark_validate filed the crash as a TIMEOUT.  Stand-in sh
    # drivers in RM_DRIVER's place, so no rm_driver and POSIX only.
    if(NOT WIN32)
        add_test(
            NAME rep_failures_test
            COMMAND ${Python3_EXECUTABLE} ${_rulemonkey_test_dir}/harness/test_rep_failures.py
        )
        set_tests_properties(rep_failures_test PROPERTIES TIMEOUT 300)
    endif()
endif()
