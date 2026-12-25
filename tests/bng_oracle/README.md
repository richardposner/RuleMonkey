# BNG2-oracle regression suite

Models whose expected behaviour comes from **BioNetGen itself** — `BNG2.pl`'s
`generate_network()` expansion, integrated by the BioNetGen solver — rather than
from an NFsim ensemble.

## Why this is separate from `tests/reference/`

The rest of the corpus scores RuleMonkey against NFsim ensembles, which works
because RuleMonkey and NFsim agree almost everywhere. These models are the
exception: they pin behaviour where **NFsim is wrong**, so an NFsim reference
would be permanently red for the wrong reason and would pull RuleMonkey back
onto the defect it just fixed. The issues these models come from establish
ground truth by reading BNG2's generated reaction network directly, and this
suite keeps that same oracle.

A model belongs here when its reference has to be BioNetGen's own answer. A
model that merely happens to agree with NFsim belongs in the regular corpus.

## Reference kinds

Recorded per model in `generate_references.py`.

**`ode`** — `generate_network()` + `simulate(method=>"ode")`. The default, and
what the issue tables are read off. Valid when populations are large enough
that the mass-action ODE *is* the mean of the SSA; for a catalytic rule with a
conserved catalyst the substrate decay is pseudo-first-order, so it is exact.
`context_dor_price` qualifies for the same reason once its catalysts have
settled, which they do inside the first 1% of the run.

**`ssa`** — `generate_network()` + an ensemble of `simulate(method=>"ssa")`
reps, with mean and SEM committed. Needed for a model that deliberately runs at
a handful of complexes, where the ODE prices an `X + X` reaction as `[X]^2`
while the SSA prices it as `N(N-1)` — a factor of 2 at two copies. That is the
ordinary deterministic-limit gap and says nothing about the model; it just means
the deterministic solver is answering a different question than a 4-complex
stochastic model asks. Same tool, same expanded network, stochastic integrator.

`context_nary` takes it for the other reason: its rate is a product of two
substrate pools that deplete together and a catalyst-complex population that
fluctuates as dimers form and break, so the ODE of the means is not the mean of
the SSA. A stochastic reference sidesteps the question entirely — it is the same
process, not an approximation to it. `context_remote_move` runs a single chain
per channel, so it takes the SSA for the first reason. `product_split_rings`
takes it for the second: one channel's rate is a product of two pools, dimers
and free C, that deplete together.

## Models

| model | reference | pins |
|---|---|---|
| `context_symmetry` | ode | An untransformed (context) reactant pattern is counted once per matching **complex**, not once per matching molecule — including the `Bind_sym` guard in the other direction, where the rule *does* transform the pattern and the 2x is correct (GH #33). |
| `context_sampler` | ssa | The same slot is **drawn** the way it is **counted**. Counting per complex while sampling per molecule leaves the same-complex rejection mis-weighted, which is a systematic bias wherever complexes hold unequal numbers of context matches (GH #33). |
| `context_nary` | ssa | The same per-complex count on a rule with **three or more** reactant patterns, which takes the n-ary distinct-tuple machinery rather than the two-slot propensity (GH #42). Pins it on a static homodimer (2x), a static homotrimer ring against a single-molecule pattern (3x), and a catalyst dimer that forms and breaks for the whole run — plus `Guard_trans`, an n-ary rule that *does* transform its multi-subunit slot and must keep its 2x. |
| `context_remote_move` | ssa | The per-complex count **reaches the propensity in the event that changes it**, when a bond forms or breaks out of the event's own reach. Breaking the middle bond of `E-A-B-B-A-E` takes the number of complexes holding an `E` from 1 to 2, while the molecules the event updates, one bond out from the `B`s, include no `E`. RuleMonkey 3.12.0 kept the tally right but recomputed the rule's propensity only when an `E` was next touched, and read about 10% slow on the two-slot rule and on a three-pattern rule, by 14 and 16 standard errors (GH #33, #42). The `E-B-B-E` control, with its catalyst one bond from the bond, was always right. |
| `context_dor_price` | ode | **Which** molecule of the collapsed complex prices the surviving instance, when the context pattern also carries a per-molecule local function tag: the species' canonically-first match, as BNG2 expands it, and not the lowest live molecule id (GH #52). Three columns of the same chemistry that BNG gives the identical rate — seeded, assembled in-run, and one whose canonically-first molecule carries the *larger* value — so any disagreement between them is the defect. |
| `species_delete` | ode | **Deleting a species.** A whole-species delete (`A() -> 0`, no `DeleteMolecules`) fires once per matching species, because BNG2 makes the species its reaction center — on homodimers, trimers named through either subunit, the same trimer named `A().B()` and `B().A()`, and dimers that assemble during the run. NFsim counts one per match of the pattern's first molecule, which is 2x on most of these and order-dependent. A partial delete without the keyword (`C(x!1).D(x!1) -> D(x)`) drops only the named molecule and fires only if the remainder forms exactly the product patterns; NFsim refuses it at load. |
| `product_split` | ode | **The `+` between product patterns.** A bond the rule deletes between molecules it maps into different product patterns must leave them in different complexes once all of the rule's operations apply, whatever the number of reactant patterns (issue #102). Two-reactant splits and a split that also makes a bond, on ring pairs (never fire) and single pairs (fire). A rule deleting both bonds of a ring (fires). A deleted bond whose ends stay in one product pattern, held by a ring (fires) or not (never fires). Controls: the one-reactant split, and an energy (Arrhenius) unbinding rule, which RuleMonkey expands at load. NFsim `-bscb` gets six of the eleven columns wrong. |
| `product_split_full` | ode | **The `+` and `.` where a check bond by bond cannot decide them** (issue #104). A molecule deleted out of a complex under `DeleteMolecules`: a `+` between its neighbours on a chain (fires) and a ring (never fires), the same chain with an extra molecule on the deleted one (fires, the extra piece allowed), and a `.` on a ring (fires) and a chain (never fires). A delete without the keyword that leaves as many species as product patterns, but the wrong ones (never fires). A pattern cut into three pieces, under a `+` and under a `.`, on chains and rings. A molecule joined to its pattern only by `.`, on either side of a deleted bond, and held by a bond the rule keeps. |
| `products_never_form` | ode | **A rule whose right-hand side can never be true** (issue #105). Two molecules in one product pattern that start in different reactant patterns, one of them named by no component, or that the rule creates, with no bond added between them; and two molecules of one complex written into different product patterns with nothing deleted between them. BNG2 generates no reaction for any of them. Controls: a created molecule the rule bonds, and a pair the rule does part. |
| `product_split_rings` | ssa | **The `+` between product patterns on rings, under RuleMonkey's default flag.** Two channels from PR #137, which ran them under `-no-bscb` and was closed unmerged (issues #123, #139). The rings have four members, so the ends of the deleted bond stay joined the long way round, through the other two molecules, rather than by a second bond as on `product_split`'s rings. In each channel, rings the rule cannot part sit beside dimers it can, so a rule stopped altogether fails too. A unimolecular split, and the same with two reactant patterns and a bond made, whose C pool depletes as it binds, hence the SSA. Unlike the other models here, it pins no fix: RuleMonkey 3.13.0 passes it. NFsim 1.14.3, with `-bscb` or `-cb`, gets both channels wrong: it opens the rings. |
| `match_once` | ode | **MatchOnce on a reactant the rule transforms, in the shapes RuleMonkey runs** (issue #153). BNG2 makes one reaction per species from a MatchOnce reactant, at the first match it finds; RuleMonkey counts one per placement of the reaction center, and refuses the reactant at load wherever a complex can hold two. Each column is a shape it runs: a reactant listing its bond site free beside dimers it must not touch, a context catalyst dimer, a whole-species delete, a molecule delete on a repeated component, a repeated component as context to the one changed, a type whose two bond sites the pattern lists free, a free site another rule bonds during the run, binding, synthesis, a type with no bond site, a receptor bound to a one-site ligand, a hub bound at both sites to one-site partners, a ring a rule closes within one molecule, a ring in a seed, and four patterns of two molecules: the receptor with its ligand as context, the same with the rate law tagging the ligand per molecule (RuleMonkey counts one reaction per tagged molecule, one here), an `X.Y` pattern over a `Y` bound to two `X` (two matches, one placement of the center), and an unbinding. MatchOnce changes nothing in BNG2's network for any of these shapes, which is why RuleMonkey may run them, so the model would pass had RuleMonkey ignored the attribute: what it pins is that each shape runs, at BNG2's rate. `tests/cpp/match_once_test.cpp` pins the refusals. |
| `arrhenius_formula` | ode | **The Arrhenius rate law as BNG2's network builds it** (issue #107): `exp(-(Ea0 + phi*dG))` with `dG` the reaction the rule writes, `1-phi` for the reverse half of a reversible rule, and no `RT`. phi = 0.3, and no parameter named `RT`. A reversible rule written as binding and one written as unbinding, unidirectional rules that make and break a bond, and a cooperative context pattern. And rules the modeler labelled `_reverse_Gone`, with no rule `Gone`, and `_reverse_Flip`, beside an unrelated rule `Flip`: rules as written, which take phi like any other, though BNG2 names the reverse half of a reversible rule that way (issue #109). And a cooperative pattern written with `!+`, which the load-time expansion prices exactly. |
| `arrhenius_rt` | ode | **A parameter named `RT` is ordinary** (issue #107): energies in kJ/mol, divided by the model's own `RT` where they are used, as BNG2's `Models2/energy_example1.bngl` does. The same rates as `arrhenius_formula`'s reversible rule and bond-breaking rule. |
| `arrhenius_context` | ode | **Arrhenius rules whose energy patterns or reactant context the load-time expansion cannot price** (issue #109), run on the exact path, with dG counted at each firing. Unidirectional unbinding of seeded complexes, one column pair per shape: a state in a pattern; a site it requires free; wildcard bonds only; a `!+` and a context bond on a second site named like the reaction site; a context site with two partners, one of them made only by a rule; context two bonds out; two context bonds; a context site declared twice; a `!?` BNG2 counts twice; a ring opened by a rule written with `.`; and a state, a third molecule and a free site in the rule's own reactant pattern. RuleMonkey 3.11.0 missed the issue's eight cases by 48-52 standard errors. |
| `arrhenius_context_bind` | ssa | **The same for reversible binding**, both halves on the exact path, phi = 0.35: cooperativity across the bond, favourable and not, where the rate is not a product of the two sides'; wildcard bonds only; the pair named twice on a trivalent molecule; a state and a free site in a pattern; and a state and a bond in the rule's own reactant pattern. The bond is weak, so a third of each pool binds and every energy moves its columns. |
| `delete_split` | ode | **A molecule deleted out of a complex splits it** (issue #148). Deleting the middle of a chain leaves two complexes, so a rule with a `.` between two molecules (`A(s~0).B(t~0)`) must lose every match that now spans them. RuleMonkey 3.13.0 left those matches counted and fired the rule on molecules in different complexes: A1(0.5) read 1312, 1256 and 1263 at seeds 1-3, for BNG2's 788. And a complex that shrinks without coming apart: its `.` matches drop with each molecule deleted from it, on a molecule beyond the deleted one's neighbours too, where RuleMonkey 3.13.0 read P1(0.5) 602, for 532. |
| `delete_gone` | ode | **A deleted molecule leaves no count behind** (issue #148). A rule that deletes molecules with `DeleteMolecules` and keeps the rest; one that deletes without the keyword; and a `.` rule beside them. RuleMonkey 3.13.0 kept the deleted Y's rows: Ytot(0.5) read 1000, for BNG2's 82. |
| `reactant_constraints` | ode | **`include_reactants` and `exclude_reactants` test the reactant species** (issue #149): the whole complex the reactant pattern matched, not its first molecule. An include and an exclude on a partner bound to the reactant molecule, and an include on one two bonds away. RuleMonkey 3.13.0 never fired the includes and never excluded. |
| `constraint_embedding` | ode | **A constraint pattern of several molecules is one embedding.** A bonded pattern (`B(e!1).E(b!1)`) and a `.` pattern (`B2(t~1).E2()`), each on species where the pattern's molecules are all present but not as the pattern joins them. RuleMonkey 3.13.0 dropped the constraint pattern's bonds at load and matched its molecules one at a time. |
| `include_or` | ode | **The patterns of one constraint list are alternatives.** `include_reactants(1,Bi,Ei)` fires on a species holding either; RuleMonkey 3.13.0 required both, and so never fired. The same list as an exclude, which was right either way, as a control. |
| `product_constraints` | ode | **`include_products` and `exclude_products` test the product species, after the event.** A state the rule writes, a split that takes the excluded molecule away or leaves it, a molecule and a bond the rule adds, a bond it makes inside a complex (a two-molecule constraint pattern), and a molecule it deletes. RuleMonkey 3.13.0 tested one reactant molecule before the event, and got all five wrong. |
| `observable_match_once` | ode | **`{MatchOnce}` on an observable, and a Species observable in a local function, count once where they match** (issue #165). Molecules observables of one- and two-molecule MatchOnce patterns, on species holding two matching molecules, as bonds break; a Molecules observable mixing a MatchOnce pattern with a plain one; rate laws reading both; and local functions reading a MatchOnce and a Species observable through a molecule tag and a complex tag. NFsim 2.0.1 counts every match of a MatchOnce pattern, and so did RuleMonkey 3.13.0, which also counted every match of a Species pattern in a local function. |
| `local_two_tags` | ode | **A local rate law that reads two tags reads each where it sits** (issue #183). Products of one factor per reactant, in the shapes BNG2 writes them: `fA(x)*fB(y)`, one function of both tags called with its arguments swapped, `FunctionProduct`s with a factor reading both reactants (written both ways round) or with both factors on one reactant, a quotient, a pattern tag beside a molecule tag, a unimolecular `FunctionProduct`, and a unimolecular rule whose two-tag function reads one of them (one column for each tag, since BNG2 lists a Function's Arguments in hash order). Then BNG2's binding of a called function's arguments by position where a name is bound already (`fx(x)*fx(y)` reads `fx` at `x`, then at `y`, directly and through a function of both tags; BioNetGen 2.9.5 read it at `x` twice, issue #186), a call that passes fewer arguments than the function declares, a name passed that no enclosing scope binds, which BNG2 looks up where it is read (two shapes), a unimolecular rate law that calls a function at one tag under the name of the other, signs on operands that cancel, and a bare observable beside its tagged use, read system-wide. RuleMonkey 3.14.0 read every tag at one place, and never fired the unimolecular `FunctionProduct`. `tests/cpp/local_two_tags_test.cpp` pins the shapes it refuses. |
| `local_two_tags_bare` | ode | **The same, with a bare observable beside the tags that moves as the rule fires** (issue #183): `fG9(x,y)` reads `SA9` at the A, `SB9` at the B, and the free B left system-wide. A model of its own because RM rescans such a rule in full whenever the observable moves, and a rescan walks the whole pool. |
| `species_zero_count` | ode | **A Species observable whose relation a count of zero satisfies** (issue #218): `R()<2`, `R()<=1`, `R()==0`, `R()>=0` and two-molecule and bond-constrained patterns, counted across a pool where complexes split, lose a molecule, are deleted and are made, and read by two rate laws and by local functions through a molecule tag on the pattern's type, a molecule tag on another type and a complex tag. BNG2 applies the relation to every species, one with no match included. RuleMonkey 3.14.0 counted only the complexes a pattern matched, and read 50 for `R()<2` at t = 50, for BNG2's 761; none of the local arms fired. Also a `Molecules {MatchOnce}R()<2`, whose relation BNG2 never reads: RuleMonkey 3.14.0 applied it, for 50 against 60. |
| `species_zero_bind` | ssa | **The same as complexes join**: the issue's model, 100 L and 100 R binding, with `R()<1` (free L), `R()<=1` (every complex) and `L(r!1).R(l!1)<1` (free L and R), which a rate law reads. RuleMonkey 3.14.0 read 0, 100 and 0 at every time, and never made the rate law's product. Second order, so BNG2's network SSA. |
| `same_site_binding` | ode | **Two reactant patterns of one type binding one site name** (issue #215). Where the patterns differ, or are isomorphic but the product tells the two molecules apart, BNG2 writes symmetry factor 1, and a pair of molecules that both match both patterns is two reactions, one with each molecule as reactant 1. RuleMonkey 3.14.3 priced these rules from per-molecule classes of binding sites and counted such a pair once, whatever the factor: `A1(a,b~P) + A1(a)` read A1free(1) 498 for 333. Columns that were wrong: that rule on one state and on two (with the bound b~P and b~U, which pin which pairs fire); isomorphic patterns with an asymmetric product; two-molecule patterns on one side and on both; a global-function rate law; two bonds; `exclude_reactants`; and the cases where the classes disagree with the matches the sampler draws from: two matches per binding site (A18, A19, A24, a quarter of the rate), isomorphic patterns written in two molecule orders (A15, A17, factor 0.5 never applied) and a bond made inside one reactant pattern (A13, twice the rate). Controls that were right before: the symmetric rule, patterns no site matches both of, a pattern counted from a molecule other than the one that binds, a local-function rate law, an unbinding, the bond inside one pattern when the pattern is asymmetric, both patterns seeded off the binding molecule (A14, which a class-based fix ran at twice its rate), the A15 rule written in one order, and a symmetric two-bond rule. `tests/cpp/homodimer_rate_test.cpp` pins the same at small N against the chemical master equation. |
| `context_dot_joined` | ode | **A context pattern whose molecules are joined by `.` and not all by its own bonds** (issue #216): `E(s~1).E(s~0)` means an E(s~1) and an E(s~0) anywhere in one complex. RuleMonkey 3.14.3 counted it one reaction per matching complex, as BNG2 does, but drew it by walking the pattern's bonds out of the seed, which never reaches the second E: every draw was a null event and a bimolecular rule never fired (Dot_A read 500 at t = 10 for BNG2's 370.4). Context in slot A and in slot B; `Ec(s~1).Ec()` on dimers and trimers, which hold several embeddings and are one reaction apiece; a bonded pair with a third molecule the pattern joins by `.`, written with the bonded pair first and with the unbonded molecule first; a hub bonded to two B where which B the bond reaches decides whether the `.`-joined B can be placed, in slot B and as unimolecular synthesis, where RuleMonkey 3.14.3 dead-ended on half the draws of hubs holding one B(x~p) and ran at 3/4 of BNG2's rate; and catalyst dimers whose subunits flip state and whose bonds break for the whole run. The count had gaps the failed draw hid, each a channel here: the other reactant holding a bond (`Tu(y!1).Uu(y!1)`), which the count checked against a slot it had not placed and so read zero; catalysts whose state flips three bonds from the seed, past the reach of the deepest rule pattern, and on a molecule type no rule seeds on, where the count went stale (RuleMonkey 3.14.3: Scaf_uni 55 for BNG2's 78, Piece_uni 0 for 76); and a B with two c sites, the first holding a C(s~0), where the count followed the first and missed the match through the second (Sym_uni 0 for 120). Cen_uni is the same staleness on a pattern with a reaction center, `Kk(Y~U).Kk(Y~U) -> Kk(Y~U).Kk(Y~P)` on Kk-Xk-Xk-Kk whose Ks flip back (RuleMonkey 3.14.3: 20.7 for 26.7). Wide_uni is Scaf_uni on a type whose state component comes 65th, past the 64 bits in which an event recorded the components it wrote, so a flip asked for no recount (55.5 for 78 with that record restored). `tests/cpp/dot_context_test.cpp` requires that the model makes no null event. |
| `context_dot_joined_b` | ode | **The same patterns in reactant slot B, where an event away from the seed changes the count** (issue #216). `Sp() + Ep(s~1).Ep(s~0)` on E(s~1)-Sca-Scb-E(s~0) chains whose Scb-E(s~0) bond breaks, and `Sq() + Eq(s~1).Eq(s~0)` on E-scaffold-E with the Es flipping state; Cen_B is the first with a reaction center, `Sr() + Er(s~1).Er(s~0,t~0) -> Sr() + Er(s~1).Er(s~0,t~1)`, which RuleMonkey 3.14.3 got right and which now takes the same whole-complex recount. RuleMonkey re-counted whole complexes for slot A's `.`-joined patterns only, and only when a bond changed; here the E three bonds from the break, or two from the flip, kept its count, and the complex drew null events (a chain whole at t = 0 read as whole for the whole run). `tests/cpp/dot_context_test.cpp` requires that this model makes no null event either. |
| `context_site_choice` | ode | **A context pattern bonded together through a molecule with a choice of sites** (issue #236): `A(b!1).B(a!1,c!2).C(b!2,s~1)` on a B(a,c,c) with a C(s~0) on its first c and a C(s~1) on its second. RuleMonkey 3.14.3 took the first c and never tried the second, so it counted no match and the rule never fired (Uni_miss read 0 at t = 20 for BNG2's 200), with no null event to show for it; written with the C(s~1) first, the same complex fired at BNG2's rate. The context as a one-reactant rule, in slots A and B of a two-reactant rule, and in a three-reactant rule, which takes separate code; a complex with two matches, which is still one reaction; a choice at each of two molecules in a row; a ring that closes only through the second site; and complexes whose C change state (Flip read 55 for 122) or fall off during the run. `tests/cpp/dot_context_test.cpp` requires that this model makes no null event. |

## Running

`ctest -R bng_oracle` runs it, or directly:

```bash
python3 tests/bng_oracle/check.py --driver build/release/rm_driver
```

Scoring is a z on the difference of two means, combining RuleMonkey's ensemble
SEM with the reference's own in quadrature, so a stochastic reference is not
treated as exact. Each model but `product_split_rings` fails by tens of sigma
against the engine before its fix, which is the property that makes them
worth committing; that one guards the default `+` on rings.

A model's entry in `check.py`'s `MODELS` may carry `"flags"`, extra
`rm_driver` arguments passed after the seed. BNG2's reference takes none, as
its network has no switch. No model sets it today, so every model runs
RuleMonkey's defaults. It may also carry `"z"`, its own pass threshold in
place of the default 6. The deletion and constraint models use 4, and run
96 seeds so that a correct engine clears 4 standard errors with room to
spare: at 24 seeds the estimated standard error widens the tail enough
that one cell in a hundred-odd could cross 4 by chance on a platform whose
trajectories differ.

## Regenerating

Needs BioNetGen installs (not vendored). The committed XML and `ode`
references are 2.9.5's, except `local_two_tags`, which is 2.9.6's, and the
`ssa` ensembles are 2.9.3's. The command below regenerates the XML and
`ode` references with 2.9.6 and the `ssa` ensembles with 2.9.3:

```bash
BNG2=~/Simulations/BioNetGen-2.9.6/BNG2.pl \
BNG2_SSA=~/Simulations/BioNetGen-2.9.3/BNG2.pl \
    python3 tests/bng_oracle/generate_references.py
```

This rewrites both `xml/` and `reference/`. The SSA models run their reps in
parallel and take a few minutes. `--model NAME` regenerates one model;
`BNG2_SSA` is needed only for an `ssa` one.

The SSA references are 2.9.3's because the mean of a 2.9.4 or 2.9.5 SSA
ensemble over seeds is wrong (see "Which BioNetGen" in `docs/test_corpora.md`,
and [RuleWorld/bionetgen#367](https://github.com/RuleWorld/bionetgen/issues/367)),
so the script refuses to run an `ssa` model with either. 2.9.6 fixes that
defect, and the script accepts it. It runs each
BNG2.pl with `BNGPATH` set to that BNG2.pl's own directory: BNG2.pl loads its
Perl modules and `run_network` from `$BNGPATH` when that is set, so a
`BNGPATH` pointing at the other install would run the other version.
