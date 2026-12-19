# Article — matter sector

**Status (4 October 2026): not for submission.** By a decision of that date the draft is
not published without a notable discovery; after R100–R116 the record holds exclusions,
identities and ratios at 1–3 % on posed inputs, none of which is one. The draft stays here as
the consolidated record.

`DS_matter_sector.tex` is now a **first content draft** (20 pages, compiles clean, zero
undefined references), consolidating the redraw recorded in `../redraw/BASE.md`
(R1–R150, 145 scripts). It keeps the skeleton's section order and the `\status{...}`
ledger; every number in it is produced by a script under `../redraw/`.

What the draft claims, and at what level, is in its Section 7 (the six-level ledger).
Its firmest results are two exclusions: the electron representation the redraw had
built (charge `e` on a ring of radius `λ̄_e`) is excluded by the measured form factors
(R100–R102), the decision recorded being that the electromagnetic electron is Dirac's
(R103); and the electron read as the quantum of the medium's field (R104), consistent
in itself, cannot be carried by the base's cubic weave, whose every spin-½ excitation
propagates at 2/3 of the weave's light speed (R106–R107), nor by any pulse network of its
type (the spinor's 1/3 is an identity, R110), and the n ≥ 3 bundles carry a continuous
Berry charge, not a spinor (R108). The lattice structure that carries the spinor and the
photon at one speed, the Weyl automaton (R111), needs a node that the manuscript's
constraints C1–C5 do not derive (R112). The sector's positive claims are hadronic and
generational ratios.

Two placeholders remain for the author: the model designation of the second AI
system in the Disclosure, and the subtitle if a different one is wanted.

## What is already set up

- The **preamble is byte-identical** to the V2.10 manuscript's, up to the
  hyperref block: same document class, packages, theorem environments, TikZ
  libraries and the `\dqd` / `\Ncd` macros. It builds with the same toolchain
  (`latexmk -pdf`), so nothing has to be rediscovered.
- A `\status{...}` macro. **Every claim carries its maturity level** — one of
  the six: *Derived*, *Conditionally derived*, *Calibrated*, *Postulated*,
  *Reparametrized*, *Closed*. A ratio obtained by fitting a measured mass is
  *Reparametrized*.
- A section skeleton in the order the argument has to run, each section carrying
  as comments the facts and traps it must respect, taken from
  [`../CONSTRAINTS.md`](../CONSTRAINTS.md).
- A bibliography with the two entries any such paper needs.

## Two things to settle before writing

**The scope section comes first, and is not optional.** The main manuscript
withdrew its muon, tau, W, Z and H table entries as *reverse-engineered mass fits
without predictive content*. A matter-sector paper that does not open by
delimiting itself repeats that failure in a new place.

**The provenance paragraph decides what may be claimed.** The main manuscript
states its own limit plainly: *both numerical implementations originate from this
same collaboration; independent third-party verification has not yet been
performed.* A second AI system changes that sentence only under one of two
readings, and they must not be conflated:

- the second system was given the DS manuscript and asked to extend it — the
  prior is shared, and this is **not** independent verification;
- the second system reproduced a result from the structure equations alone,
  without the manuscript's conclusions — closer to independence, and the protocol
  must be described precisely enough for a reader to judge.

Which one applies is a fact about how the work was actually produced. It belongs
in the Acknowledgments, stated, not implied.

## Build

```bash
latexmk -pdf -interaction=nonstopmode -halt-on-error DS_matter_sector.tex
```

Build products are gitignored: this is a draft. When it is deposited it moves to
a release folder and ships its build products like the other packages.
