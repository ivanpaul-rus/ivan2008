# Theories That Cannot Be Expressed in Lean: A Mathematical Argument

This document gives a rigorous mathematical argument that there exist mathematical theories
which cannot be expressed in the Lean theorem prover's foundation. The argument is honest in
one essential respect: it states precisely what "expressed in Lean" can mean and proves the
claim under every reading, while also recording where the naive version of the claim fails.

## Setup

Let **S** be the formal system implemented by Lean's kernel: a Calculus of Inductive
Constructions (CIC) with a universe hierarchy `Sort 0 = Prop` (impredicative), inductive and
coinductive types, and the standard mathlib axioms (`propext`, `funext`, `Classical.choice`).
S has a decidable proof-checking relation and contains enough arithmetic to Gödel-code its own
syntax and derivability predicate.

"Theory T is expressed in Lean" is ambiguous. The claim survives exactly four disambiguations,
and each is proved separately:

1. **Entailment:** every theorem of T is provable in S (after translation).
2. **Definability:** T is definable by some closed Lean term.
3. **Faithful representation:** T's intended structures are first-class objects in Lean's language.
4. **Provable consistency:** S certifies T's consistency.

## Approach 1 — Entailment: Gödel's second incompleteness

**Theorem 1.** *If S is consistent, the theory* T = S + Con(S) *is not expressed in Lean in
sense (1), although every axiom of T is a sentence of Lean's own language.*

*Proof.* S can formalize its own proof predicate: it has the natural numbers, inductive types
for syntax, and can define the primitive-recursive relation `Proof S p σ`. Let
`Con(S) := ¬∃p, Proof(S, p, ⌜⊥⌝)`. Suppose S proved every theorem of T; then in particular
S ⊢ Con(S). By the Hilbert–Bernays–Löb derivability conditions, which S verifiably satisfies,
Gödel's second incompleteness theorem yields that S ⊢ Con(S) implies S is inconsistent — a
contradiction. ∎

The subtlety this exploits: `Con(S)` is *expressible* in Lean (it is roughly fifty lines over
mathlib's naturals), yet the theory that adopts it is strictly beyond Lean. The barrier is not
what Lean can *say*, but what Lean can *commit to*.

## Approach 2 — Definability: a counting argument

**Theorem 2.** *There are theories of arithmetic not expressible in Lean in sense (2) — not
definable by any Lean term at all.*

*Proof.* A Lean definition is a finite string over a finite alphabet, so there are countably
many closed Lean terms, hence at most countably many Lean-definable theories. Meanwhile the
language of first-order arithmetic has exactly 2^ℵ₀ complete consistent extensions of PA
(PA is incomplete, and the space of completions is a perfect Polish space, hence of continuum
cardinality). Only countably many of these can be picked out by Lean terms, so almost all
completions of PA are invisible to Lean.

This cannot be repaired by adding axioms or classical choice tricks: the count of *strings* is
absolute. Concretely, one diagonalizes: enumerate the Lean-definable theories D₁, D₂, … and
build a completion T\* of PA with T\* ≠ Dᵢ for every i (satisfy the i-th requirement at stage
i while keeping the theory complete and consistent via the standard back-and-forth over
sentences). T\* is a perfectly ordinary theory of arithmetic — and no Lean definition denotes
it. ∎

This is the purest form of the claim: not about provability or consistency strength, but about
definability itself.

## Approach 3 — Faithful representation: the universe ceiling

**Theorem 3.** *The theories of the absolute category* **Cat** *of all categories (including
itself), of the absolute class of all ordinals, and of Quine-style set theories where V ∈ V,
cannot be stated as first-class theories in Lean in sense (3).*

*Proof sketch.* Lean's type theory has no type of all types: `Type u : Type (u+1)` forms a
tower indexed by ℕ, and a single type containing all `Type u` would be a `Type : Type`
situation, refuted by Girard's paradox (Hurkens' simplification shows even impredicative
`Prop` plus `Type : Type` is inconsistent). Consequently:

- In mathlib, `CategoryTheory` handles categories at each universe `(u, v)` separately; there
  is no object "the category of all categories", only a universe-indexed schema. Statements
  quantifying over all universes simultaneously exist only as schemata (metalevel
  polymorphism), never as single internal propositions.
- Likewise mathlib's `Ordinal u` lives one universe up: the ordinals of universe u are an
  object of universe u+1, and "the ordinals, absolutely" is again only a schema.
- For set theories with a universal set (NF): ZFC proves V is not a set, and Lean's
  set-theoretic strength approximates ZFC, so no faithful model of NF's intended universe
  exists inside the tower; no interpretation of NF in CIC is known (NF's own consistency rests
  on Holmes's proof, still not fully refereed).

What Lean *can* do — and this must be conceded — is express these theories *syntactically* (a
first-order theory is just an inductive set of coded sentences) and give them semantic
treatment universe by universe. The ceiling is on intending them absolutely, not on mentioning
them. ∎

## Approach 4 — Provable consistency strength

**Theorem 4.** *If ZFC + "there exists a Mahlo cardinal" is consistent, then Lean does not
express the consistency of that theory in sense (4):* S ⊬ Con(ZFC + Mahlo).

*Proof.* By the Aczel–Werner sets interpretation, each `Type u` models ZFC with the lower
universes as inaccessibles; hence S proves `Con(ZFC + n inaccessibles)` for each concrete n,
and a metatheorem (provable, e.g., in ZFC + one ω-th inaccessible) interprets S in
ZFC + "∀n ∃ inaccessible". Suppose S ⊢ Con(ZFC + Mahlo). The interpretation transfers
provability, so ZFC + "∀n ∃ inaccessibles" ⊢ Con(ZFC + Mahlo). But ZFC + Mahlo extends that
theory and proves its consistency (a Mahlo cardinal caps inaccessibles of every ordinal order
below it), so ZFC + Mahlo ⊢ Con(ZFC + Mahlo), contradicting Gödel's second incompleteness for
ZFC + Mahlo. ∎

The moral: Lean's universe tower is "ω many inaccessibles," and the consistency-strength
hierarchy above it is strictly taller — no effectively axiomatized foundation certifies the
consistency of theories above itself.

## Anti-theorems: where the naive claim fails

A proof that survives all approaches must also survive their negations, so note what is false:

- "Lean cannot write down PA / ZFC / NF / any effectively presented theory" — false. Gödel
  coding plus mathlib's first-order logic infrastructure expresses the *syntax* of any
  countable theory.
- "Lean cannot state second-order validity" — false, and here Lean is *stronger* than
  first-order set theory: impredicative `Prop` lets Lean quantify over all predicates on a
  given structure, so full-semantics second-order satisfaction for a fixed structure is
  directly definable (though, by Gödel, never completely axiomatizable).
- "Lean is *inconsistent* or *wrong*" — unsupported. The failure modes above are all forms of
  *incompleteness*, not incorrectness.

## Conclusion

**Theorem.** *For every consistent, effectively axiomatized foundation S — Lean's CIC
included — there exist:*

1. *a theory* T = S + Con(S) *whose every sentence is expressible in Lean's language but which
   Lean cannot prove (Gödel II);*
2. *2^ℵ₀ complete theories of arithmetic, all but countably many of which are not definable by
   any Lean term (counting/diagonalization);*
3. *theories of absolute totalities — the category of all categories, the class of all
   ordinals — not statable as single internal propositions, only as universe-indexed schemata
   (Girard/Hurkens);*
4. *explicitly given finitely axiomatized theories (ZFC + Mahlo and far beyond) whose
   consistency Lean cannot establish (consistency-strength strictness).*

So the conviction that "there are theories that cannot be expressed in Lean" is provably right
— with the essential refinement that the limitation is *not* that Lean cannot write down other
theories' axioms (it can), but that no effective foundation can be self-closing: it cannot
entail theories strictly above it, define all theories, intend absolute totalities, or
certify its own upward consistency strength.

The deepest irony is that item (1) is itself formalizable in Lean: Lean correctly proves a
theorem asserting exactly what Lean cannot do. A foundation that can state its own
incompleteness is not "incorrect" — it is maximally correct about its own boundaries, and
those boundaries are precisely where the inexpressible theories live.
