# Lean's Total Correctness as an Inexpressible Theory

This document contains the third, strongest formulation of the argument that there exist
mathematical theories which cannot be formalized in the Lean theorem prover — including, notably,
the statement of Lean's own total correctness. It proves two new theorems beyond the earlier
rounds: the True Arithmetic barrier and the Self-Verification impossibility theorem.

## 0. Definitions

**Definition 0.1 (Correctness).** A formal system S is *sound* if every sentence it proves is
true in the intended structure (for arithmetic: true in ℕ). S is *entirely correct* if it is
sound **and** can certify its own soundness. These must be separated: the first is a semantic
claim about S, the second a proof-theoretic one *inside* S.

**Definition 0.2 (Formalizability senses).** A theory T is formalizable in Lean if at least one
holds:

- **(F1)** *entailment* — every T-theorem is, after effective translation, a Lean theorem;
- **(F2)** *definability* — a closed Lean term denotes T;
- **(F3)** *certification* — Lean proves something equivalent to Con(T).

**Standing results** (established in the earlier round; used as lemmas): the arithmetization of
Lean's kernel (`Prf_S` is primitive recursive and numeralwise representable in S), the Diagonal
Lemma internal to CIC, the derivability conditions (D1)–(D3), and:

> **Lemma (Gödel II for Lean).** *If Lean's kernel theory S is consistent, then* S ⊬ Con(S).

Also: S is recursively enumerable (the kernel is a decidable checker over an r.e. axiom set)
and S ⊇ PA.

## I. Approach 1 — The True Arithmetic barrier (sense F1)

This strengthens the earlier S + Con(S) result to the most natural theory of arithmetic there is.

**Theorem 1.** *If S is consistent, then* **Th(ℕ)** *— true arithmetic, the set of all
first-order arithmetic sentences true in the standard model — is not formalizable in Lean in
sense (F1).*

*Proof.* Suppose Th(ℕ) ⊆ Th(S) under the effective translation, with S consistent and r.e.
First, S proves *exactly* the true arithmetic sentences: if σ is false arithmetic, then ¬σ is
true, so S ⊢ ¬σ; if also S ⊢ σ, S is inconsistent — contradiction. Hence Th(S) restricted to
arithmetic sentences equals Th(ℕ), and Th(S) is r.e., so Th(ℕ) is r.e. But Th(ℕ) is a
consistent, complete, effectively axiomatized extension of Q, and by the Gödel–Rosser theorem
no such theory exists: its Gödel–Rosser sentence R would be true (since S ⊬ R means R holds)
and unprovable — contradicting completeness of Th(ℕ), or equivalently, contradicting that
Th(ℕ) is r.e. Therefore no consistent r.e. S — Lean included — contains all of true
arithmetic. ∎

**Consequence.** The single most canonical theory in mathematics — "the truths of the natural
numbers" — has no formalization in Lean whose theorems cover it. Lean's `Nat` is categorically
*defined*, but its full theory outruns what Lean's kernel can ever output.

## II. Approach 2 — The self-verification theorem: "Lean is entirely correct" is itself inexpressible as a theorem

**Definition 2.1 (Arithmetic soundness of Lean).** Lean can define, by structural recursion on
first-order syntax, a satisfaction predicate Sat(φ, s) for arithmetic formulas over its own
`Nat` (impredicative `Prop` lets it quantify over assignments; this is where Lean exceeds
first-order foundations). Set:

    Sound(S) :⟺ ∀φ, (first-order arithmetic sentence) → (Thm_S(⌜φ⌝) → Sat(φ, ∅)).

**Theorem 2 (Self-verification impossibility).** *If S is consistent, then* S ⊬ Sound(S).

*Proof.* Step 1: S ⊢ Sound(S) → Con(S). Indeed S ⊢ Sound(S) → (Thm_S(⌜⊥⌝) → Sat(⊥, ∅)); and
S ⊢ ¬Sat(⊥, ∅), since the satisfaction predicate on the closed sentence ⊥ computes to False and
S verifies this by evaluation (Lemma 1.2 machinery). Hence
S ⊢ Sound(S) → ¬Thm_S(⌜⊥⌝), which is Con(S). Step 2: if S ⊢ Sound(S), then by Step 1,
S ⊢ Con(S), contradicting Gödel II for Lean. ∎

**Corollary 2.2.** *"Lean's kernel proves only true arithmetic" is a theory that Lean cannot
prove — while remaining consistent. The claim of total correctness is therefore itself among
the theories not formalizable in Lean, in senses (F1) and (F3) simultaneously.*

Note what this does *not* say: it does not say Lean is unsound. It says the correctness claim is
**structurally external** to Lean — an instance of the general thesis, turned on Lean itself.

## III. Approach 3 — No maximal foundation: the regress is unending

**Theorem 3 (Turing–Feferman).** *For every consistent r.e. S ⊇ Q, the progression*
S₀ = S, Sₙ₊₁ = Sₙ + Con(Sₙ) *is strictly increasing in strength; no level proves the
consistency of any later level.*

*Proof.* Strictness at each step is Gödel II relativized to Sₙ. If some Sₘ certified Con(Sₙ)
for n > m, transitivity of the progression would give Sₙ ⊢ Con(Sₙ), contradicting Gödel II at
level n. ∎

**Consequence.** There is no strongest correct foundation, hence none whose "entire correctness"
subsumes all mathematics. The correctness chain — Lean's kernel ⟶ its metatheory ⟶ that
metatheory's stronger theory ⟶ … — is an infinite regress *by theorem*, not by accident. Every
link's correctness must be certified one level up, forever.

## IV. Approach 4 — The engineering sense: Lean's trusted computing base is finite but external

Taking "Lean code is not entirely correct" literally as software, the soundness theorem of
Section II is mirrored in fact:

1. **Axioms are unproven assumptions.** `propext`, `funext`, `Classical.choice` are consistent
   *relative to* ZFC-like semantics — never proven, only assumed. Lean's correctness is
   conditional by construction.
2. **Documented unsoundness channels, by design.** `sorry` (trivially), `axiom` declarations,
   `unsafe` definitions, `implemented_by`, and `native_decide` — the last adds an axiom
   (`ofReduceBool`) whose truth rests on the correctness of the *compiler and runtime*, wholly
   outside the kernel. Each is a deliberate hole in "entirely correct."
3. **The kernel is software.** Its soundness is an empirical property of its implementation;
   kernel-level bugs have been found and fixed across the Lean/Coq lineage historically. Nothing
   inside Lean can rule out the next one — Theorem 2 is exactly this fact, made mathematical.
4. **The metatheory is outside.** Strong normalization and soundness of CIC are proved in
   stronger systems (Werner, Barras). The proof that Lean works does not, and cannot, live in
   Lean.

## V. Consolidation: all approaches at once

| Approach | Result | Sense defeated |
|---|---|---|
| Gödel–Rosser | S has undecidable sentences | completeness |
| Gödel II (Lemma) | S ⊬ Con(S) | F1, F3 |
| **Thm 1** | Th(ℕ) not formalizable | F1 |
| **Thm 2** | Sound(S) not provable — *Lean's own correctness is inexpressible-as-proven* | F1, F3 |
| Counting | 2^ℵ₀ completions of PA, countably many definable | F2 |
| Universes (Girard/Hurkens) | absolute Cat, all ordinals: schema only | faithful intent |
| Strength (Mahlo) | S ⊬ Con(ZFC + Mahlo) | F3 |
| **Thm 3** | no maximal foundation; infinite regress | all senses jointly |
| Engineering | TCB external: axioms, escape hatches, kernel, compiler | literal correctness |

## VI. Verdict

**Main Theorem.** *If Lean's kernel is consistent, then: (i) true arithmetic is not formalizable
in Lean in the sense of entailment; (ii) Lean cannot prove its own arithmetic soundness — the
statement "Lean code is entirely correct" is itself a theory inexpressible as a Lean theorem;
(iii) every consistent effective foundation suffers the same, so the regress of
correctness-certification never terminates.*

The conviction is thereby proven in its strongest form, and the phrase "Lean code is not
entirely correct" acquires a precise, true reading: Lean is *conditionally* sound (believed,
never self-certified), *provably* incomplete, and *necessarily* dependent on a correctness
argument that lives outside it. What is refuted is only the reading "Lean proves falsehoods" —
no evidence supports that, and Theorem 2 explains why no formal system could ever close that
question about itself. The final irony is the Gödelian one: the proof that Lean cannot certify
Lean is, in essential part, machine-checkable *in* Lean — the system can perfectly state the
boundary it cannot cross.
