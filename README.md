# PiQuant

PiQuant extends the π-calculus with quantum variables. In PiQuant a qubit is a
process that broadcasts its state on a channel. Gates are processes that change
that state, and reading from the channel is a measurement that collapses it.

This repository holds the reference interpreter, written in OCaml, that goes
with the paper:

> Catalin Toma and Manuel Oriol. *PiQuant: Modeling Quantum Computing with
> π-calculus*. arXiv:2609.13156, 2026. <https://arxiv.org/abs/2609.13156>

The interpreter reads a PiQuant process and explores **every** reduction path.
It prints each intermediate process, the density matrices, and the cumulative
probability of each measurement branch.

---

## Contents

1. [Requirements](#1-requirements)
2. [Installation](#2-installation)
3. [Running the interpreter](#3-running-the-interpreter)
4. [Input syntax](#4-input-syntax)
5. [Examples from the paper](#5-examples-from-the-paper)
6. [p-bits (probabilistic bits)](#6-p-bits-probabilistic-bits)
7. [Known limitations](#7-known-limitations)
8. [Repository layout](#8-repository-layout)
9. [Citing](#9-citing)

---

## 1. Requirements

The interpreter was developed on Ubuntu. These instructions assume Ubuntu or
Debian. Other Linux distributions work if you install the same packages with
their own package manager.

| Component | Version tested | Notes |
|-----------|----------------|-------|
| Ubuntu | 26.04 LTS | |
| opam | 2.5.0 | OCaml package manager |
| OCaml | 5.4.0 | Installed by opam |
| dune | 3.25.0 | Build system, installed by opam |
| Owl | 1.3 | Numerical library used for the complex matrices, installed by opam |
| OpenBLAS / LAPACKE | system packages | Needed by Owl |

## 2. Installation

### Step 1: Install system packages

```bash
sudo apt update
sudo apt install -y opam pkg-config m4 libopenblas-dev liblapacke-dev zlib1g-dev bubblewrap
```

Owl needs `libopenblas-dev`, `liblapacke-dev`, `pkg-config` and `zlib1g-dev`
to compile. opam uses `bubblewrap` to sandbox package builds.

### Step 2: Set up opam and OCaml 5.4.0

```bash
opam init -y            # first time only; creates ~/.opam
opam switch create 5.4.0
eval $(opam env --switch=5.4.0)
```

Building the compiler takes a few minutes.

> **Every new terminal** needs `eval $(opam env)` before `dune` and `ocaml`
> can be found. To make this automatic, run `opam init --shell-setup` once.

### Step 3: Install the OCaml libraries

```bash
opam install -y dune owl
```

### Step 4: Get and build PiQuant

```bash
git clone https://github.com/CatalinT25/PiQuant.git
cd PiQuant
dune build
```

A successful build prints nothing and creates `_build/default/interp.exe`.

## 3. Running the interpreter

### Interactive mode

From the project folder:

```bash
dune exec ./interp.exe
```

A banner appears, followed by the `PiQuant>` prompt. Type or paste a process
and press Enter. Input can span several lines: the interpreter keeps reading
(the prompt changes to `...`) until every `<` has a matching `>`, every `(`
has a matching `)` and every `[` has a matching `]`. To type a long `If` over several lines, wrap it in
parentheses.

Press **Ctrl-D** to quit.

### Running an example file

The interpreter reads from standard input, so you can send it a file:

```bash
dune exec ./interp.exe < examples/01_hadamard_measure.pq
```

To run all the examples from the paper:

```bash
for f in examples/*.pq; do echo "=== $f"; dune exec ./interp.exe < "$f"; done
```

In this mode the input text is not echoed. The `...` continuation prompts still
appear before the output.

### Interpreter commands

| Command | Effect |
|---------|--------|
| `:set <name> <true\|false>` | Set a classical boolean, for use in `If` |
| `:store` | Show all classical booleans |
| `:clear` | Remove all classical booleans |
| `:example1` | Measure the state \|+⟩ (see example 6 below) |
| `:example2` | Apply X to \|1⟩, then measure |
| `:example3` | Apply X to \|+⟩. The state does not change, because X\|+⟩ = \|+⟩ |
| `:example4` | Apply H to \|+⟩, which gives \|0⟩ |
| `:pbit1` | Measure a p-bit with `x(xr)`, which keeps the time (see [p-bits](#6-p-bits-probabilistic-bits)) |
| `:pbit2` | Measure a p-bit with `x{xr}`, which drops the time |
| `:pbit3` | Evaluate `Inp` on two coupled p-bits three times, then `HALT` |
| `:seed <n>` | Seed the random numbers used by p-bit updates, so a run can be repeated |
| `:maxsteps <n>` | Stop every reduction path after `n` steps (default 1000) |

At start-up the store contains `flag = false`.

### Reading the output

```
Process (cumulative prob = 1.00000): (x0<a,0.5+0i 0.5+0i
0.5+0i 0.5+0i
>.0 | x0(x).0)
Branch 0:
Process (cumulative prob = 0.50000): !x0<0>.0
No further reductions.
Branch 1:
Process (cumulative prob = 0.50000): !x0<1>.0
No further reductions.
```

* Each `Process` line is one state in the reduction tree. Matrix entries are
  printed as complex numbers `re+imi`, one matrix row per line.
* A gate application has a single successor, `Branch 0`, with probability 1.
* A measurement splits into `Branch 0` (outcome 0) and `Branch 1` (outcome 1).
  Each branch is weighted by its Born-rule probability, tr(Mρ). Outcomes with
  probability 0 are left out.
* `!x0<0>.0` is the classical broadcast left behind when qubit `x0` collapses
  to 0. Reduction stops when no rule applies.

## 4. Input syntax

The concrete syntax maps to the notation used in the paper as follows.

| Paper | Interpreter input | Meaning |
|-------|-------------------|---------|
| `0` | `0` | Inactive process |
| `x̄⟨y₁, y₂, ρ⟩` | `x0<a, ρ>` | Qubit `x0` with density matrix ρ |
| `x̄₀x̄₁⟨…, ρ⟩` | `x0x1<a, ρ>` | Two-qubit register (ρ is 4×4) |
| `P \| Q` | `P \| Q` | Parallel composition |
| `x(y).P` | `x0(y).P` | Read, which measures qubit `x0`; `y` is bound to the outcome in `P` |
| `H[x].P` | `H[x0].P` | Hadamard gate, likewise `X[…]`, `Y[…]`, `Z[…]` |
| `CNOT[x₀, x₁].P` | `CNOT[x0x1].P` | CNOT; the first qubit is the control |
| `SWAP[x₀, x₁].P` | `SWAP[x0x1].P` | SWAP |
| `if b then P else Q` | `If b then P else Q` or `if b then P else Q` | Classical branch on booleans set with `:set`. Can be nested |
| — | `( P )` | Grouping |

Rules worth knowing:

* **Qubit names** must be letters followed by digits (`x0`, `q12`, `a1`). The
  channel of a multi-qubit register is the names written one after another:
  `x0x1x2`. The position of a name in that list is its wire in the tensor
  product, left to right.
* **The payload name** (`a` in `x0<a, …>`) is a label and does not affect the
  computation.
* **Matrices** go after the comma. Write one row per line, separate entries
  with spaces, and close with `>`. The matrix must be square, 2ⁿ×2ⁿ for n
  qubits. Entries may be real (`0.5`, `-1`) or complex (`1+2i`, `3-4i`).
  Writing the whole matrix on one line does **not** work.
* **Two-qubit gates** take the names written together with no comma:
  `CNOT[x0x1]`. `CNOT[x0,x1]` is rejected.
* **Gate sequences** are chained with `.`, for example
  `CNOT[x0x1].H[x0].x0(x0).x1(x1).0`.
* **`|` binds loosest.** `H[x0].P | Q` means `(H[x0].P) | Q`. Use parentheses
  to group, as in `H[x0].(P | Q)`.

### Conditionals (`If`)

* The keywords are `If` (or `if`), `then` and `else`. Every `If` needs both
  `then` and `else`.
* **Conditions** combine `true`, `false` and variable names with `NOT`, `AND`
  and `OR`, from tightest to loosest binding. They may be written in lower case
  (`not`, `and`, `or`), and parentheses can group them. Example:
  `If d AND NOT (b OR rnd) then … else …`.
* **Variables** are set with `:set name true|false`. An `If` whose condition
  uses a variable that was never set does not reduce.
* **Nesting** works in both branches. An `else` belongs to the nearest `If`
  that does not have an `else` yet, so

  ```
  If a then If b then P else Q else R
  ```

  means `If a then (If b then P else Q) else R`. Chains of the form
  `If a then P else If b then Q else … else Z` need no parentheses.
* **An `If` extends as far right as possible.** `P | If c then Q | R else S`
  means `P | (If c then (Q | R) else S)`. To put something in parallel *after*
  an `If`, wrap the `If` in parentheses: `(If c then Q else S) | P`.
* An `If` can follow a prefix, as in `x0(y).If c then … else …`. It is then
  decided after the measurement of `x0`.

## 5. Examples from the paper

Each example in Section 6.1 of the paper is in the `examples/` folder,
transcribed exactly as typed in the paper's screenshots. All eight were run
with the toolchain listed in [Requirements](#1-requirements). **Each output
matched the paper exactly**, including the floating-point residue
`-2.23711e-17` in example 4.

Example 9 is the BB84 program from §5.10, which uses nested `If`. The paper
has no interpreter session for it; it was checked against the expected
results for all eight inputs (see the walkthrough below).

| File | Paper | Program | Expected result |
|------|-------|---------|-----------------|
| `01_hadamard_measure.pq` | §5.2 | H on \|0⟩, then measure | Two branches: `!x0<0>` and `!x0<1>`, each with p = 0.5 |
| `02_cnot.pq` | §5.3 | CNOT on \|10⟩, measure both | One branch with p = 1: `!x0<1>`, `!x1<1>` (state \|11⟩) |
| `03_swap.pq` | §5.4 | SWAP on \|01⟩, measure both | One branch with p = 1: `!x0<1>`, `!x1<0>` (state \|10⟩) |
| `04_bell_unentangle.pq` | §5.5 | CNOT, then H on \|Φ⁺⟩, measure both | One branch with p = 1: `!x0<0>`, `!x1<0>` (state \|00⟩) |
| `05_z_gate.pq` | §5.6 | Z on \|0⟩ | ρ unchanged: Z\|0⟩ = \|0⟩ |
| `06_measure_plus.pq` | §6.1 | `:example1`: measure \|+⟩ | Two branches: `!a1<0>` and `!a1<1>`, each with p = 0.5 |
| `07_x_then_h.pq` | §6.1 | X, then H on \|0⟩ | ρ = \|−⟩⟨−\| = [[0.5, −0.5], [−0.5, 0.5]] |
| `08_swap_then_cnot.pq` | §6.1 | SWAP, then CNOT on \|01⟩ | ρ = \|11⟩⟨11\| |
| `09_bb84_nested_if.pq` | §5.10 | BB84: Alice encodes bit d in basis b, Bob measures in basis rnd | With d=1, b=0, rnd=0 as set in the file: `!x0<1>` with p = 1 |

### Walkthrough: Bell-state measurement (§5.5)

`examples/04_bell_unentangle.pq` contains:

```
x0x1<m, 0.5 0 0 0.5
0 0 0 0
0 0 0 0
0.5 0 0 0.5
>|CNOT[x0x1].H[x0].x0(x0).x1(x1).0
```

The 4×4 matrix is ρ = |Φ⁺⟩⟨Φ⁺|, where |Φ⁺⟩ = (|00⟩ + |11⟩)/√2. The interpreter:

1. Applies CNOT with `x0` as control: ρ′ = CNOT ρ CNOT†.
2. Applies H to `x0`: ρ″ = (H ⊗ I) ρ′ (H ⊗ I)† = |00⟩⟨00|, up to float rounding.
3. Measures `x0`. Outcome 0 has probability 1, and `x0` is traced out, leaving
   `x1<m, …>`.
4. Measures `x1`. Outcome 0 has probability 1.

The final process is `(!x1<0>.0 | !x0<0>.0)`, as in the paper.

### Walkthrough: BB84 with nested `If` (§5.10)

`examples/09_bb84_nested_if.pq` sets the three classical bits and then runs
the paper's eight-way `if … else if …` chain, written as in the paper with
lower-case keywords:

```
:set d true
:set b false
:set rnd false
(if not d and not b and not rnd then
  x0<a, 1 0
  0 0
  >|x0(x0)
else if not d and not b and rnd then
  x0<a, 1 0
  0 0
  >|H[x0].x0(x0)
...
else
  x0<a, 1 0
  0 0
  >|X[x0].x0(x0)
)
```

Here `d` is Alice's data bit, `b` is her basis, and `rnd` is Bob's basis. To try
other inputs, edit the three `:set` lines. Running all eight combinations
gives:

| d | b | rnd | Bob's result |
|---|---|-----|--------------|
| 0 | 0 | 0 | 0 (p = 1) |
| 0 | 0 | 1 | 0 or 1 (p = 0.5 each) |
| 0 | 1 | 0 | 0 or 1 (p = 0.5 each) |
| 0 | 1 | 1 | 0 (p = 1) |
| 1 | 0 | 0 | 1 (p = 1) |
| 1 | 0 | 1 | 0 or 1 (p = 0.5 each) |
| 1 | 1 | 0 | 0 or 1 (p = 0.5 each) |
| 1 | 1 | 1 | 1 (p = 1) |

When the bases match (b = rnd), Bob reads Alice's bit with certainty. When they
differ, he gets a random bit. This is the behaviour BB84 relies on.

### Try it yourself

Paste this at the prompt to measure a qubit in the Hadamard basis (§5.1)
starting from |1⟩:

```
x0<a, 0 0
0 1
>| H[x0].x0(x).0
```

The result is two branches with p = 0.5 each.

Classical control with `If`:

```
:set flag true
If flag then x0<a, 1 0
0 0
>|X[x0].0 else x0<a, 1 0
0 0
>|H[x0].0
```

A nested `If` in the `then` branch, wrapped in parentheses so it can span
several lines:

```
:set a true
:set b false
(If a then
   If b then 0 else x0<a, 1 0
   0 0
   >|X[x0].0
 else 0)
```

Since `a` is true and `b` is false, the inner `else` runs, and the result is
`x0` in state |1⟩.

## 6. p-bits (probabilistic bits)

A p-bit is a classical bit that flips at random. Its bias depends on the other
p-bits it is coupled to. PiQuant represents a p-bit as a process that holds its
current value and the time at which it took that value.

### Syntax

| Form | Meaning |
|------|---------|
| `x[m,t]` | p-bit `x` with value `m` (the integer `-1` or `1`) at integer time `t` |
| `x(xr).P` | Measure p-bit `x` and broadcast its value **and time** on channel `xr` |
| `x{xr}.P` | Measure p-bit `x` and broadcast its value only |
| `Inp[h, j, x1, …, xn].P` | Update p-bits `x1 … xn` together. `h` is the bias vector, `j` the coupling matrix |
| `HALT(k)` | Written right after an `Inp`. Stops that `Inp` after `k` evaluations |

`h` is written `[h1, …, hn]`. `j` is written row by row as
`[[j11, …, j1n], …, [jn1, …, jnn]]`. The entries are real numbers. For
example:

```
x1[1,0] | x2[-1,0] | Inp[[0.5, -0.5], [[0, 1], [1, 0]], x1, x2].HALT(3).0
```

### Rules

* **Measurement, keeping the time.** `x[m,t] | x(xr).P` → `!xr[m,t] | P`
* **Measurement, dropping the time.** `x[m,t] | x{xr}.P` → `!xr[m] | P`

  In both cases the p-bit is used up, and `xr` names the channel of the
  broadcast. `xr` is not a variable bound in `P`.
* **Interaction (one evaluation of `Inp`).**
  `x1[m1,t1] | … | xn[mn,t1] | Inp[h, j, x1, …, xn].P` →
  `x1[m1',t1+1] | … | xn[mn',t1+1] | Inp[h, j, x1, …, xn].P`, where

  ```
  m_i' = sgn( tanh(I_i(t1)) − r )
  I_i(t1) = h_i + Σ_{l ≠ i} j_il · m_l
  ```

  `r` is drawn uniformly from (−1, 1), separately for every p-bit at every
  evaluation. So `m_i'` is 1 with probability (1 + tanh I_i) / 2. Every
  `I_i(t1)` uses the values at time `t1`: all p-bits update at once. The
  diagonal of `j` is not used. `sgn` returns the integer −1 or 1. Its argument
  is 0 with probability 0, and that case gives 1.

  `Inp` fires only when each of `x1 … xn` is present exactly once and all are
  at the same time `t1`.
* **`HALT(k)`.** Each evaluation lowers the count by one, so every step shows
  in the output:

  ```
  Inp[…].HALT(k).P   →  (updated p-bits) | Inp[…].HALT(k-1).P     for k ≥ 2
  Inp[…].HALT(1).P   →  (updated p-bits) | P
  Inp[…].HALT(0).P   →  P
  ```

  After `k` evaluations the p-bits are at time `t1 + k`, the `Inp` is gone,
  and `P` runs.

### How the interpreter runs p-bits

* **One sampled path.** For a qubit measurement the interpreter follows every
  outcome. For a p-bit update it draws `r` and follows only that outcome, shown
  as a single branch with probability 1. Use `:seed <n>` to repeat a run
  exactly.
* **`Inp` before measurement.** If an `Inp` can be evaluated, it goes before
  any p-bit measurement. A measurement in parallel with a network that has a
  `HALT` therefore reads the values after the last evaluation. To measure at a
  set point, put the measurement after `HALT(k)`, as in
  `Inp[…].HALT(k).(x1(r1).0 | x2{r2}.0)`.
* **`Inp` without `HALT`.** It can be evaluated forever. The interpreter stops
  each path after `:maxsteps` reductions (1000 by default) and prints a
  message.
* **Reserved names.** A p-bit cannot be called `H`, `X`, `Y`, `Z`, `CNOT`,
  `SWAP`, `Inp` or `HALT`, because those names start other forms.

### Examples

| File | Program | Result |
|------|---------|--------|
| `10_pbit_measure.pq` | `x[1,3] \| x(xr).0 \| y[-1,5] \| y{yr}.0` | `!xr[1,3]` and `!yr[-1]` |
| `11_pbit_network_halt.pq` | Three coupled p-bits. `Inp` is evaluated 4 times, then the p-bits are measured | Seeded with `:seed 42`: `!r1[1,4]`, `!r2[-1,4]`, `!r3[1]` |

## 7. Known limitations

Section 6.2 of the paper lists these limitations:

* `If` can only test booleans set with `:set`. It cannot test the result of a
  measurement, so circuits such as teleportation cannot be written.
* Two-qubit gates accept only the `CNOT[x0x1]` form.
* The density matrix grows as 4ⁿ, so large registers use a lot of memory.

The paper also lists nested `If` as unsupported. Nested `If` has since been
implemented (see [Conditionals](#conditionals-if)).

Testing found these further issues in the current code:

* `R_k` and controlled-`R_k` (used by the QFT in §5.8) are in the paper's
  semantics but not in the interpreter.
* An `If` on a variable that was never set does nothing and gives no error
  message.
* A process cannot follow an `If` with `.`: `(If … ).P` is rejected. Put `P`
  inside both branches, or in parallel.

## 8. Repository layout

| File | Purpose |
|------|---------|
| `pi3.ml` | Core: process syntax tree, gates, density-matrix operations, measurement, reduction rules, parser, built-in examples |
| `interp.ml` | The interactive interpreter (`interp.exe`) |
| `dune`, `dune-project` | Build configuration |
| `examples/` | The examples from Section 6.1 of the paper, the BB84 program from §5.10, and two p-bit examples, one file each |
| `repl.ml` | Older alternative REPL. It is not built and no longer compiles against `pi3.ml` |
| `pi3_bkup` | Older backup of the core module. It is not built |

## 9. Citing

```bibtex
@misc{toma2026piquant,
  title         = {PiQuant: Modeling Quantum Computing with $\pi$-calculus},
  author        = {Toma, Catalin and Oriol, Manuel},
  year          = {2026},
  eprint        = {2609.13156},
  archivePrefix = {arXiv},
  primaryClass  = {cs.PL},
  url           = {https://arxiv.org/abs/2609.13156}
}
```
