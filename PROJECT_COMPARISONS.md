# Comparison of the Zombie-Ant GA with the projects in `projects/`

Schwefel f(8), \(n = 30\). Every figure in this note was produced under Docker image `gnuoctave/octave:latest` (GNU Octave 11.3.0).

This document is the record of that experiment: what each project is, how the comparison was made fair, what the charts show, and how the Zombie-Ant Genetic Algorithm stands against each competitor.

---

## 1. Purpose

The home project is a real-coded Genetic Algorithm whose mutation and elimination operator is modelled on ants infected by *Ophiocordyceps unilateralis*. Its design goal is a high balance between **divergence** (keep several Schwefel basins alive) and **convergence** (refine the true basin to many digits).

Five published MATLAB metaheuristics were supplied in `projects/`. The question answered here is not “which paper is newer”, but:

> On the same Schwefel instance, with the same evaluation budget, which method actually finds \(f^\star\), and how do the convergence charts differ from the Zombie-Ant GA?

---

## 2. The test problem

\[
f(\mathbf{x}) = \sum_{i=1}^{n} -x_i \sin\bigl(\sqrt{|x_i|}\bigr),
\qquad n = 30,\quad x_i \in [-500, 500].
\]

Global minimum:

\[
f^\star = -418.982887272434 \times 30 = -12569.48661817,
\qquad x_i^\star = 420.968746.
\]

Schwefel is deceptive. In every coordinate the best valley sits far from the second-best valley. A method that converges early keeps wrong genes; ordinary small mutations cannot jump 723 units to repair them. Each unrepaired gene costs about \(118\) in \(f\). That is why the gene plots later in this note matter as much as the fitness tables: they show *where* a method stopped, not only *how low* the number is.

A run is called **successful** when the final gap \(f_{\text{best}} - f^\star\) is below \(10^{-4}\). A second, stricter mark is \(10^{-8}\), which only a method that has entered the true basin *and* refined it can reach.

---

## 3. Experimental protocol

Best practice for stochastic optimisers is to compare **effort**, not iteration counters, and to repeat every method on the same seeds.

| Item | Setting | Why |
|---|---|---|
| Problem | Schwefel f(8), \(n=30\), box \([-500,500]^{30}\) | Same instance as the Zombie-Ant GA |
| Budget | \(72\,000\) objective evaluations per run | Default budget of the Zombie-Ant GA (\(120 \times 600\)) |
| Repeats | 30 independent runs, seeds \(1,\ldots,30\) | Enough to report median, worst case and a paired test |
| Population | Each competitor keeps its published size | The algorithm is tested as written; only the budget is equalised |
| Stopping | Evaluation counter, not `MaxIt` | CCO, THRO, TTAO, FTO and OOA spend different numbers of evaluations per iteration |
| Bounds | Every evaluated point is projected onto the box | FTO’s published bound repair can leave the box; an infeasible point must not score |
| Runtime | Octave 11.3 inside `gnuoctave/octave:latest` | Required execution environment |
| Plots | Gap versus **function evaluations** | Iteration plots would favour the method that evaluates more often |

Published defaults that were kept:

| Method | Population used | Source of that size |
|---|---|---|
| Zombie-Ant GA | 120 ants | `ga_zombie_ants.m` |
| CCO | 50 catfish | `Main.m` of the CCO project |
| THRO | 30 horses (15 + 15) | `main.m` of the THRO project |
| TTAO | 60 agents | `main.m` of the TTAO project |
| FTO | 30 solutions | `main.m` of the FTO project |
| OOA | 30 octopuses | `runsCEC2017_Main.m` |

Two protocol notes that affect interpretation:

1. **CCO’s own `FunRange.m` sets \(n = 50\)** for the classical suite. Running CCO at 50 dimensions against a 30-dimensional Zombie-Ant GA would not be a comparison. CCO was therefore run at \(n = 30\), with the same Schwefel box.
2. **OOA’s driver expects `cec17_func`**, which is not in the project folder. OOA was therefore called on Schwefel through the same counted objective used for the other competitors.

Octave compatibility, without changing the search logic:

- The image has no `statistics` or `image` package, so small stand-ins were provided for `normrnd`, `random` and `padarray` (`octave_compat/`).
- CCO’s core file is named `CCO_code.m` while the function is named `CCO`; Octave was asked to run `CCO_code`.
- THRO’s function was missing its closing `end`; that terminator was restored so the file is a complete function.

The driver is `compare_all_projects.m`. Numeric tables are in `results/projects/summary.csv` and `results/projects/pairwise_vs_zombie.csv`.

Reproduce with:

```bash
docker run --rm -v "$PWD":/work -w /work gnuoctave/octave:latest \
  octave --no-gui --quiet --eval "compare_all_projects"
```

---

## 4. What each project actually does

### 4.1 Zombie-Ant GA (reference)

A steady-state GA: tournament selection, bounded SBX crossover, crowding / replace-the-worst duel. Classical polynomial mutation is replaced by the zombie-fungus operator:

1. a fixed share of the colony is infected;
2. early in an infection the ant jumps far along one coordinate (divergence);
3. later it takes small improving steps (convergence);
4. at the death grip, spores refine the cadaver;
5. an ant that found nothing better is replaced by a newborn, with a few random genes while the colony is still exploring.

A PI controller watches colony diversity and moves the explore / exploit weight so that diversity follows a planned decay (45 % of the budget) and then the remaining budget refines the answer. The local step obeys a 1/5 success rule, which is what lets the last digits of \(f^\star\) appear.

### 4.2 Cuckoo Catfish Optimizer (CCO, 2025)

Nature-inspired swarm. Each iteration every catfish builds a trial with one of many rules: attraction to the best, Lévy flight, differential steps, spiral / trigonometric moves, or a death-and-rebirth rule. Bound handling mixes random reinitialisation and clipping. There is no explicit diversity schedule and no coordinate-wise repair aimed at Schwefel’s distant second valley. In the charts CCO is the only competitor that regularly *enters* the true basin.

### 4.3 Tianji’s Horse Racing Optimization (THRO, 2025)

Two populations (Tianji and the King) race. Horses are sorted by fitness and updated by one of five pairing scenarios, then by a second training loop that mixes Lévy differences with a pull toward the current fastest horse. Exploration is carried by Lévy noise and by periodic reshuffling of the two stables. Nothing in the published loop searches one coordinate at a time, which is the move Schwefel needs in order to repair a single wrong gene.

### 4.4 Triangulation Topology Aggregation Optimizer (TTAO, 2024)

A mathematics-based method. The population is cut into triples. Each triple is expanded into a triangle whose side length shrinks as \(9\exp(-t/T)\), then a generic aggregation and a local aggregation are applied. There is no greedy acceptance of a whole new population of size \(N\); only the best third survives as the next seeds. On Schwefel the shrinking triangle quickly becomes a local device, so a gene that started in the wrong valley tends to stay there.

### 4.5 Fourier Transform Optimizer (FTO, 2026)

Each candidate is transformed with an FFT, mixed in the frequency domain, Lévy-perturbed, low-pass filtered, mapped back with an inverse FFT, then refined by orthogonal learning and a RUN / Runge–Kutta search. The published code prints a banner every call and, more importantly, its damped reflection does **not** keep iterates inside \([-500,500]\). Without the projection used in this study, FTO reports absurd fitness values (\(10^{60}\) and beyond) on infeasible points. Even after projection, the frequency-domain mixing is a poor match to Schwefel, whose coordinates are independent: smoothing a Fourier reconstruction mixes coordinates that should be repaired separately.

### 4.6 Octopus Optimization Algorithm (OOA, 2025)

A PSO-like swimmer: velocity with fluid damping, three behavioural modes (scan, recoil from a predator, attack prey), plus a mating phase with three arm strategies. Personal and global bests pull the swarm. On Schwefel that pull is dangerous: once the swarm agrees on a poor valley, mating and the global best reinforce it. The driver shipped with the project is a CEC 2017 harness and cannot be run as-is, because `cec17_func` is missing.

---

## 5. Overall charts

### 5.1 Median convergence

![Median convergence of all six methods](results/projects/all_median_convergence.png)

**How to read it.** The vertical axis is the median gap to \(f^\star\) on a log scale. A curve that stays near \(10^{3}\)–\(10^{4}\) has not solved Schwefel. A curve that keeps falling after \(40\,000\) evaluations is still refining.

**What it shows.**

- THRO, TTAO, FTO and OOA improve a little at the start and then flatten. After \(72\,000\) evaluations their median gaps are still thousands.
- CCO drops quickly in the first \(10\,000\) evaluations — faster than the Zombie-Ant GA — and continues to improve. Its median ends near \(10^{-5}\).
- The Zombie-Ant GA is slower at the beginning, because the diversity plan spends the first 45 % of the budget exploring. After about \(40\,000\) evaluations it overtakes CCO and keeps falling, finishing near \(10^{-10}\).

That crossover is the practical meaning of “balance”. CCO exploits early. The Zombie-Ant GA spends budget on remaining in the right basins, then uses the adaptive spore radius to finish the job.

### 5.2 Final gap of every run

![Final gap of 30 runs](results/projects/final_gap_by_algorithm.png)

Each dot is one seed; the bar is the median.

- Zombie-Ant GA: all 30 dots sit between \(10^{-11}\) and \(10^{-9}\).
- CCO: all 30 dots sit between about \(10^{-6}\) and \(10^{-3}\). The method is in the right region, with a spread of leftover error.
- THRO, TTAO, FTO, OOA: every dot is above \(10^{3}\). There is no seed on which these four methods become competitive.

### 5.3 Reliability and wall time

![Success rate and runtime](results/projects/success_and_runtime.png)

Success here is gap \(< 10^{-4}\). Runtime is Octave wall time for the **same** \(72\,000\) evaluations, so it measures interpreter cost, not search quality.

| Method | Success (gap \(< 10^{-4}\)) | Success (gap \(< 10^{-8}\)) | Mean time |
|---|---:|---:|---:|
| Zombie-Ant GA | **100 %** | **100 %** | **1.65 s** |
| CCO | 83 % | 0 % | 7.16 s |
| THRO | 0 % | 0 % | 24.86 s |
| TTAO | 0 % | 0 % | 2.94 s |
| FTO | 0 % | 0 % | 32.49 s |
| OOA | 0 % | 0 % | 22.83 s |

TTAO is the second-fastest code and one of the weakest searchers: cheap iterations are not useful if they never repair a wrong gene. FTO is the most expensive, largely because orthogonal learning evaluates an entire design table at every call.

### 5.4 Where the genes stopped (seed 42)

![Best genes of seed 42](results/projects/seed42_best_genes.png)

The dashed line is \(x_i^\star = 420.97\).

- **Zombie-Ant GA** and **CCO**: every bar lies on the dashed line. Both found the true basin; the later tables show that only the Zombie-Ant GA then refined it.
- **THRO**: a mixture of the true valley, the second valley near \(-302\), and other local wells.
- **TTAO**: most genes never reach \(420.97\).
- **FTO**: many genes sit on the lower bound \(-500\).
- **OOA**: almost the whole vector collapsed to \(-500\). That is premature convergence to a boundary local minimum, exactly the failure mode Schwefel is used to expose.

Mean number of genes more than 50 units away from \(x_i^\star\), over 30 runs:

| Method | Mean wrong genes |
|---|---:|
| Zombie-Ant GA | 0.00 |
| CCO | 0.00 |
| THRO | 16.33 |
| TTAO | 20.17 |
| FTO | 24.40 |
| OOA | 29.43 |

---

## 6. Numerical summary

30 runs, \(72\,000\) evaluations, seeds \(1\)–\(30\). Lower \(f_{\text{best}}\) is better. Gap is \(f_{\text{best}} - f^\star\).

| Method | Best | Median | Mean | Worst | Std | Median gap | Worst gap |
|---|---:|---:|---:|---:|---:|---:|---:|
| **Zombie-Ant GA** | −12569.486618 | −12569.486618 | −12569.486618 | −12569.486618 | \(1.0 \times 10^{-10}\) | **\(7.19 \times 10^{-11}\)** | **\(5.62 \times 10^{-10}\)** |
| CCO | −12569.486618 | −12569.486607 | −12569.486462 | −12569.482997 | \(6.6 \times 10^{-4}\) | \(1.09 \times 10^{-5}\) | \(3.62 \times 10^{-3}\) |
| THRO | −8827.847 | −8463.737 | −8412.677 | −7824.929 | 293.20 | \(4.11 \times 10^{3}\) | \(4.74 \times 10^{3}\) |
| TTAO | −8872.040 | −7979.365 | −7981.269 | −7312.946 | 384.02 | \(4.59 \times 10^{3}\) | \(5.26 \times 10^{3}\) |
| FTO | −7414.515 | −6848.445 | −6920.459 | −6579.462 | 237.49 | \(5.72 \times 10^{3}\) | \(5.99 \times 10^{3}\) |
| OOA | −6709.797 | −5535.336 | −5587.655 | −5417.675 | 253.07 | \(7.03 \times 10^{3}\) | \(7.15 \times 10^{3}\) |

Paired Wilcoxon signed-rank test on the final gap, same seeds: **Zombie-Ant GA beat every competitor on 30 of 30 runs**. The two-sided normal approximation gives \(p \approx 1.73 \times 10^{-6}\) in every pair, which is the value obtained when every paired difference has the same sign.

Ranking by median gap, best first:

1. Zombie-Ant GA  
2. CCO  
3. THRO  
4. TTAO  
5. FTO  
6. OOA  

---

## 7. Pairwise comparisons with the Zombie-Ant GA

Each figure has the same layout. Left: all 30 convergence curves, competitor in colour, Zombie-Ant GA in blue. Right: final gap of each seed.

### 7.1 Versus Cuckoo Catfish Optimizer

![Zombie-Ant GA versus CCO](results/projects/vs_cco.png)

**Chart reading.** CCO’s orange curves fall first. Several of them stall between \(10^{-2}\) and \(10^{0}\). The blue curves start higher, cross the orange band near \(40\,000\) evaluations, and finish around \(10^{-10}\). On the right-hand plot every CCO seed is worse than every Zombie-Ant seed: the two clouds do not overlap.

**Numbers.**

| | Zombie-Ant GA | CCO |
|---|---:|---:|
| Median gap | \(7.19 \times 10^{-11}\) | \(1.09 \times 10^{-5}\) |
| Worst gap | \(5.62 \times 10^{-10}\) | \(3.62 \times 10^{-3}\) |
| Success \(< 10^{-4}\) | 100 % | 83 % |
| Success \(< 10^{-8}\) | 100 % | 0 % |
| Mean wrong genes | 0 | 0 |

**Description.** CCO is the only serious competitor. It solves the *combinatorial* part of Schwefel: it puts every coordinate in the true valley. It does not solve the *numerical* part as well. Its local moves are not controlled by a success-rule radius, so the last five to eight digits do not appear, and 5 of 30 runs miss the \(10^{-4}\) mark. The Zombie-Ant GA is slower to commit, then more accurate and more reliable. Median gap ratio: CCO is about \(1.5 \times 10^{5}\) times farther from \(f^\star\).

**Verdict.** CCO finds the right basin; the Zombie-Ant GA finds the right basin *and* finishes the optimum.

### 7.2 Versus Tianji’s Horse Racing Optimization

![Zombie-Ant GA versus THRO](results/projects/vs_thro.png)

**Chart reading.** The green THRO curves flatten almost immediately, around a gap of \(4 \times 10^{3}\). The blue curves keep descending through ten orders of magnitude. On the right, THRO’s final gaps form a tight band near \(4 \times 10^{3}\) on every seed; the Zombie-Ant gaps sit near \(10^{-10}\).

**Numbers.** THRO median \(f_{\text{best}} = -8463.74\), mean 16.3 wrong genes, success 0 %. Best THRO run still ends at \(-8827.85\), thousands above \(f^\star\).

**Description.** THRO’s racing metaphor produces a competent search on easy unimodal functions, but Schwefel punishes methods that move all coordinates together. A Lévy step that changes many genes at once rarely repairs one gene stuck at \(-302\) while leaving the others untouched. After the swarm has ranked itself, later training pulls horses toward the current fastest horse, which locks the wrong valleys in. The Zombie-Ant operator *does* change one coordinate at a time, and the crowding replacement keeps several valleys alive long enough for that repair to happen.

**Verdict.** THRO does not solve this Schwefel instance under the common budget. The Zombie-Ant GA does, on every seed.

### 7.3 Versus Triangulation Topology Aggregation Optimizer

![Zombie-Ant GA versus TTAO](results/projects/vs_ttao.png)

**Chart reading.** TTAO’s purple curves are almost flat after a short initial drop. The final-gap panel is the same picture as THRO, shifted slightly higher (median gap \(4.59 \times 10^{3}\)).

**Numbers.** Best TTAO run \(-8872.04\), worst \(-7312.95\), standard deviation 384 — the largest spread of the six methods. Mean wrong genes 20.2. Success 0 %. Mean time 2.94 s.

**Description.** TTAO is inexpensive and deterministic in structure: triangles, aggregation, keep the best third. That structure contracts. The side length \(9\exp(-t/T)\) is already small long before a Schwefel gene can jump from \(-302\) to \(421\). Keeping only \(N/3\) seeds each generation also throws away diversity that a deceptive function needs. The Zombie-Ant GA keeps 120 ants, infects 20 % of them as long-range scouts, and only then shrinks the local radius.

**Verdict.** TTAO is fast and unsuccessful here. Speed without basin repair does not help on Schwefel.

### 7.4 Versus Fourier Transform Optimizer

![Zombie-Ant GA versus FTO](results/projects/vs_fto.png)

**Chart reading.** FTO’s yellow curves are the second-highest of the set and almost perfectly flat. Final gaps lie between \(5.4 \times 10^{3}\) and \(6.0 \times 10^{3}\) on every seed.

**Numbers.** Median \(f_{\text{best}} = -6848.45\), mean wrong genes 24.4, success 0 %, mean time 32.5 s — the slowest method, and one of the least accurate.

**Description.** Two independent problems show up.

1. **Implementation.** The published bound repair can emit points far outside \([-500,500]\). Those points must not be scored. This study projects every trial onto the box before calling Schwefel.
2. **Representation.** An FFT treats the 30 coordinates as a time series. Schwefel’s coordinates do not interact. Low-pass filtering and a width-3 smoother mix neighbouring genes, which is the opposite of the move that repairs one wrong valley.

Orthogonal learning is evaluation-hungry, which is why FTO burns the budget with little descent on the chart. The Zombie-Ant GA spends evaluations on candidate ants and spores, not on reconstructing a spectrum.

**Verdict.** After a fair feasible scoring, FTO does not approach \(f^\star\). The Zombie-Ant GA remains several thousand units better, and many orders of magnitude more accurate once both methods are compared on the true basin — which FTO never enters.

### 7.5 Versus Octopus Optimization Algorithm

![Zombie-Ant GA versus OOA](results/projects/vs_ooa.png)

**Chart reading.** OOA’s cyan curves are the flattest and the highest. The median gap stays near \(7 \times 10^{3}\) for almost the whole budget. Seed-to-seed variation is small: the method fails in the same way every time.

**Numbers.** Median \(f_{\text{best}} = -5535.34\), worst gap \(7.15 \times 10^{3}\), mean wrong genes **29.4 of 30**, success 0 %.

**Description.** OOA is built around attraction to personal and global bests, then a mating step that replaces weak octopuses. On Schwefel the first swarm that lands near the lower bound becomes the global best, and the rest of the population is pulled toward it. The seed-42 gene plot is almost a solid block at \(-500\). Velocity limits of \(0.1 \times\) the range (\(100\) units) are also too small to jump from \(-500\) to \(421\) in one accepted move once the swarm has settled. The Zombie-Ant far-wandering step *is* allowed to replace one coordinate by a uniform draw on \([-500,500]\), which is exactly the jump OOA does not make.

**Verdict.** OOA is the weakest of the five projects on this problem. The comparison is not close on any seed.

---

## 8. What the charts say, taken together

Three different failure modes appear, and they should not be mixed up.

| Failure mode | Methods | Chart signature | Gene signature |
|---|---|---|---|
| Right basin, unfinished refinement | CCO | Gap falls below \(10^{-4}\) on most runs, never to \(10^{-8}\) | All genes near \(421\) |
| Mixed valleys, search stalled | THRO, TTAO, FTO | Gap stuck at \(10^{3}\) | Some genes at \(421\), many elsewhere |
| Collapse to a bound | OOA | Gap stuck near \(7 \times 10^{3}\), tiny variance | Almost every gene at \(-500\) |

The Zombie-Ant GA is the only method that is absent from all three rows: zero wrong genes, 100 % of runs below \(10^{-8}\), worst gap \(5.62 \times 10^{-10}\).

The CCO comparison is the one a reader should study. A method can look stronger on the left of a convergence plot and still lose. Early descent is not the same as solving Schwefel. The Zombie-Ant diversity plan deliberately postpones that descent; the payoff is the last half of the budget, where the spore radius shrinks and the blue curve walks down to \(10^{-10}\).

---

## 9. Limits of this study

- Only Schwefel f(8) at \(n = 30\) was measured. The ranking is not a claim about CEC 2017, constrained engineering problems, or other dimensions.
- Competitors were given their published population sizes, not a retuned size. A retune might help CCO’s leftover error; it is unlikely to close a gap of several thousand for THRO, TTAO, FTO or OOA, because those methods are leaving genes in the wrong valley.
- FTO and OOA needed a feasible objective wrapper (and, for OOA, a Schwefel handle) before they could be run at all. That is part of the analysis of those codebases, not a change of their update rules.
- Wall time is Octave time. It is reported because the assignment required Octave, not because it is a portable performance ranking.
- Wilcoxon \(p\)-values use a normal approximation; with 30 unanimous paired wins the qualitative conclusion does not depend on that approximation.

---

## 10. Files produced

| Path | Content |
|---|---|
| `PROJECT_COMPARISONS.md` | This report |
| `compare_all_projects.m` | Octave driver |
| `benchmark/` | Counted Schwefel objective, budget stop, path isolation |
| `octave_compat/` | `normrnd`, `random`, `padarray` stand-ins for the Octave image |
| `results/projects/all_median_convergence.png` | All six median curves |
| `results/projects/final_gap_by_algorithm.png` | Final gap of every run |
| `results/projects/success_and_runtime.png` | Success rate and wall time |
| `results/projects/seed42_best_genes.png` | Gene values of the seed-42 solutions |
| `results/projects/vs_cco.png` | Pairwise chart, CCO |
| `results/projects/vs_thro.png` | Pairwise chart, THRO |
| `results/projects/vs_ttao.png` | Pairwise chart, TTAO |
| `results/projects/vs_fto.png` | Pairwise chart, FTO |
| `results/projects/vs_ooa.png` | Pairwise chart, OOA |
| `results/projects/summary.csv` | Full numeric table |
| `results/projects/pairwise_vs_zombie.csv` | Paired wins and Wilcoxon \(p\) |
| `results/projects/project_comparison.mat` | Raw Octave results |

---

## 11. Conclusion

Under a common Schwefel protocol — \(n = 30\), \(72\,000\) evaluations, 30 seeds, GNU Octave in Docker — the Zombie-Ant GA is first on every accuracy and reliability measure.

- Against **CCO**, the only competitor that finds the true basin, the Zombie-Ant GA is more accurate on 30/30 seeds (median gap \(7.2 \times 10^{-11}\) versus \(1.1 \times 10^{-5}\)) and never misses \(10^{-8}\).
- Against **THRO**, **TTAO**, **FTO** and **OOA**, the gap is qualitative: those charts never leave the \(10^{3}\) band, and the gene plots show unrepaired coordinates. The Zombie-Ant GA reaches \(f^\star\) on every run.

The charts therefore support the design claim of the home project: on Schwefel, a controlled balance between divergence and convergence, plus a mutation operator that can both jump a whole valley and then shrink its step, solves the instance that the five supplied metaheuristics do not.
