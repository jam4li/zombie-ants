# Zombie-Ant Genetic Algorithm (MATLAB)

A real-coded Genetic Algorithm for **Schwefel f(8)** in which the behaviour of ants infected by the fungus ***Ophiocordyceps unilateralis*** is the GA's **new mutation operator** and its **process for eliminating unsuitable ants**.

## Primary goal

**Highest balance / tradeoff between Convergence and Divergence.**

| Pole | Meaning | Mechanisms |
|---|---|---|
| **Divergence** | Explore, keep the colony spread out | Far wandering of zombie ants, crowding replacement, random genes in newborn ants |
| **Convergence** | Exploit, refine the best region | Local search before the death grip, spore release, replace-the-worst |

## Objective

\[
f(\mathbf{x}) = \sum_{i=1}^{n} -x_i \sin\bigl(\sqrt{|x_i|}\bigr), \qquad n = 30, \quad x_i \in [-500, 500]
\]

Global optimum: \(f^\star = -418.982887 \times 30 = -12569.486618\) at \(x_i^\star = 420.968746\).

### Why a plain GA gives very incorrect answers here

In every dimension the best valley (\(x_i = 420.97\)) is far from the second-best valley (\(x_i = -302.52\)), and the two differ by 118.4 in \(f\). A plain GA loses diversity early, so some genes settle in a wrong valley. Ordinary mutation makes small steps and cannot carry a gene across 723 units, so each wrong gene stays and costs about 118. The answer ends up hundreds away from \(f^\star\).

## The algorithm

One generation is one day in the colony:

1. **`balance_controller`** measures colony diversity, compares it with the planned diversity and outputs an `explore` weight (`exploit = 1 - explore`).
2. **Genetic algorithm on the healthy ants**: tournament selection, SBX crossover, replacement. Each child meets 20 random healthy ants. It competes with the *worst* one with probability `exploit^3`, otherwise with the *most similar* one (crowding, keeps the niches). It enters only if it is better and not a duplicate.
3. **`zombie_fungus_operator`** advances every infected ant by one day.

### Biology → operator

| Natural behaviour | In the algorithm | Role |
|---|---|---|
| Spores infect foraging ants | 20 % of the colony is always infected; the hosts are healthy ants drawn at random | Sets who is mutated |
| The zombie leaves the nest | For the first `explore` share of its life the ant jumps to a random position along one coordinate | **Divergence** |
| It looks for the right temperature and humidity | For the rest of its life it takes small steps around its position; a move is kept only if the place is better | **Convergence** |
| Death grip on the leaf vein after 4–10 days | The life span is drawn from 4..10 generations; then the ant stops | Episode length |
| The fungus grows from the head and releases spores | 4 spores land close to the cadaver; the best one becomes the next host there | **Convergence** |
| An unsuitable place lets the fungus fail | An ant that found nothing better during its whole episode is removed and replaced by a newborn bred from two nest-mates, with a few random genes while exploring | **Elimination** |

The spore radius (also the step of the local search) adapts with the 1/5 success rule: it grows when spores land on better places and shrinks when they do not. This is what lets the colony refine the optimum to many digits.

### How the balance is controlled

The controller is a feedback loop, evaluated every generation:

1. **Measure** diversity: mean absolute deviation of the ants from the per-gene median, scaled so that a uniformly random colony gives 1 and a collapsed colony gives 0.
2. **Plan** a target diversity that falls linearly from 1 to 0 over the first 45 % of the evaluation budget (divergence phase) and stays 0 afterwards (convergence phase).
3. **Correct**. In the divergence phase a PI rule acts on the error `e = target - diversity`:

   ```
   integral = clamp(integral + Ki * e)      % Ki = 0.2
   explore  = clamp(integral + Kp * e)      % Kp = 2, limits [0.3, 1]
   ```

   A colony that converges too early raises `explore`; one that is still too scattered lowers it. The integral term removes the steady error a proportional rule leaves, and clamping it prevents wind-up. In the convergence phase `explore` is held at its lower limit 0.3, so the remaining budget goes to refining the answer while a few far moves remain to repair a gene left in a wrong valley.
4. **Act**: `explore` sets the operator knobs.

| Knob | `explore` → 1 | `explore` → 0 |
|---|---|---|
| Replacement rival | most similar ant | worst ant |
| Zombie life | all far wandering | mostly local search |
| Random genes in a newborn | 10 % | 0 % |

Diversity reacts to the share of replace-the-worst duels on a logarithmic scale: 1 % of them is already enough to collapse the colony. That share is therefore `exploit^3`, which spreads the effect over the whole `explore` range and gives the controller a usable handle.

Tournament size, SBX index and the number of spores are constants. Tying them to `explore` had no measurable effect or slowed the final refinement.

## Results

Measured with GNU Octave 11.3: 120 ants, 72 000 evaluations per run.

### Accuracy (`compare_ga_variants.m`, seeds 1–30)

| \(f_\text{best}\) | Plain GA | Zombie-Ant GA |
|---|---|---|
| Best | -12569.486617 | -12569.486618 |
| Median | -12569.486612 | -12569.486618 |
| Mean | -12506.319497 | -12569.486618 |
| Worst | -12214.171583 | -12569.486618 |
| Std | 97.04 | 0.000000 |
| Median gap to \(f^\star\) | 6.1e-06 | 7.2e-11 |
| Worst gap to \(f^\star\) | 3.6e+02 | 5.6e-10 |
| Runs with gap < 1e-4 | 63 % | 100 % |

The plain GA is the same engine, including the balance controller, with the zombie-fungus operator replaced by polynomial mutation. About a third of its runs still end short of the optimum, the worst with three genes in a wrong valley. The code this project started from reached the optimum in none of 30 runs (median \(f_\text{best}\) = -12450.58).

A further 200 runs of the Zombie-Ant GA with other seeds all ended below 1e-8 (worst gap 7.2e-10).

### Balance (`balance_ablation.m`, seeds 1–20)

The balance is scored on both sides at once: mean colony diversity over the run (divergence) and the worst final error of all runs (convergence). A setting counts as solved when every run ends below 1e-8. The controller is compared with constant `explore` weights (`opts.fixedExplore`).

| Setting | Median error | Worst error | Runs below 1e-8 | Mean diversity |
|---|---|---|---|---|
| Controller off, `explore` = 0.3 | 9.1e-12 | 1.8e-11 | 100 % | 0.085 |
| Controller off, `explore` = 0.5 | 9.1e-12 | 1.8e-11 | 100 % | 0.112 |
| Controller off, `explore` = 0.6 | 9.1e-11 | 4.0e-10 | 100 % | 0.133 |
| Controller off, `explore` = 0.7 | 6.0e-08 | 5.8e-07 | 10 % | 0.169 |
| Controller off, `explore` = 0.8 | 3.1e-04 | 9.5e-04 | 0 % | 0.263 |
| Controller off, `explore` = 0.9 | 6.1e-02 | 1.3e-01 | 0 % | 0.409 |
| Controller off, `explore` = 1.0 | 1.9e-01 | 7.0e-01 | 0 % | 0.488 |
| Controller on, plan 35 % | 9.1e-12 | 2.0e-11 | 100 % | 0.180 |
| Controller on, plan 40 % | 1.6e-11 | 5.5e-11 | 100 % | 0.204 |
| **Controller on, plan 45 % (default)** | 6.8e-11 | 2.8e-10 | 100 % | 0.228 |
| Controller on, plan 50 % | 4.7e-10 | 1.0e-09 | 100 % | 0.251 |
| Controller on, plan 55 % | 2.1e-09 | 6.7e-09 | 100 % | 0.273 |
| Controller on, plan 60 % | 1.3e-08 | 3.7e-08 | 30 % | 0.293 |

- **The controller gives a better tradeoff than any constant weight.** The most diverse constant weight that still solves every run keeps a diversity of 0.133. The default keeps 0.228 (+71 %) at the same accuracy, and the 55 % plan keeps 0.273 (+105 %). At a similar diversity (about 0.26) the constant weight ends 5 orders of magnitude further from the optimum.
- **The diversity follows the plan.** With the default, the mean distance between measured and planned diversity in the divergence phase is 0.02–0.03, and `explore` is inside its limits for 85–91 % of that phase.
- **The plan length is the tradeoff dial.** A longer plan keeps more diversity and leaves less budget for refinement. Beyond 55 % some runs miss 1e-8. The default 45 % leaves a margin: its worst run reaches 1e-8 with 5 % of the budget to spare.

### Limits

- The refinement after the colony has converged takes about half of the budget, whatever the setting. This is what caps the plan length, so a faster final refinement would allow a longer divergence phase.
- The defaults are sized for 72 000 evaluations. With half of that, 1 of 20 runs got below a gap of 1e-4 (median 7e-04; the colony finds the right valley but has no budget left to refine). With double, every run reaches 1e-8 after about 63 % of the budget, but the colony cannot hold the longer plan and the tracking error rises to 0.07.
- All statements are for Schwefel f(8) with n = 30. Other functions were not tested.

## Files

| File | Role |
|---|---|
| `main.m` | One run of the Zombie-Ant GA with plots (gap, diversity vs plan, explore/exploit, best solution) |
| `run_genetic_algorithm.m` | One run of the plain-GA baseline (zombie operator off) |
| `compare_ga_variants.m` | 30 independent runs of both variants, statistics table and convergence plot |
| `balance_ablation.m` | Controller on vs constant explore weights: accuracy, diversity, tradeoff plot |
| `ga_zombie_ants.m` | Main loop and options |
| `balance_controller.m` | Convergence ↔ Divergence controller |
| `zombie_fungus_operator.m` | Infection, wandering, death grip, spores, elimination |
| `sbx_crossover.m` | Bounded Simulated Binary Crossover |
| `polynomial_mutation.m` | Classical mutation, used only by the plain-GA baseline |
| `tournament_select.m` | Tournament selection |
| `schwefel.m` | Test function f(8) and its known optimum |

## How to run

```matlab
main                      % Zombie-Ant GA, one run
run_genetic_algorithm     % plain GA, one run
compare_ga_variants       % statistics over 30 runs each
balance_ablation          % controller on / off, 13 settings x 20 runs (several minutes)
```

No toolboxes are required.

Main options (all have defaults, see `fill_defaults` in `ga_zombie_ants.m`):

| Option | Default | Meaning |
|---|---|---|
| `objective` | `@schwefel` | Function handle, one row per solution |
| `nDim`, `lb`, `ub` | 30, -500, 500 | Problem size and bounds |
| `popSize` | 120 | Ants in the colony |
| `maxFE` | 72000 | Budget in objective evaluations |
| `useZombie` | `true` | `false` gives the plain GA |
| `exploreFrac` | 0.45 | Share of the budget with planned diversity above 0 |
| `balanceKp`, `balanceKi` | 2, 0.2 | PI gains of the controller |
| `crowdingPower` | 3 | P(replace the worst) = `exploit ^ crowdingPower` |
| `exploreMin`, `exploreMax` | 0.3, 1 | Limits of the explore weight; the lower one is used after the plan ends |
| `fixedExplore` | `[]` | A number switches the controller off and fixes the explore weight |
| `window` | 20 | Residents a child meets at replacement |
| `infectRate` | 0.2 | Infected share of the colony |
| `lockMin`, `lockMax` | 4, 10 | Days from infection to the death grip |
