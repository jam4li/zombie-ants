# Zombie-Ant Genetic Algorithm (MATLAB)

Genetic Algorithm for **Schwefel f(8)** with an **Ophiocordyceps unilateralis** operator.

## Primary goal

**Highest balance / tradeoff between Convergence and Divergence**

| Pole | Meaning | Mechanisms |
|---|---|---|
| **Convergence** | Exploit good regions | SBX/polynomial intensification, tight spore bursts, stronger tournament |
| **Divergence** | Explore / keep diversity | Infection wander, random climate jumps, restarts, higher mutation |

Each generation, `balance_controller` measures:

1. Colony diversity  
2. Fitness spread  
3. Stagnation  
4. Early-run phase  

and sets an **explore ∈ [0.2, 0.8]** weight. Operator knobs are interpolated from that weight so the run never fully collapses to pure greed or pure noise.

## Objective

\[
f(\mathbf{x}) = \sum_{i=1}^{n} -x_i \sin\bigl(\sqrt{|x_i|}\bigr)
\]

- \(n = 30\), bounds \([-500, 500]^{30}\)
- Approx. optimum: \(f^\star \approx -418.9829 \times 30\) at \(x_i^\star \approx 420.9687\)

## Biological → algorithmic mapping

| Natural behaviour | Role in the tradeoff |
|---|---|
| Infection + nest leaving | **Divergence** (large climate search) |
| Jaw-lock (4–10 days) | Episode length before decision |
| Successful spore release | **Convergence** (local intensification) |
| Death of unsuitable host | **Divergence** (eliminate + reinject diversity) |

## Files

| File | Role |
|---|---|
| `main.m` | Run + plots (fitness, diversity, explore/exploit) |
| `ga_zombie_ants.m` | Steady-state GA loop |
| `balance_controller.m` | Adaptive Convergence ↔ Divergence controller |
| `zombie_fungus_operator.m` | Novel infection / wander / spore / elimination |
| `schwefel.m` | Test function f(8) |
| `tournament_select.m` | Tournament selection |
| `sbx_crossover.m` | Simulated Binary Crossover |
| `polynomial_mutation.m` | Polynomial mutation |

## How to run

```matlab
main
```
