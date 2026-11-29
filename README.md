# Monte Carlo Option Pricer in C

Pricing of a European call option by Monte Carlo simulation, written in C from scratch and validated against the closed-form Black–Scholes price.

## The idea

Under the risk-neutral measure $\mathbb{Q}$, the price of a European call with strike $K$ and maturity $T$ is a discounted expected value:

$$
C = e^{-rT}\,\mathbb{E}^{\mathbb{Q}}\big[(S_T - K)^+\big],
\qquad
S_T = S_0 \exp\Big(\big(r - \tfrac{1}{2}\sigma^2\big)T + \sigma\sqrt{T}\,Z\Big),
\quad Z \sim N(0,1).
$$

Monte Carlo replaces the expected value with a sample mean over $N$ simulated scenarios:

$$
\hat{C}_N = e^{-rT}\,\frac{1}{N}\sum_{i=1}^{N}\big(S_T^{(i)} - K\big)^+ .
$$

By the law of large numbers $\hat{C}_N \to C$, and by the central limit theorem the error shrinks like $1/\sqrt{N}$. The program reports a 95% confidence interval

$$
\hat{C}_N \pm 1.96\,\frac{s_N}{\sqrt{N}},
$$

where $s_N$ is the sample standard deviation of the discounted payoffs.

For a European call the expectation can also be computed exactly (Black–Scholes):

$$
C_{BS} = S_0\,\Phi(d_1) - K e^{-rT}\,\Phi(d_2),
\qquad
d_{1,2} = \frac{\ln(S_0/K) + \big(r \pm \tfrac{1}{2}\sigma^2\big)T}{\sigma\sqrt{T}},
$$

which is used here as a reference to check the simulator.

## How it works

| Step | Function | What it does |
|---|---|---|
| Uniform random numbers | `unif()` | maps `rand()` to $(0,1)$, excluding 0 |
| Normal random numbers | `gauss()` | Box–Muller transform: $Z = \sqrt{-2\ln U_1}\,\cos(2\pi U_2)$ |
| Terminal stock price | `prezzo()` | $S_T$ from one draw of $Z$ |
| Payoff | `payoff()` | $(S_T - K)^+$ |
| Monte Carlo estimate | `stima()` | averages $N$ discounted payoffs |
| Exact price | `bs()`, `Phi()` | Black–Scholes formula, $\Phi$ via `erfc` from `<math.h>` |
| Plots | `salva_*()`, `istogramma()`, `grafico_convergenza()` | write simulated data to text files and plot them with gnuplot |

The simulation keeps only running sums in memory, so its memory use does not grow with $N$.

## Build and run

Requirements: a C compiler and [gnuplot](http://www.gnuplot.info/) for the plots (on macOS: `brew install gnuplot`).

```
gcc montecarlo.c -o montecarlo -lm
./montecarlo
```

The program asks for $S_0$, $K$, $\sigma$, $r$, $T$ and $N$, prints both prices and opens four plots.

## Example run

The parameters are chosen by the user at runtime. For example, entering $S_0 = 100$, $K = 100$, $\sigma = 0.2$, $r = 0.05$, $T = 1$, $N = 10^6$ gives:

| Method | Price |
|---|---|
| Black–Scholes (exact) | 10.4506 |
| Monte Carlo | 10.4482 ± 0.029 (95% CI) |

The exact price lies inside the Monte Carlo confidence interval.

## Plots

**Simulated $Z$ against the standard normal density.** Checks that the Box–Muller generator is correct.

![Histogram of Z](img/istogramma_z.png)

**Terminal stock price $S_T$.** Lognormal: skewed to the right and always positive.

![Histogram of S_T](img/istogramma_st.png)

**Payoff $(S_T - K)^+$.** About 44% of the scenarios end out of the money (payoff 0), consistent with $1 - \Phi(d_2)$.

![Histogram of the payoff](img/istogramma_payoff.png)

**Convergence.** The Monte Carlo estimate as $N$ grows, with its 95% confidence band, approaching the Black–Scholes price.

![Convergence](img/istogramma_convergenza.png)
