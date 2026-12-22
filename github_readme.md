# Hidden Third Party Arbitrage (H3PA)

This repository contains Jupyter notebooks, Python simulation scripts, and supporting papers applying the classical Kyle (1985) insider-trading model to healthcare reimbursement markets.

Using Kyle's $\lambda$ to model price negotiations between Managed Care Organizations (MCOs) and healthcare providers, the simulations track the cost, reimbursement, and accumulation of a provider's outstanding uncompensated-care debt over time (e.g., for Emergency Room visits).

> **Recommended Starting Point:** Begin with either the notebook or PDF version of **`H3PA_HighVarianceCosts`** for a detailed introduction and full walkthrough of the simulations.

---

## Repository Contents

| File | Description |
| :--- | :--- |
| **`H3PASimpleKyle.py`** | Defines `H3PAKyle_simulate`, a direct single-channel implementation of the Kyle model for MCO–provider negotiations. |
| **`H3PA_Network.py`** | Defines `H3PAio_simulate`, a two-stage model applying Kyle's $\lambda$ to out-of-network negotiations conditioned on in-network MCO–provider pricing. |
| **`H3PA_HighVarianceCosts`** *(notebook / PDF)* | Recommended entry point providing a full introduction and exploration of high-variance cost regimes. |
| **`H3PA_Network.ipynb`** | Detailed exploration of `H3PAio_simulate` in low-variance regimes. |
| **`HiddenThirdPartyArbitrageGame.pdf`** | Theoretical foundation and closed-form derivations for the models. |
| **`DidYouKnow_AmericanHealthcare.pdf`** | Broad discussion of the practical and policy implications of this modeling framework. |

---

## Kyle Models and Negotiations

### 1. The Simple Kyle Model (`H3PASimpleKyle.py`)

The **Simple Kyle** model captures the reimbursement negotiations that dominate the current healthcare system. A provider requires a baseline price $p_b$ to break even on a medical service with mean cost $\mu_v$, *given that every participant pays the full cost*. However, the hidden third party only pays for a volume $x$ of the $h$ services it consumes, choosing $x$ to minimize the debt it acquires in a given period.

Only the hidden third party observes the true realized cost $v$ of the service. The MCO and provider do not know $v$ because actual costs drift upward due to complications, authorization time lags, and administrative overhead. However, the provider knows its entering outstanding debt $d_t$ at the start of period $t$ and expects $h - (y - k)$ hidden third-party services to go **unpaid**. While the provider does not observe $x$ directly, it approximates $x$ using $y - k$; setting $k = \mu_u$ makes $y - k$ an unbiased estimator of $x$.

The MCO negotiates a price $p_i(y)$ over total volume $y = u + x$, agreeing that the per-service price should offset a proportion $0 < r < 1$ (the **recovery rate**) of the provider's debt:

$$
p_i(y) = p_b + r\frac{d_t + v\left(h - (y - k)\right)}{y} - \lambda y
$$

where $\lambda$ is Kyle's lambda. The hidden third party chooses $x$ to minimize expected new debt:

$$
\min_{0 \le x \le h} \; E\!\left[\, v(u + h) - p_i(y)y \;\middle|\; v \,\right]
$$

The provider's outstanding debt at the end of the period is:

$$
d_{t+1} = d_t + \text{NewDebt} = d_t + v(u + h) - p_i(y)y
$$

This model can be solved in closed form (see `HiddenThirdPartyArbitrageGame.pdf`) and is implemented in **`H3PAKyle_simulate`** (`H3PASimpleKyle.py`).

---

### 2. The In-Network vs. Out-of-Network Two-Stage Model (`H3PA_Network.py`)

In practice, providers conduct two separate negotiations—one with MCOs and another with the hidden third party. The two-stage model implemented as **`H3PAio_simulate`** in `H3PA_Network.py` is designed to mirror this in-network versus out-of-network financing structure.

**In-Network Pricing:** The provider negotiates with MCOs to recover a proportion $r$ of outstanding debt *per in-network service* $u$:

$$
p_i(y) = p_b + r\frac{d_t + v\left(h - (y - k)\right)}{u}
$$

Given a negotiated in-network price $p_n$, the worst-case estimate of $r$—assuming every hidden third-party service must be recovered ($y - k = 0$)—is:

$$
r_{\text{est}} = \frac{(p_n - p_b)u}{\mu_v h} = \frac{p_n - p_b}{(h/u)\,\mu_v} = \frac{p_n - p_b}{c_h \mu_v}
$$

where $\mu_v$ is used because in-network negotiations occur before services are rendered.

**Out-of-Network Pricing:** Negotiations with the hidden third party (the "insider trader") set an out-of-network price that encourages higher reimbursed volume $x$ by using Kyle's $\lambda$ to discount a baseline "chargemaster" price $p_c$:

$$
p_o(y) = p_c - \lambda(y - k)
$$

*(Note: $p_c$ is a convenient label and does not represent an arbitrary real-world hospital chargemaster price.)* Because $y - k$ estimates $x$, the out-of-network price decreases as submitted hidden third-party volume $x$ increases.

**Objective and Debt Recursion:** The hidden third party minimizes its expected new debt:

$$
\min_{0 \le x \le h} \; E\!\left[\, (u + h)v - \left(p_i(y)u + p_o(y)x\right) \;\middle|\; v \,\right]
$$

and per-period outstanding debt evolves according to:

$$
d_{t+1} = d_t + (u + h)v - p_i(y)u - p_o(y)x
$$

This recursion admits a closed-form equilibrium (derived in `HiddenThirdPartyArbitrageGame.pdf`). Crucially, for relatively small cost variances, the unconstrained debt equilibrium is *negative*, meaning the provider consistently clears its outstanding debt. See **`H3PA_Network.ipynb`** for a detailed exploration of `H3PAio_simulate` in low-variance regimes.

---

### 3. Pricing Flexibility in the Network Model

In both models, the baseline pricing parameters are constrained by equilibrium. Let $s = 1 - r$ denote the *slippage rate*. When $k = \mu_u$, rational expectations in the network model requires:

$$
p_c = (1 + s)\mu_v
$$

Since $0 < s < 1$, $p_c$ cannot exceed $2\mu_v$—in sharp contrast to real-world chargemaster prices, which can exceed $10\times$ the mean service cost. Decreasing $r$ increases $s = 1 - r$, which raises $p_c$ and increases the role of Kyle's $\lambda$ (which scales with $\sigma_v$).

Importantly, **$p_b$ in the network model** and **$r$ in both models** remain free parameters that a provider can use to tune the system.

---

## The Healthcare Market Hidden Third Party

Healthcare markets violate the efficient market hypothesis largely because they violate the no-arbitrage condition. Anyone who receives a medical service whose source of payment is undetermined at the time of service belongs to the *hidden third party*:

- **First Party (Market Maker):** Providers (hospitals, clinics, nursing homes, etc.).
- **Second Party (Noise Traders):** MCOs—participants with coverage applicable at the time of service (private insurance, Medicare, Medicaid, etc.).
- **Third Party (Insider Trader):** Out-of-network or uninsured patients whose payment source is unknown at the time of service.

While the relative sizes of the second and third parties are known (for example, roughly 1 in 5 emergency room visits involve uninsured patients or care without prior authorization), the true cost $v$ includes reimbursement effort, variations in clinical time and supplies, authorization lags, and administrative churn. Consequently, the final cost $v$ is known only to the hidden third-party participant who pays it or incurs it as debt.

In each period, $u$ MCO participants and $h$ hidden third-party members receive services, with:

$$
\mu_h = c_h \mu_u
$$

where $c_h$ is the ratio of hidden third-party volume to MCO volume. The provider and MCO observe total volume $y = x + u$ and know the volume moments $(\mu_u, \sigma_u)$ and $(\mu_h, \sigma_h)$, along with baseline clinical cost expectations, but they do not know the final realized cost $v$ after authorization lag and administrative churn.

---

## Simulation Mechanics

Each simulation runs a **tournament** of `periods` consecutive Hidden Third Party Arbitrage games, where the "score" is the provider's outstanding debt $d_t$. Simulations support two scenarios: Kyle's $\lambda$-based negotiated pricing and an optional naive pricing strategy reflecting current industry practices.

In each period, the game proceeds as follows:

1. **Cost Realization:** The authorization time lag $\tau$ is given or estimated from administrative churn, and the realized cost $v$ is sampled from a Normal distribution modeled as:

   $$
   v = v_0 + d_a\tau + \sigma_a W(\tau)
   $$

   with mean $\mu_v = v_0 + d_a\tau$, where $W(\tau)$ is standard Brownian motion, $d_a$ is the administrative overhead drift per unit lag time, and $\sigma_a$ is the cost volatility parameter.

2. **Volume Realization:** Volumes $u$ and $h$ are sampled from Normal distributions with means $\mu_u, \mu_h$ and variances $\sigma_u^2, \sigma_h^2$, where $\mu_h = c_h\mu_u$ and $\sigma_h = c_h\sigma_u$.

3. **Recovery Rate ($r$):** If a negotiated price $p_n$ is supplied alongside a base price $p_b$ (with $p_n - p_b > 0$ and $p_b \ge \mu_v$), the recovery rate $r$ is estimated as:

   $$
   r = \frac{(p_n - p_b)u}{v h} = \frac{p_n - p_b}{v(h/u)}
   $$

   - If a non-zero $r$ is supplied directly, it is used in the Kyle simulation.
   - If $p_n = 0$, a value for $r$ is required.
   - If both $r$ and $p_n$ are supplied, the given $r$ is used for the Kyle model while the formula above is used for the naive scenario.

4. **Kyle Parameters and Pricing:** Kyle's $\lambda$ and $\beta$ are computed using the *slippage* rate $s = 1 - r$:

   $$
   \lambda = \frac{\sigma_v\sqrt{1 - s^2}}{2\sigma_u}, \qquad \beta = \frac{\sigma_u}{\sigma_v\sqrt{1 - s^2}}
   $$

   and per-service prices are set according to the selected model.

5. **Order Submission:** The hidden third party submits reimbursed volume $x$, yielding total period volume $y = x + u$.

6. **Debt Accumulation:** New outstanding debt—total clinical cost less collected revenue—is accumulated into existing debt $d_t$.

7. **Output:** A `pandas` DataFrame containing complete period-by-period results (including the optional naive benchmark) is returned for visualization and analysis.

---

## Modeling $\mu_v$ and $\sigma_v$: Authorization Lag and Administrative Churn

To relax the static joint-normality assumption, the mean and variance of $v$ are allowed to grow with authorization lag $\tau$ and administrative churn $\gamma$:

$$
v = v_0 + d_a\tau + \sigma_a W(\tau), \qquad \tau = \tau_0(1 + \gamma)^m
$$

where $v_0$ is the baseline clinical cost mean and $d_a$ is the deterministic upward drift due to authorization lag and administrative churn. Thus:

$$
\mu_v = v_0 + d_a\tau = v_0 + d_a\tau_0(1 + \gamma)^m = v_0 + a_v(\tau)
$$

where $a_v(\tau) = d_a\tau$ is the administrative overhead cost of an authorization lag of duration $\tau$.

In practice, we often observe $\tau$ and $a_v(\tau)$ without knowing $\gamma$, $m$, or $d_a$ individually (or whether churn follows $(1 + \gamma)^m$ versus $e^{m\gamma}$). Defining the **administrative churn multiplier** $\gamma_m = (1 + \gamma)^m$ (so $\gamma = 0 \implies \gamma_m = 1$) gives:

$$
\gamma_m = \frac{a_v(\tau)}{a_0}, \qquad d_a = \frac{a_v(\tau)}{\tau}
$$

where $a_0 = d_a\tau_0$ is the expected churn-free administrative cost for a service without prior authorization, and $\tau_0$ is the baseline payment delay. Given $a_v(\tau)$, $\tau$, and either $a_0$ or $\tau_0$, the remaining parameters are uniquely determined. Similarly, if $\sigma_{v(\tau)}$ is known from empirical data, $\sigma_a$ is recovered from:

$$
\sigma_{v(\tau)}^2 = \sigma_a^2 \tau_0 \gamma_m
$$

### Note on the Benchmark $k$
The in-network price is written in terms of $y_k = y - k$, where $k$ is chosen such that $y_k < h$. Setting $k = \mu_u$ makes $y - k$ an unbiased estimator of $x$. Even when real-world MCO–provider negotiations do not explicitly define $k$, the condition $y_k < h$ is implicitly enforced whenever the negotiated in-network price satisfies $p_i(y) > p_b$.