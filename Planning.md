## Motivation and Differences

Traditional chemotherapy often focuses on administering a maximum tolerated dose (MTD) to treat cancer. This high dose of cancer treatment drugs is effective, however it has many side effects which include the killing of healthy cells in the body and a suppression of the immune system. To offset these side effects patients need to be recieve immunotherapy to help aid their immune system in fighting off not only the cancer but any other ailments that come from a weakened immune systen. This method of cancer treatment in children can have severe side effects that can have detrimental side effects not only to their physical health, but also their mental health. Metronomic Chemotherapy offers an alternative treatment option which allows patients to receive a lower dose of treatment drugs at a higher frequency. When combined with other methods of treatment this can allow pedeatric patients to experience less severe side effects and receive treatment at home rather than in a hospital. Additionally this MC can provide essential cancer treatment to individuals in areas that lack access to more advanced treatments, although this should not replace traditional treatment when needed. 

## Goal / Control Variable

We seek to find a function $0 \le u(t) \le u_{max}(t)$ which specifies the rate at which the drug should be administered at time t. 

## State Variables

* $p(t)$: Tumor cell count (We want to decrease this amount)
* $q(t)$: The maximum tumor volume supported by its blood supply. (This is what the drugs target)
* $I(t)$: Anti-Tumor Immune Activity. Active T-cells (lymphocytes) Although we are not performing immunotherapy we need to track the state of the immune system
* $c(t)$: Active Drug Concentration in the body

## Cost Functional

$$J(u) = w_1 p(T) + \int_{0}^{T} \left[ w_2 p(t) + w_3 u(t)^2 \right] dt$$

* $w_1 p(T)$: Penalizes the final tumor size at the end of treatment.
* $w_2 p(t)$: Penalizes tumor burden throughout treatment (important for keeping the tumor dormant and controlling symptoms).


* $w_3 u(t)^2$: Penalizes high-dose spikes

## System Dynamics (ODEs)

1. **Tumor Growth & Killing:**

$$\frac{dp}{dt} = -\xi p \ln\left(\frac{p}{q}\right) - \varphi c p - \gamma I p$$


* $-\xi p \ln(p/q)$: Gompertzian tumor growth, which slows down and stops as tumor size $p$ approaches its vascular limit $q$. If $q$ drops below $p$, the tumor starves and shrinks.
* $-\varphi c p$: Direct cytotoxic killing of tumor cells by the drug.


* $-\gamma I p$: Tumor cell killing by the activated immune system.




2. **Tumor Vasculature (Angiogenesis):**

$$\frac{dq}{dt} = b p - d p^{2/3} q - \mu q - \psi c q$$


* $b p$: Pro-angiogenic stimulation (e.g., VEGF secretion) driven by the tumor.


* $-d p^{2/3} q$: Endogenous anti-angiogenic inhibition (e.g., thrombospondin-1) scaling with tumor surface area.


* $-\mu q$: Natural decay of endothelial cells.
* $-\psi c q$: Direct anti-angiogenic damage to endothelial cells caused by the chemotherapy.




3. **Dose-Dependent Immune Response:**

$$\frac{dI}{dt} = s + \frac{\alpha c}{K + c} I - \beta c^2 I - \delta_I I$$


* $s - \delta_I I$: Baseline immune cell production and natural turnover.
* $+\frac{\alpha c}{K + c} I$: Immune activation at low drug concentrations (capturing $T_{reg}$ depletion).


* $-\beta c^2 I$: Nonlinear immune suppression/toxicity that dominates only when drug concentration $c$ gets high (capturing MTD-induced T-cell exhaustion and neutropenia).




4. **Pharmacokinetics:**

$$\frac{dc}{dt} = u(t) - k_e c$$


* Drug concentration rises with dosing rate $u(t)$ and clears exponentially at rate $k_e$.

## The Hamiltonian $H$

Using $H = \boldsymbol{\lambda} \cdot \dot{\mathbf{x}} - L(\mathbf{x}, u)$ :

$$H = \lambda_p \left(-\xi p \ln\left(\frac{p}{q}\right) - \varphi c p - \gamma I p\right) + \lambda_q \left(b p - d p^{2/3} q - \mu q - \psi c q\right) + \lambda_I \left(s + \frac{\alpha c}{K + c} I - \beta c^2 I - \delta_I I\right) + \lambda_c \left(u - k_e c\right) -\left(w_2 p + w_3 u^2\right)$$

---

## Costate Equations

* **Tumor volume adjoint ($\lambda_p$):**

$$\frac{d\lambda_p}{dt} = w_2 + \lambda_p \left[\xi \left(\ln\left(\frac{p}{q}\right) + 1\right) + \varphi c + \gamma I\right] - \lambda_q \left(b - \frac{2}{3} d p^{-1/3} q\right)$$


* **Vasculature adjoint ($\lambda_q$):**

$$\frac{d\lambda_q}{dt} = -\lambda_p \frac{\xi p}{q} + \lambda_q \left(d p^{2/3} + \mu + \psi c\right)$$


* **Immune response adjoint ($\lambda_I$):**

$$\frac{d\lambda_I}{dt} = \gamma p \lambda_p + \lambda_I \left(\delta_I + \beta c^2 - \frac{\alpha c}{K + c}\right)$$


* **Drug concentration adjoint ($\lambda_c$):**

$$\frac{d\lambda_c}{dt} = \varphi p \lambda_p + \psi q \lambda_q - \lambda_I I \left(\frac{\alpha K}{(K + c)^2} - 2\beta c\right) + k_e \lambda_c$$



---

## Terminal Conditions

$$\lambda_p(T) = -w_1, \qquad \lambda_q(T) = 0, \qquad \lambda_I(T) = 0, \qquad \lambda_c(T) = 0$$

---

## 4. Optimality Condition for $u^*(t)$

Take $\frac{\partial H}{\partial u} = 0$:


$$\frac{\partial H}{\partial u} = \lambda_c - 2w_3u = 0 \implies u = \frac{\lambda_c}{2 w_3}$$

Check the second derivative to confirm a maximum:

$$\frac{\partial^2 H}{\partial u^2} = -2 w_3 < 0 \quad (\text{since } w_3 > 0)$$

Applying the control bounds $0 \le u(t) \le u_{\max}$ gives the optimal dosing schedule:

$$u^*(t) = \min\left(u_{\max},\; \max\left(0,\; \frac{\lambda_c(t)}{2 w_3}\right)\right)$$

---

## 1. Biological & Pharmacokinetic Parameters

| Parameter | Value | Units | Meaning & Rationale |
| --- | --- | --- | --- |
| **$\xi$** | `0.084` | $\text{day}^{-1}$ | Gompertzian tumor growth rate (standard Hahnfeldt value). |
| **$\varphi$** | `0.05` | $\text{conc}^{-1}\,\text{day}^{-1}$ | Direct cytotoxic killing rate of tumor cells by the drug. |
| **$\gamma$** | `0.05` | $\text{day}^{-1}$ | Tumor cell killing rate by the active immune system. |
| **$b$** | `5.85` | $\text{day}^{-1}$ | Pro-angiogenic stimulation rate (standard Hahnfeldt value). |
| **$d$** | `0.00873` | $\text{mm}^{-2}\,\text{day}^{-1}$ | Endogenous anti-angiogenic inhibition rate (standard Hahnfeldt value). |
| **$\mu$** | `0.02` | $\text{day}^{-1}$ | Natural decay rate of vascular endothelial cells. |
| **$\psi$** | `0.40` | $\text{conc}^{-1}\,\text{day}^{-1}$ | Anti-angiogenic sensitivity of endothelial cells (set higher than $\varphi$ because endothelial cells are preferentially sensitive to low-dose MC). |
| **$s$** | `0.10` | $\text{day}^{-1}$ | Baseline immune cell production rate. |
| **$\delta_I$** | `0.10` | $\text{day}^{-1}$ | Natural immune cell decay rate (gives a healthy baseline equilibrium $I_{eq} = s/\delta_I = 1.0$). |
| **$\alpha$** | `0.15` | $\text{day}^{-1}$ | Maximum low-dose immune activation rate (via $T_{reg}$ depletion). |
| **$K$** | `0.20` | $\text{conc}$ | Half-saturation constant for immune activation. |
| **$\beta$** | `0.04` | $\text{conc}^{-2}\,\text{day}^{-1}$ | High-dose immune suppression rate (calibrated so low $c \approx 0.3$ boosts $I$, while high $c \ge 2.0$ suppresses $I$). |
| **$k_e$** | `0.50` | $\text{day}^{-1}$ | Drug elimination rate constant (corresponds to a half-life $t_{1/2} = \ln(2)/k_e \approx 1.4\text{ days}$, avoiding stiff ODE steps). |

---

## 2. Initial Conditions, Time Horizon & Control Bounds

* **Time Horizon:** $T = 60\text{ days}$
* **Initial Tumor Volume:** $p(0) = 1000\text{ mm}^3$ (roughly a $1\text{ cm}$ diameter solid tumor)
* **Initial Vasculature:** $q(0) = 1200\text{ mm}^3$ (slightly above $p(0)$ so the tumor is actively growing at $t = 0$)
* **Initial Immune Activity:** $I(0) = 1.0$ (healthy normalized baseline)
* **Initial Drug Concentration:** $c(0) = 0.0$ (no drug in system before treatment starts)
* **Control Bounds:** $u_{\min} = 0$, $u_{\max} = 2.0\text{ conc}/\text{day}$
* *How this scales:* With $k_e = 0.5$, steady-state concentration is $c = u / k_e = 2u$. A metronomic dose around $u \approx 0.15\text{–}0.30$ maintains $c \approx 0.3\text{–}0.6$ (the immune-boosting, anti-angiogenic sweet spot), while $u_{\max} = 2.0$ pushes $c$ up toward $4.0$ (high-dose MTD range).



---

## 3. Cost Functional Weights

Because $p(t)$ is on the order of $10^3$ while $u(t)$ is on the order of $1$, your weights must bridge that scale difference—otherwise the solver will ignore the drug penalty completely and just slam $u^*(t) = u_{\max}$ the whole time.

* **$w_1 = 1.0$** (terminal tumor volume penalty)
* **$w_2 = 0.05$** (running tumor burden penalty)
* **$w_3 = 500.0$** (quadratic toxicity penalty—keeps $\int w_3 u^2 dt$ on the same order of magnitude as $\int w_2 p\, dt$)





