## The question

With many candidate mediators -- regional MRI volume changes, say -- the
scientific question is often how much of a treatment's effect passes through
the mediator **collection as a whole**, rather than through any single one.
SIME targets the joint natural direct and indirect effects

$$\mathrm{NDE} = E\{Y(1, M(0)) - Y(0, M(0))\}, \qquad \mathrm{NIE} = E\{Y(1, M(1)) - Y(1, M(0))\},$$

where $M(x)$ is the whole vector of $p$ potential mediators under treatment
$x \in \{0, 1\}$, and $\mathrm{TE} = \mathrm{NDE} + \mathrm{NIE}$. Splitting the
indirect effect among individual mediators would need assumptions about the
causal relations among them, which are hard to justify when several
measurements describe the same process and are taken at the same time. The
joint effect needs no such ordering.

## The model

A single-index model for the potential outcome and an additive model for the
potential mediators:

$$Y(x, m) = \gamma_0 + \gamma x + f(\theta^\top m) + g_2(Z) + \eta$$

$$M(x) = \alpha_0 + \alpha x + g_1(Z) + \epsilon, \qquad x \in \{0, 1\}$$

Here $Z$ holds the baseline covariates, $f$ is an **unknown smooth link**, and
the errors satisfy $E(\eta \mid Z) = 0$ and $E(\epsilon \mid Z) = 0$, with $X$
independent of $(\epsilon, \eta)$ given $Z$ and $\epsilon$ independent of
$\eta$ given $Z$. The mediator errors may be correlated with any covariance.
The index is normalised by $\|\theta\|_2 = 1$ with its first nonzero entry
positive, which removes the scale and sign ambiguity.

The index $\theta^\top M$ is a weighted pattern of the mediators, with weights
learned from their joint relationship with the outcome. The link lets that
relationship be nonlinear, and **sparsity** in $\theta$ picks out the variables
that enter the index.

Index membership is not a mediator-specific causal effect. A mediator can
receive a nonzero weight even though its distribution does not change with
treatment (its $\alpha_j = 0$), and correlated mediators can trade weight
between them.

## Identification

The assumptions are those for a single mediator, applied to the whole vector
$M$: no interference and consistency; no unmeasured exposure-outcome,
exposure-mediator or mediator-outcome confounding given $Z$; cross-world
independence; and positivity of both the propensity score and the treated
mediator density wherever the control density is positive. Ignorability of
each $M_j$ separately does not imply it for $M$ jointly. The model above
implies the ignorability and cross-world conditions.

Under the model the effects become

$$\mathrm{NDE} = \gamma, \qquad \mathrm{NIE} = E\Big[E\{f(\theta^\top M) \mid X = 1, Z\} - E\{f(\theta^\top M) \mid X = 0, Z\}\Big].$$

The direct effect is the exposure coefficient. The indirect effect is the
change in the link, averaged over how treatment shifts the distribution of the
index.

**Index sufficiency.** The reduction to one index needs

$$E(Y \mid X, M, Z) = E(Y \mid X, \theta^\top M, Z),$$

that is, given treatment and covariates, the outcome depends on the mediators
only through one weighted pattern. It would fail if distinct patterns drove
different parts of the outcome.

## Multiply robust scores

Write $V_\theta = \theta^\top M$, the propensity score $\pi(z)$, the reduced
outcome regression $\mu_\theta(x, v, z) = E(Y \mid X = x, V_\theta = v, Z = z)$,
the index density ratio $r_\theta(v, z)$ of the control to the treated index
law, and the cross-world mean
$\phi_\theta(0, z) = E\{\mu_\theta(1, V_\theta, z) \mid X = 0, Z = z\}$. The
efficient influence function of $\zeta_0 = E\{Y(1, M(0))\}$ for a fixed index is

$$\varphi(O) = \frac{X}{\pi(Z)}\, r_\theta(V_\theta, Z)\,\{Y - \mu_\theta(1, V_\theta, Z)\} + \frac{1 - X}{1 - \pi(Z)}\,\{\mu_\theta(1, V_\theta, Z) - \phi_\theta(0, Z)\} + \phi_\theta(0, Z) - \zeta_0.$$

The resulting estimator is consistent if any one of three nuisance pairs is
correct: the outcome regression and the control index density; the outcome
regression and the propensity score; or the index density ratio and the
propensity score. Then $\mathrm{NDE} = \zeta_0 - \delta_0$ and
$\mathrm{NIE} = \delta_1 - \zeta_0$, with $\delta_x = E\{Y(x, M(x))\}$ from the
usual doubly robust (AIPW) arm means.

**SIME-I and SIME-F.** SIME-I uses the one-dimensional index ratio above.
SIME-F uses the same score with the full outcome regression and the
$p$-dimensional mediator density ratio. It keeps robustness without index
sufficiency but needs the full $p \times p$ mediator covariance, so it is
suited to $p$ small or moderate relative to $n$. Under a Gaussian working law
for the mediators, the index ratio is

$$r_\theta(v, z) = \exp\left\{-\frac{(v - m_0(z))^2}{2\sigma_\theta^2} + \frac{(v - m_1(z))^2}{2\sigma_\theta^2}\right\},$$

with index means $m_x(z) = \theta^\top\{\alpha_0 + \alpha x + g_1(z)\}$ and
projected variance $\sigma_\theta^2 = \theta^\top \Sigma_\epsilon \theta$, so it
depends on the mediator covariance only through one number. Gaussianity is a
working assumption for estimating nuisances; identification does not need it.

## Estimation in four cross-fitted stages

The sample is split into $K$ folds. For each fold, **everything** -- the index,
its support, the link, the tuning and every nuisance -- is fitted on the other
folds, and the fold itself enters only through its scores.

**Stage 1: the sparse index.** With a spline link $f(v) = b(v)^\top a$, the
profile criterion is

$$Q_n(\theta) = \min_{\gamma_0, \gamma, \delta, a} \left[\frac{1}{n}\sum_{i=1}^{n}\{Y_i - \gamma_0 - \gamma X_i - b(\theta^\top M_i)^\top a - g_2(Z_i)\}^2 + \kappa_n\, a^\top R_n\, a\right],$$

where $\kappa_n$ is a smoothing parameter and $R_n$ a roughness penalty matrix,
and the sparse index is

$$\hat\theta \in \arg\min_{\|\theta\|_2 = 1} \left\{Q_n(\theta) + \lambda_n \|\theta\|_1\right\}.$$

In the computation, working lasso regressions screen the candidates and supply
a starting direction. The criterion is then minimised over the unit sphere on
the screened set with the SCAD penalty ($a = 3.7$), by proximal-gradient steps
and a quasi-Newton refinement from two starting directions. The link is a
natural cubic spline in the standardised index with its roughness penalty
chosen by generalised cross-validation. The covariate terms $g_1$ and $g_2$ are
linear in $Z$.

**Stage 2: nuisances.** The propensity is a logistic regression, clipped to
$[0.01, 0.99]$. The mediator means are least-squares regressions on
$(1, X, Z)$. Instead of a $p \times p$ covariance matrix, SIME-I uses the
projected residual variance

$$\hat\sigma_V^2 = \frac{1}{N_k - d_k}\sum_{i} \left[\hat\theta^\top\{M_i - \hat\mu_{X_i}(Z_i)\}\right]^2,$$

where the sum runs over the $N_k$ training subjects and $d_k$ is the rank of the
mediator-mean design. The cross-world mean $\phi_\theta(0, z)$ and the arm means
integrate the fitted link against the Gaussian index law. This is done exactly
for a piecewise-linear version of the link on a fine grid, so there is no Monte
Carlo error.

**Stage 3: scores and the index correction.** Estimating $\theta$ adds
uncertainty that the fixed-index score ignores. The score is augmented by a
correction along the tangent directions of $\theta$ within its active support:

$$\hat h_{\mathrm{aug}}(O) = \hat h_I(O) - \hat G_T^\top \hat H_T^{-1} \hat s_T(O),$$

where $\hat h_I$ is the multiply robust index score, $\hat s_T$ the profile
least-squares score in the tangent directions, $\hat H_T$ its curvature and
$\hat G_T$ the derivative of the mean index score. The cross-world mean is the
average of $\hat h_{\mathrm{aug}}$ over all held-out subjects, and NDE and NIE
follow by subtracting the AIPW arm means. The correction enters NDE and NIE
with opposite signs and cancels from TE.

**Stage 4: inference.** Each subject contributes a contrast vector
$(\hat h_i - \hat a_{0i},\ \hat a_{1i} - \hat h_i,\ \hat a_{1i} - \hat a_{0i})$,
whose means are NDE, NIE and TE. Their covariance $\hat V / n$ gives the Wald
intervals $\bar q_j \pm z_{0.975}\sqrt{\hat V_{jj}/n}$. Because one set of scores
gives all three effects, the covariance between effect and index estimation is
included.

## The combined strategy (the default)

The principal SIME-I estimator refines the index term in two ways.

1. **Link refitting.** Within each training fold the link is refitted at the
   fold's fixed direction, with the roughness penalty set to the largest value
   whose inner cross-validated error is within one standard error of the
   minimum. Its derivative, the nuisance projection and the correction
   ingredients are recomputed from this smoother fit. This changes the
   estimates as well as their standard errors.
2. **Broader correction.** The active-space correction is replaced by
   $-\hat a_B^\top \hat s_B(O)$ over the tangent directions of a broader
   coordinate set $B$ -- all $p$ mediators -- where $\hat a_B$ minimises

$$\frac{1}{2}\, a^\top \hat H_B\, a - \hat G_B^\top a + \lambda \sum_{j \in B \setminus A} |a_j|.$$

The active tangent block is left unpenalised, $\lambda$ is chosen by inner
cross-validation, and the selected coordinates are refitted without the
penalty. This restores directions that screening or the SCAD refit left out,
while the fitted index support and direction stay fixed.

The paper's asymptotic normality result is stated for the active-space
correction, which remains available in the sidebar. The combined strategy is
the paper's principal estimator because it reduced bias and improved interval
coverage in the simulations; a corresponding theoretical result is still to be
developed.

## Reading the results

- **Effects** -- NDE, NIE and TE with standard errors from the complete scores.
- **Index correction comparison** -- the same fit under the reported correction,
  the active-space correction at the same links, and no correction at all.
  Large differences signal that index estimation matters for these data.
- **Index weights** -- from a separate fit to the full sample, shown for
  description only; the effects use the fold-specific indices. The column
  "Folds selecting" shows how stable each mediator's membership is.
- **Estimated link** -- the fitted $f$ over the index, with partial residuals
  $Y - \hat\gamma_0 - \hat\gamma X - Z^\top\hat\delta$ coloured by arm. Together with
  the index distribution by arm, it shows where the indirect effect comes
  from: treatment shifts the index, and the link turns that shift into an
  outcome change.

## Practical cautions

**Randomness.** The fold assignment and the inner cross-validations are
random. Fix the seed to reproduce a fit, and try a few seeds; in moderate
samples the set of mediators added to the correction can change with the
split.

**Inference rests on the index fit.** Valid intervals depend on successful
screening, an accurate local fit of the index and negligible remainder terms.
Index selection is less reliable in smaller samples, and the intervals
condition on the selected supports.

**Working assumptions.** SIME-I relies on index sufficiency, and its nuisance
models use a Gaussian law for the index. SIME-F avoids index sufficiency but
can be unstable when $p$ is large relative to $n$. Comparing the two is a
useful check.

The paper also describes a sensitivity analysis for dependence between the
outcome error and the index error; it is not part of this page.

## The built-in example

The data follow the paper's simulation design: $Z \sim N(0, I_5)$;
$X \mid Z \sim \mathrm{Bernoulli}\{\mathrm{expit}(0.5 Z_1 + 0.5 Z_2)\}$;
$M = \alpha X + 0.3 Z_1 1_p + \epsilon$ with
$\mathrm{cor}(\epsilon_j, \epsilon_k) = 0.4^{|j - k|}$; and
$Y = 0.5 X + \sin(\theta_0^\top M) + 0.5 Z_1 + \eta$, with $n = 1000$ and
$p = 100$. The index $\theta_0 = (1, 1, 1, 1, 1, 0, \ldots, 0)/\sqrt{5}$ and
$\alpha_j = 0.5$ on the same five mediators. The true $\mathrm{NDE} = 0.5$ and

$$\mathrm{NIE} = \sin(a)\, \exp\{-(v + b^2)/2\} = 0.279,$$

with $a = 0.5\sqrt{5}$, $b = 0.3\sqrt{5}$ and
$v = \theta_0^\top \Sigma_\epsilon \theta_0$. The package's `sime_example()`
also offers a linear link and other sizes.

## How the sidebar maps onto the method

| Sidebar | Meaning |
|---------|---------|
| Density ratio | SIME-I (index ratio, projected variance) or SIME-F (full ratio, Ledoit-Wolf covariance) |
| Index-estimation correction | combined link refit + broader correction (principal), or the active-space correction |
| Cross-fitting folds | $K$; the paper uses 5 |
| Random seed | fixes the folds and the inner cross-validations |
