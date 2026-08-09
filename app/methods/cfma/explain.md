## The model

Treatment, mediator and outcome are **all continuous functions of time** -- one
curve per subject. The motivating case is a task fMRI experiment: the treatment
$Z(t)$ is the stimulus onset sequence convolved with the haemodynamic response
function, and the mediator $M(t)$ and outcome $Y(t)$ are BOLD signals from two
brain regions.

A brain region does not respond to a stimulus instantaneously; it responds over
the following several seconds. The **functional data linear structural equation
model** is built around exactly that, letting the response at time $t$
accumulate contributions from a window of the recent past:

$$M(t) = \iota_1(t) + \int_{\Omega_t^1} Z(s)\,\alpha(s,t)\,ds + \epsilon_1(t)$$

$$Y(t) = \iota_2(t) + \int_{\Omega_t^2} Z(s)\,\gamma(s,t)\,ds + \int_{\Omega_t^3} M(s)\,\beta(s,t)\,ds + \epsilon_2(t)$$

where $\iota_1(t)$ and $\iota_2(t)$ are intercept curves and

$$\Omega_t^j = [(t-\delta_j)\vee 0,\ t], \qquad j = 1, 2, 3,$$

is the **influence window**, of width $\delta_j$, with $a \vee b = \max(a,b)$.
The three widths are separate quantities: $\delta_1$ is how far back the
treatment reaches in shaping the mediator, $\delta_2$ how far back it reaches in
shaping the outcome directly, and $\delta_3$ how far back the mediator reaches
in shaping the outcome. A small $\delta_j$ means the contribution lasts only
briefly; $\delta_j \geq T$ lets it span the whole experiment.

## The coefficients are surfaces, not curves

Because each response integrates over a window, the coefficients are **bivariate
functions**. For $s \leq t$, $\alpha(s,t)$ is the contribution of the treatment
at time $s$ to the mediator at time $t$; $\gamma(s,t)$ and $\beta(s,t)$ are the
contributions of the treatment and the mediator at time $s$ to the outcome at
time $t$. Reading down a column of one of these surfaces shows how the response
at a fixed $t$ weights the preceding $\delta_j$ seconds; reading along a row
shows how a single instant's input propagates forward.

This is what distinguishes the model from a time-varying-coefficient regression:
the effect has a *shape in lag* as well as a shape in time.

## Direct and indirect effects

Comparing a treatment history $\bar{z}_t$ against an alternative history
$\bar{z}^*_t$, the total effect on $Y(t)$ splits into a pure direct effect and a
total indirect effect:

$$\mathrm{PDE}(t) = \int_{\Omega_t^2} (z_s - z_s^*)\,\gamma(s,t)\,ds$$

$$\mathrm{TIE}(t) = \int_{\Omega_t^1} (z_s - z_s^*) \int_{\Omega_t^3} \alpha(s,u)\,\beta(u,t)\,du\,ds$$

$$\mathrm{TE}(t) = \mathrm{PDE}(t) + \mathrm{TIE}(t)$$

The direct effect integrates $\gamma$ over one window. The indirect effect is a
**double** integral: the treatment at time $s$ moves the mediator at every
intermediate time $u$, and the mediator at $u$ in turn moves the outcome at $t$.
Both effects are functions of $t$, so the results below are curves rather than
numbers -- the mediation mechanism is allowed to switch on, peak and decay.

The results report these curves for the contrast $Z_1(t) = 1$ against
$Z_0(t) = 0$. Because the model is linear in the coefficient surfaces, the same
estimates give a **subject-specific** effect curve for any observed treatment
history, by substituting that subject's own $z_{is}$.

## Identification

Assumptions on the treatment assignment -- that the potential outcome and
mediator histories are independent of the treatment history -- hold by design in
a randomised experiment such as a task fMRI study, without conditioning on
covariates. Two further conditions carry the weight:

- **No unmeasured mediator-outcome confounding**, conditional on the treatment
  history. This neither follows from randomisation nor can be checked from the
  data, and has to be argued case by case. It is far more plausible for basic
  motor control than for higher cognitive function.
- A condition on the **cross-world** quantity, needed for the direct and
  indirect effects (though not for the controlled direct effect or the total
  effect). The familiar cross-world independence assumption, an additivity
  assumption, and a weaker "direct effect" assumption each suffice; they are
  logically independent of one another, but under this model each implies the
  single condition that actually does the work, namely that the outcome error
  has mean zero when the mediator is drawn from the alternative treatment world.

There is also a **no instantaneous causation** condition: the response at time
$t$ does not react to treatment delivered at exactly $t$. The continuity of the
haemodynamic response makes this natural in the fMRI setting.

## Estimation

Each coefficient surface is expanded in a **double basis** -- $K_1$ Fourier
basis functions in $s$ and $K_2$ in $t$:

$$\theta(s,t) = \sum_{k=1}^{K_1}\sum_{l=1}^{K_2} g_{kl}\,\phi_k(s)\,\eta_l(t) = \phi^\top(s)\,G\,\eta(t)$$

so estimating the surface reduces to estimating the coefficient matrix $G$. Two
roughness penalties control smoothness separately in the two directions, each
built from the curvature operator (the second derivative) applied along one
argument. The objective is the $L_2$ loss plus
$\lambda_s \mathrm{PEN}_s + \lambda_t \mathrm{PEN}_t$, and minimising it has a
closed-form solution -- there is no iterative fitting, so a fit is fast and
always converges.

The two penalties are separate inputs: $\lambda_s$ smooths each surface across
lag, and $\lambda_t$ smooths it across experimental time.

## Choosing the window widths

The widths $\delta_1, \delta_2, \delta_3$ are not estimated; they are chosen.
Fitting over a grid of candidate widths and taking the one minimising the
integrated mean squared error of $M$ and of $Y$ works well -- the IMSE has a
clear minimum at the true width. This is the same logic used to pick a lag order
in an autoregressive model by minimising forecast error.

The widths need not agree with each other. In the STOP/GO task fMRI study, the
treatment reached much further back in shaping the mediator than anything
reached in shaping the outcome: $\delta_1 = 20$ s against $\delta_2 = 6$ s and
$\delta_3 = 4$ s.

Set the widths here in **time points**, since that is the grid the data are
measured on. With a repetition time of 2 s, 3 points is a 6 s window.

## Choosing the number of basis functions

Estimation error falls sharply as the basis grows to about 11 functions and then
levels off; the reference study used order 11 for its simulations and order 15
for the data application. More subjects support more basis functions. Note that
the cost grows quickly, since the coefficient matrix has $K_1 \times K_2$
entries per surface -- on the example here, 5 basis functions take about 3
seconds and 11 about 20.

A rich basis needs a treatment that is informative everywhere. If $Z$ sits near
zero for long stretches, the lag direction is only weakly identified over those
stretches, and a large basis will fit noise there rather than signal.

## Inference

The asymptotic variance is not straightforward in functional regression, so
pointwise confidence intervals come from a **bootstrap**: resample subjects,
refit the coefficient surfaces, recompute the effect curves, and take
percentiles at each time point.

## The concurrent special case

Shrinking every window to a single instant collapses the integrals and leaves

$$M(t) = Z(t)\,\alpha(t) + \epsilon_1(t), \qquad Y(t) = Z(t)\,\gamma(t) + M(t)\,\beta(t) + \epsilon_2(t),$$

a concurrent model in which the coefficients are ordinary curves and the
indirect effect is the pointwise product $\alpha(t)\beta(t)$. It is much cheaper
to fit and is offered here for comparison, but it assumes the response reacts
within a single time point -- which is what the influence window exists to
avoid. The model proposed in the reference paper is the windowed one above.
