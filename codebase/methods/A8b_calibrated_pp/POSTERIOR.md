# Normal posterior: printed expression and model-based correction

Source: Pan, Yuan and Xia (2017), Appendix A.3, printed page 994 (PDF page 16), user-supplied PDF. Here n is current-arm size, m is historical size, sample variances use denominator n-1 or m-1, and delta is the plug-in CPP weight.

## Printed expressions: explicit audit mode

```text
N = n + delta*m
M = (n*ybar + delta*m*xbar)/N
Q_printed = delta*m*n/N*(xbar-ybar)^2
            + delta*m*historical_sample_variance + n*current_sample_variance
c(delta) = 2/Q_printed
reference location = M
reference scale = sqrt(2 / (c(delta)*(N-2)*N))
                = sqrt(Q_printed / ((N-2)*N))
reference df = delta*m - 2

treatment location = test_sample_mean
treatment scale = test_sample_variance / n
treatment df = n - 1
```

The paper explicitly calls the second t argument a scale. Printed mode uses it as printed, without taking an extra square root for treatment. Notice that the reference scale denominator contains N-2, while the final degrees-of-freedom argument is delta*m-2, without n.

When delta*m<=2, the printed reference distribution is undefined. `cpp_normal_posterior(..., form="printed")` returns the parameters with valid=FALSE. Similarity integration and sequential simulation reject invalid df. No absolute value, clipping, prior substitution or df correction is applied. The printed equations can be evaluated for other inputs with positive df; they are not claimed to fail for every possible dataset.

## Model-derived correction: main implementation

With prior density pi(mu,v) proportional to 1/v, let SS_h and SS_c denote within-sample sums of squares and set

```text
Q = SS_c + delta*SS_h + delta*m*n/N*(xbar-ybar)^2.
```

The likelihood-times-prior kernel is

```text
v^(-N/2-1) * exp(-(Q + N*(mu-M)^2)/(2*v)).
```

Integrating v gives `[1+N*(mu-M)^2/Q]^(-N/2)`. Matching the Student t exponent -(df+1)/2 gives

```text
df = N-1
location = M
scale = sqrt(Q/(N*(N-1))).
```

This alternative also changes the sample-variance factors and scale, not only the df. At delta=0 it gives the ordinary n-1 posterior and sample_SD/sqrt(n) scale; at delta=1 it gives the pooled posterior. This is the default (`form="derived"` / `posterior_form="derived"`). Printed mode must be selected explicitly for the literal audit. This correction is not an author-approved erratum or a change selected to match the paper tables. Neither mode propagates uncertainty in estimating delta.
