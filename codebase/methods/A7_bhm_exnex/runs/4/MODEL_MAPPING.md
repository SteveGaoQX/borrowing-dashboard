# Continuous ordinary BHM model mapping

Two fixed simulated datasets (agreement/conflict), each with four studies and 30 observed outcomes per study, are retained. These are implementation checks, not repeated type-I-error/power OC simulations. The common mean hierarchy is theta_j|mu,tau ~ Normal(mu,tau^2), mu~Normal(0,5^2). Tau denotes between-study SD.

| Implementation | Observation / variance model | Tau prior | Matched check |
|---|---|---|---|
| RBesT gMAP | Study means with known individual sigma=1, SE=1/sqrt(30) | HalfNormal(1) | Independent tau quadrature and matched JAGS |
| hdbayes glm.bhm | Raw outcomes; unknown variance phi_j~HalfNormal(5), sigma_j=sqrt(phi_j) | HalfNormal(1) | Matched variance-prior JAGS |
| historicalborrow native API | Raw outcomes; unknown sigma_j~Uniform(0,5) | Half-t(df=1e6,scale=1), approximately HalfNormal | Local zero-column repaired JAGS |

These native models differ; their posteriors are not required to be identical. A half-normal prior on variance phi is not a half-normal prior on SD sigma.

hdbayes required a local wrapper encoding single-element Stan-vector hyperparameters as arrays, without changing values or the model. Its initial agreement fit had four divergences; the selected refined fit had none. Superseded diagnostics remain available.

historicalborrow's native all-control intercept-only design fails with Unknown variable x_delta. The error is retained. One reference removes zero-column design terms and their empty delta loop. The unmodified native API can also run with a fully missing auxiliary group row. That row is not an observed patient and no response is invented. Integrating its conditional response density and independent proper Normal(0,30^2) nuisance prior gives one, preserving the target control posterior. Rank warnings are retained; the nuisance coefficient is not data-identified. These variants agree under the recorded combined-MCSE rule. This workaround is not a claim that the original empty-design interface works unconditionally.
