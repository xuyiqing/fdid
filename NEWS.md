# fdid (development version)

* `method = "ebal"`: covariates are standardized before balancing, so the estimate no longer depends on their units, and a warning names the estimates for which balancing did not converge. Before, such estimates were returned silently.
* `method = "aipw"`: `cluster_label` is now used, so the standard error is clustered. The causal forest also samples by cluster, so the point estimate changes too, and can change noticeably when there are few clusters. The returned `ps` is the causal forest's own propensity score instead of a separate logit fit.
* `missing_data = "available"`: units with no event-period outcome are dropped before the event estimate, as in the dynamic estimates. This changes event estimates for `ols2`, `ebal` and `ipw`, and `aipw` no longer stops with an error. `ps` is `NA` for units the event estimate did not use.
* `fdid_prepare()` stops, naming the units, when `G` or the cluster changes within a unit instead of duplicating those units. If the value is only missing in some rows, the unit's known value is used.

# fdid 0.2.0

* Initial public release.
* Implements six estimation methods: `ols1`, `ols2`, `did`, `ebal`, `ipw`, `aipw`.
* Supports robust, bootstrap, and jackknife variance estimation.
* Parallel computation via `foreach`/`doParallel` for bootstrap and jackknife.
* `fdid_prepare()` for reshaping long-format panel data.
* `fdid_list()` for comparing multiple estimates.
* S3 methods: `print`, `summary`, `plot` for `fdid` and `fdid_list` objects.
* Built-in `mortality` dataset (Cao et al. 2022, China Great Famine).
* Reference: Xu, Zhao & Ding (2026) <doi:10.1080/01621459.2026.2628343>.
