import logging
import numpy as np
import statsmodels.api as sm


def perform_association(data, covarcols, maf=1.0, exclude_samples=None, maxiter=100):
    if exclude_samples:
        data = data[~data["sample"].isin(exclude_samples)]
    if data.empty:
        return None

    assoc = {"maf": f"{maf:.3f}", "N": data.shape[0]}
    try:
        model = sm.Logit(
            data["phenotype"],
            data[["intercept", "GT"] + covarcols],
        ).fit(disp=0, maxiter=maxiter)

        assoc["coef"]   = f"{np.exp(model.params['GT']):.3f}"
        assoc["pval"]   = f"{model.pvalues['GT']:.2E}"
        assoc["stderr"] = f"{np.exp(model.params['GT']) * model.bse['GT']:.3f}"
        assoc["CI"]     = "-".join(
            f"{np.exp(model.conf_int().loc['GT', i]):.3f}" for i in [0, 1]
        )
    except Exception as e:
        logging.error(f"Logistic regression failed: {e}")
        assoc.update({"coef": "NA", "pval": "NA", "stderr": "NA", "CI": "NA"})

    return assoc
