import pandas as pd


def load_pheno_data(fname, fam=True, missing="-9", mpheno=1, sex=False):
    if fam:
        data = pd.read_csv(
            fname, delim_whitespace=True,
            names=["FID", "IID", "Father_ID", "Mother_ID", "sex", "phenotype"],
        )
        if sex:
            data = data[data["sex"] != 0]
    else:
        data = pd.read_csv(
            fname, delim_whitespace=True,
            names=["FID", "IID", "phenotype"],
            usecols=[0, 1, 1 + mpheno],
        )

    data = data[data["phenotype"].apply(str) != missing]
    data["phenotype"] = data["phenotype"].apply(int) - 1
    return data


def add_covariates(data, covar_file, covar_name=None, covar_number=None):
    default_cols = ["FID", "IID"]
    if covar_name:
        colnames = default_cols + covar_name.split(",")
        cov = pd.read_csv(covar_file, delim_whitespace=True, usecols=colnames)
    elif covar_number:
        colnames = default_cols + ["C" + item for item in covar_number.split(",")]
        cov = pd.read_csv(
            covar_file, delim_whitespace=True,
            names=colnames,
            usecols=list(range(2)) + [1 + int(item) for item in covar_number.split(",")],
        )
    else:
        cov = pd.read_csv(covar_file, delim_whitespace=True)
        if "FID" not in cov.columns:
            cov.columns = default_cols + list(cov.columns[len(default_cols):])

    data = pd.merge(data, cov, on=["FID", "IID"])
    skip = set(default_cols + ["Father_ID", "Mother_ID", "sex", "phenotype"])
    covarcols = [c for c in data.columns if c not in skip]
    return data, covarcols


def restrict_samples(data, sample_file, include=True):
    samples = pd.read_csv(sample_file, names=["FID", "IID"], delim_whitespace=True)
    samples = samples.applymap(str)
    if include:
        return pd.merge(data, samples, on=["FID", "IID"])
    data = pd.merge(data, samples, on=["FID", "IID"], how="left", indicator=True)
    data = data[data["_merge"] == "left_only"].drop("_merge", axis=1)
    return data
