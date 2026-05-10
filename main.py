#!/usr/bin/env python3
"""Entry point — parses CLI args and runs the STR association pipeline."""

import sys
import logging
import argparse
import warnings

import pandas as pd

warnings.filterwarnings("ignore")

from src.io_utils    import load_vcf_file, print_header, output_assoc
from src.phenotype   import load_pheno_data, add_covariates, restrict_samples
from src.genotype    import load_gt, load_condition
from src.association import perform_association

MIN_STR_LENGTH = 6


def setup_logging():
    logging.basicConfig(
        level=logging.INFO,
        format="%(asctime)s  %(levelname)-8s  %(message)s",
        datefmt="%H:%M:%S",
    )


def build_parser():
    p = argparse.ArgumentParser(
        description="STR association testing via logistic regression"
    )
    io = p.add_argument_group("Input / Output")
    io.add_argument("--vcf",     required=True, help="Input VCF file")
    io.add_argument("--out",     required=True, help="Output prefix (or 'stdout')")
    io.add_argument("--fam",     help="FAM file with phenotype info")
    io.add_argument("--samples", help="File with samples to include")

    ph = p.add_argument_group("Phenotype")
    ph.add_argument("--pheno",           help="Phenotype file (alternative to --fam)")
    ph.add_argument("--mpheno",          type=int, default=1)
    ph.add_argument("--missing-phenotype", default="-9")

    cv = p.add_argument_group("Covariates")
    cv.add_argument("--covar")
    cv.add_argument("--covar-name")
    cv.add_argument("--covar-number")
    cv.add_argument("--sex",        action="store_true")
    cv.add_argument("--cohort-pgc", action="store_true")

    as_ = p.add_argument_group("Association")
    as_.add_argument("--region")
    as_.add_argument("--allele-tests",            action="store_true")
    as_.add_argument("--minmaf",                  type=float, default=0.01)
    as_.add_argument("--remove-rare-str-alleles", type=float, default=0.0)
    as_.add_argument("--max-iter",                type=int,   default=100)

    fm = p.add_argument_group("Fine Mapping")
    fm.add_argument("--condition")

    return p


def main():
    setup_logging()
    args = build_parser().parse_args()

    logging.info("Loading phenotype data...")
    pdata = load_pheno_data(
        args.fam if args.fam else args.pheno,
        fam=bool(args.fam),
        missing=args.missing_phenotype,
        sex=args.sex,
    )
    logging.info(f"  {pdata.shape[0]} samples loaded")

    covarcols = []
    if args.covar:
        logging.info("Loading covariates...")
        pdata, covarcols = add_covariates(pdata, args.covar, args.covar_name, args.covar_number)
    if args.sex:
        covarcols.append("sex")
    if args.cohort_pgc:
        pdata["cohort"] = pdata["FID"].apply(lambda x: x.split("*")[0])
        covarcols.append("cohort")

    if args.samples:
        logging.info("Applying sample filter...")
        pdata = restrict_samples(pdata, args.samples)
    logging.info(f"  {pdata.shape[0]} samples after filtering")

    logging.info("Opening VCF...")
    reader = load_vcf_file(args.vcf)
    pdata["sample"] = pdata.apply(lambda r: f"{r['FID']}_{r['IID']}", axis=1)
    reader_samples  = set(reader.samples)
    pdata = pdata[pdata["sample"].isin(reader_samples)]
    sample_order = list(pdata["sample"])
    pdata = pdata[["phenotype", "sample"] + covarcols]
    logging.info(f"  {pdata.shape[0]} samples matched with VCF")

    if args.condition:
        logging.info(f"Conditioning on {args.condition}...")
        cond_gt, _ = load_condition(args.vcf, args.condition, sample_order)
        pdata["condition"] = cond_gt
        covarcols.append("condition")

    outf = sys.stdout if args.out == "stdout" else open(args.out, "w")
    print_header(outf)

    logging.info(f"Running associations (covariates: {covarcols or 'none'})...")
    records = reader.fetch(args.region) if args.region else reader

    for record in records:
        aaf = sum(record.aaf)
        aaf = min(aaf, 1 - aaf)
        if aaf < args.minmaf:
            continue
        if len(record.REF) < MIN_STR_LENGTH:
            continue

        gts, excl = load_gt(record, sample_order, rmrare=args.remove_rare_str_alleles)
        pdata["GT"] = gts
        pdata["intercept"] = 1

        assoc = perform_association(pdata, covarcols, maf=aaf, exclude_samples=excl, maxiter=args.max_iter)
        output_assoc(record.CHROM, record.POS, assoc, outf)

        if args.allele_tests:
            alleles = [record.REF] + record.ALT
            for i in range(len(alleles)):
                gts, excl = load_gt(record, sample_order, use_alt_num=i)
                pdata["GT"] = gts
                assoc = perform_association(pdata, covarcols, maf=aaf, exclude_samples=excl, maxiter=args.max_iter)
                output_assoc(record.CHROM, record.POS, assoc, outf, assoc_type=f"STR-alt-{alleles[i]}")

        for length in set([len(record.REF)] + [len(a) for a in record.ALT]):
            gts, excl = load_gt(record, sample_order, use_alt_length=length)
            pdata["GT"] = gts
            assoc = perform_association(pdata, covarcols, maf=aaf, exclude_samples=excl, maxiter=args.max_iter)
            output_assoc(record.CHROM, record.POS, assoc, outf, assoc_type=f"STR-length-{length}")

    logging.info("Done.")
    if outf is not sys.stdout:
        outf.close()


if __name__ == "__main__":
    main()
