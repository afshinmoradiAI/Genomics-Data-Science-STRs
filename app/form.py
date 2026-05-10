#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Interactive terminal form — collects analysis parameters then runs main.py."""

import os
import sys
import subprocess

if sys.platform == "win32":
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    sys.stderr.reconfigure(encoding="utf-8", errors="replace")

BOLD   = "\033[1m"
CYAN   = "\033[96m"
GREEN  = "\033[92m"
YELLOW = "\033[93m"
RED    = "\033[91m"
RESET  = "\033[0m"
LINE   = CYAN + "-" * 60 + RESET


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------

def clear():
    os.system("cls" if os.name == "nt" else "clear")


def banner():
    print(LINE)
    print(f"{BOLD}{CYAN}   STR Logistic Regression - Interactive Form{RESET}")
    print(f"   Genomics Association Testing Tool")
    print(LINE)
    print()


def section(title):
    print()
    print(f"  {BOLD}{YELLOW}{title}{RESET}")
    print(f"  {'-'*40}")


def ask(prompt, default=None, required=True):
    hint = f" [{default}]" if default is not None else ""
    req  = f" {RED}*{RESET}" if required else ""
    while True:
        val = input(f"  {prompt}{req}{hint}: ").strip()
        if val:
            return val
        if default is not None:
            return default
        if not required:
            return None
        print(f"  {RED}This field is required.{RESET}")


def ask_yn(prompt, default="n"):
    hint = "Y/n" if default == "y" else "y/N"
    ans = input(f"  {prompt} [{hint}]: ").strip().lower()
    return (default == "y") if not ans else (ans in ("y", "yes"))


# ---------------------------------------------------------------------------
# Form sections
# ---------------------------------------------------------------------------

def collect_params():
    clear()
    banner()
    params = {}

    section("1. Input / Output")
    params["vcf"] = ask("VCF input file path")
    params["out"] = ask("Output file prefix (or 'stdout')", default="stdout")

    section("2. Phenotype")
    use_fam = ask_yn("Use FAM file for phenotype?", default="y")
    if use_fam:
        params["fam"] = ask("FAM file path")
    else:
        params["pheno"]  = ask("Phenotype file path")
        params["mpheno"] = ask("Column index for phenotype (n+2)", default="1")
    params["missing_phenotype"] = ask("Missing phenotype code", default="-9")

    section("3. Covariates")
    if ask_yn("Include a covariates file?", default="n"):
        params["covar"]        = ask("Covariates file path")
        params["covar_name"]   = ask("Covariate names (comma-separated)", required=False)
        params["covar_number"] = ask("Covariate column numbers (comma-separated)", required=False)
    params["sex"]        = ask_yn("Include sex from FAM as covariate?", default="n")
    params["cohort_pgc"] = ask_yn("Use PGC cohort from FID as covariate?",  default="n")

    section("4. Sample Filtering")
    if ask_yn("Restrict to a samples file?", default="n"):
        params["samples"] = ask("Samples file path")

    section("5. Association Options")
    params["minmaf"]                  = ask("Minimum MAF filter", default="0.01")
    params["remove_rare_str_alleles"] = ask("Rare STR allele frequency threshold", default="0.0")
    params["max_iter"]                = ask("Max logistic regression iterations", default="100")
    params["region"]                  = ask("Region (chrom:start-end, blank = all)", required=False)
    params["allele_tests"]            = ask_yn("Run per-allele tests?", default="n")

    section("6. Fine Mapping (optional)")
    params["condition"] = ask("Condition on position (chrom:start, blank = skip)", required=False)

    return params


# ---------------------------------------------------------------------------
# Build CLI command
# ---------------------------------------------------------------------------

def build_command(params):
    root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    cmd  = [sys.executable, os.path.join(root, "main.py")]

    cmd += ["--vcf", params["vcf"], "--out", params["out"]]

    if params.get("fam"):
        cmd += ["--fam", params["fam"]]
    if params.get("pheno"):
        cmd += ["--pheno", params["pheno"], "--mpheno", params["mpheno"]]

    cmd += ["--missing-phenotype", params["missing_phenotype"]]

    if params.get("covar"):
        cmd += ["--covar", params["covar"]]
    if params.get("covar_name"):
        cmd += ["--covar-name", params["covar_name"]]
    if params.get("covar_number"):
        cmd += ["--covar-number", params["covar_number"]]
    if params.get("sex"):
        cmd.append("--sex")
    if params.get("cohort_pgc"):
        cmd.append("--cohort-pgc")
    if params.get("samples"):
        cmd += ["--samples", params["samples"]]

    cmd += [
        "--minmaf",                  params["minmaf"],
        "--remove-rare-str-alleles", params["remove_rare_str_alleles"],
        "--max-iter",                params["max_iter"],
    ]
    if params.get("region"):
        cmd += ["--region", params["region"]]
    if params.get("allele_tests"):
        cmd.append("--allele-tests")
    if params.get("condition"):
        cmd += ["--condition", params["condition"]]

    return cmd


# ---------------------------------------------------------------------------
# Review + run
# ---------------------------------------------------------------------------

def review_and_confirm(params, cmd):
    print()
    print(LINE)
    print(f"  {BOLD}Review your settings:{RESET}")
    print(LINE)
    for k, v in params.items():
        if v not in (None, False, ""):
            print(f"  {GREEN}{k.replace('_',' ').capitalize():<35}{RESET}: {v}")
    print()
    print(f"  {BOLD}Command:{RESET}")
    print(f"  {YELLOW}" + " ".join(cmd) + RESET)
    print()
    return ask_yn("Proceed with analysis?", default="y")


def run_analysis(cmd):
    print()
    print(LINE)
    print(f"  {BOLD}{GREEN}Running analysis...{RESET}")
    print(LINE)
    print()
    result = subprocess.run(cmd)
    print()
    print(LINE)
    if result.returncode == 0:
        print(f"  {GREEN}{BOLD}Analysis completed successfully.{RESET}")
    else:
        print(f"  {RED}{BOLD}Analysis finished with errors (exit code {result.returncode}).{RESET}")
    print(LINE)


# ---------------------------------------------------------------------------
# Entry point
# ---------------------------------------------------------------------------

def main():
    try:
        params = collect_params()
        cmd    = build_command(params)
        if review_and_confirm(params, cmd):
            run_analysis(cmd)
        else:
            print(f"\n  {YELLOW}Cancelled.{RESET}\n")
    except KeyboardInterrupt:
        print(f"\n\n  {YELLOW}Interrupted. Goodbye.{RESET}\n")
        sys.exit(0)


if __name__ == "__main__":
    main()
