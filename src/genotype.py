import logging
from .io_utils import load_vcf_file


def load_gt(record, sample_order, is_str=True, use_alt_num=-1, use_alt_length=-1, rmrare=0.0):
    gtdata = {}
    exclude_samples = []
    alleles = [record.REF] + record.ALT
    afreqs = [(1 - sum(record.aaf))] + record.aaf

    for sample in record:
        try:
            if use_alt_num > -1:
                gtdata[sample.sample] = sum(int(int(i) == use_alt_num) for i in sample.gt_alleles)
            elif use_alt_length > -1:
                gtdata[sample.sample] = sum(
                    int(len(alleles[int(i)]) == use_alt_length) for i in sample.gt_alleles
                )
            else:
                f1, f2 = (afreqs[int(i)] for i in sample.gt_alleles)
                if f1 < rmrare or f2 < rmrare:
                    exclude_samples.append(sample.sample)
                    gtdata[sample.sample] = sum(len(record.REF) for _ in sample.gt_alleles)
                else:
                    gtdata[sample.sample] = sum(len(alleles[int(i)]) for i in sample.gt_alleles)
        except Exception as e:
            logging.warning(f"Genotype error for {sample.sample}: {e}")
            exclude_samples.append(sample.sample)
            gtdata[sample.sample] = 2 * len(record.REF)

    genotypes = [gtdata[s] for s in sample_order]
    return genotypes, exclude_samples


def load_condition(vcf_file, condition, sample_order):
    reader = load_vcf_file(vcf_file)
    chrom, start = condition.split(":")
    reader.fetch(f"{chrom}:{start}-{int(start) + 1}")
    for record in reader:
        if record.start == int(start):
            return load_gt(record, sample_order, is_str=True)
    raise ValueError(f"Could not find SNP to condition on: {condition}")
