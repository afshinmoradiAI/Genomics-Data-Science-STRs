import sys
import vcf


def load_vcf_file(vcf_file):
    return vcf.Reader(open(vcf_file, "rb"))


def print_header(outf, comment_lines=None):
    header = ["CHROM", "BP", "SNP", "P", "OR", "SE", "CI95", "MAF", "NMISS", "ALLELE1", "ALLELE2"]
    outf.write("\t".join(header) + "\n")
    outf.flush()


def output_assoc(chrom, start, assoc, outf, assoc_type="STR"):
    if assoc is None:
        return
    items = [
        chrom, start, assoc_type,
        assoc["pval"], assoc["coef"], assoc["stderr"],
        assoc["CI"], assoc["maf"], assoc["N"],
        "CAG", "CAGCAG",
    ]
    outf.write("\t".join(map(str, items)) + "\n")
    outf.flush()
